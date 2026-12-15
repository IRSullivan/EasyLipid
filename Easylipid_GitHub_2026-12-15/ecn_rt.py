"""Sample-local RPLC retention-time checks for DDA lipid assignments."""
from collections import defaultdict
from dataclasses import dataclass, replace
from itertools import chain
import warnings

import numpy as np
from scipy.stats import median_abs_deviation
from sklearn.exceptions import ConvergenceWarning
from sklearn.linear_model import HuberRegressor
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import LeaveOneOut, cross_val_predict
from sklearn.pipeline import make_pipeline

RT_FIELDS = ("predicted_rt_min", "rt_residual_min", "rt_filter_status", "rt_sigma_min")
OUTLIER = "ecn_manifold_outlier"


@dataclass(frozen=True)
class RetentionPlane:
    slope: np.ndarray
    intercept: float
    db_range: tuple[int, int]
    sigma: float
    carbon_range: tuple[int, int]
    borrowed: bool = False
    held_out: dict | None = None

    def assess(self, carbon, db, observed):
        if not (self.carbon_range[0] <= carbon <= self.carbon_range[1]
                and self.db_range[0] <= db <= self.db_range[1]):
            return _status("outside_ecn_calibration")
        held_out = self.held_out or {}
        prediction = held_out.get((carbon,db),float(self.slope @ [carbon,db] + self.intercept))
        if prediction is None:
            return _status("outside_ecn_calibration")
        residual = abs(observed - prediction)
        tolerance = max(4 * self.sigma, .35)
        if self.borrowed:
            return (_status("borrowed_support", prediction, residual, self.sigma) if residual <= tolerance
                    else _status("insufficient_anchors"))
        return _status(OUTLIER if residual > tolerance else "pass", prediction, residual, self.sigma)



def _status(status, prediction=None, residual=None, sigma=None):
    return dict(zip(RT_FIELDS, (prediction, residual, status, sigma)))


def _sigma(residuals):
    return float(np.clip(median_abs_deviation(residuals, scale="normal"), .05, .25))


def _huber_fit(coordinates, times):
    model = make_pipeline(StandardScaler(),HuberRegressor(max_iter=1000))
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("error", ConvergenceWarning)
            model.fit(coordinates,times)
            held_out = cross_val_predict(model,coordinates,times,cv=LeaveOneOut())
    except ConvergenceWarning:
        return None
    except ValueError as error:
        if str(error).startswith("HuberRegressor convergence failed:"):
            return None
        raise
    scaler,regressor = model.steps[0][1],model.steps[1][1]
    slope = regressor.coef_/scaler.scale_
    if slope[0] <= 0:
        return None
    return slope,float(regressor.intercept_-slope@scaler.mean_),held_out


def _fit_plane(points):
    coordinates = np.array(list(points))
    if len(coordinates) < 4 or np.ptp(coordinates[:,0]) == 0:
        return None
    if np.ptp(coordinates[:,1]) and np.linalg.matrix_rank(coordinates-coordinates.mean(axis=0)) < 2:
        return None
    times = np.array(list(points.values()))
    fit = _huber_fit(coordinates,times)
    if fit is None:
        return None
    slope,intercept,held_out = fit
    lo,hi = coordinates.min(axis=0),coordinates.max(axis=0)
    supported = []
    for train,test in LeaveOneOut().split(coordinates):
        other = coordinates[train,1]
        supported.append(other.min() <= coordinates[test[0],1] <= other.max())
    predictions = {key:float(rt) if valid else None for key,rt,valid in zip(points,held_out,supported)}
    sigma = _sigma((times-held_out)[supported]) if any(supported) else .25
    return RetentionPlane(slope,intercept,(int(lo[1]),int(hi[1])),sigma,
                          (int(lo[0]),int(hi[0])),held_out=predictions)

def _borrow_plane(points, donor):
    coordinates = np.array(list(points))
    if donor is None or len(coordinates) < 2 or np.ptp(coordinates[:, 0]) == 0:
        return None
    if donor.db_range[0] == donor.db_range[1] and np.any(coordinates[:, 1] != donor.db_range[0]):
        return None
    offsets = np.array(list(points.values())) - coordinates @ donor.slope
    center = float(np.median(offsets))
    if np.max(np.abs(offsets - center)) > .20:
        return None
    lo, hi = coordinates.min(axis=0), coordinates.max(axis=0)
    return replace(donor, intercept=center, db_range=(int(lo[1]), int(hi[1])),
                   sigma=max(donor.sigma, _sigma(offsets)), carbon_range=(int(lo[0]), int(hi[0])),
                   borrowed=True, held_out=None)


def has_structural_ms2(row):
    return row["LSI_Confidence_Level"] <= 3 and any(
        hit["ion_role"] in {"acyl_anion", "acyl", "lcb", "sn2_cleavage"}
        or (hit["ion_role"] == "neutral_loss" and hit["chain"])
        for hits in row["evidence"].values() for hit in hits)


def _class_linkage(head, label):
    return head.upper(), next((prefix for prefix in ("O-", "P-") if label.startswith(prefix)), "ester")


def _annotation_key(row):
    label = row.get("Identified_Lipid", "").partition(" ")[2]
    return _class_linkage(row["lipid_class"], label), row["total_carbons"], row["double_bonds"]


def _target_key(target):
    if target.get("is_internal_standard"):
        label = target.get("name", "").partition(" ")[2]
        return _class_linkage(target["head"],label), target["total_carbons"], target["double_bonds"]
    chains = target["parsed"]
    if chains:
        return _class_linkage(target["head"],chains[0]["label"]), sum(c["C"] for c in chains), sum(c["D"] for c in chains)
    return None


def _endogenous_anchors(features):
    for feature in features:
        rows = (feature.get("_fcg") or {}).get("assignments", ())
        if not rows or feature["flags"] or feature.get("ms2_purity",0.) < .50 or feature.get("isf_status"):
            continue
        keys = {_annotation_key(row) for row in rows}
        score = max((row["FCG_Causal_Score"] for row in rows if has_structural_ms2(row)), default=0.)
        if len(keys) == 1 and score >= .65:
            yield keys.pop(), feature, (False, score, feature["height"])


def _standard_anchors(features, targets):
    best = {}
    for feature in features:
        qc = feature["_quant_signal"]
        if feature["flags"] or qc["area_m0"] <= 0 or set(qc["qc_flags"]) & {
            "Truncated_Peak", "Severely_Undersampled", "Acquisition_Truncated", "FWHM_Undersampled"
        }:
            continue
        ident = feature["target_id"]
        if ident not in best or feature["height"] > best[ident]["height"]:
            best[ident] = feature
    for ident, feature in best.items():
        yield _target_key(targets[ident]), feature, (True, 1., feature["height"])


def _fit_planes(features, standards, targets):
    unique = {}
    for key, feature, priority in chain(_endogenous_anchors(features), _standard_anchors(standards, targets)):
        if key not in unique or priority > unique[key][0]:
            unique[key] = (priority, feature["rt_apex"])
    points = defaultdict(dict)
    for (head, carbon, db), (_, rt) in unique.items():
        points[head][carbon, db] = rt
    planes = {head: _fit_plane(rows) for head, rows in points.items()}
    for head,linkage in list(planes):
        key = head,linkage
        if head.startswith("L") and planes[key] is None:
            planes[key] = _borrow_plane(points[key],planes.get((head[1:],linkage)))
    return planes


def _assess(planes, key, time):
    if key is None:
        return _status("not_applicable")
    head, carbon, db = key
    model = planes.get(head)
    return model.assess(carbon, db, time) if model else _status("insufficient_anchors")


def apply_retention_filter(features, standards, targets):
    """Attach candidate-specific retention evidence before cross-adduct grouping."""
    planes = _fit_planes(features, standards, targets)
    for feature in features + standards:
        rows = (feature.get("_fcg") or {}).get("assignments", ())
        for row in rows:
            row.update(_assess(planes, _annotation_key(row), feature["rt_apex"]))
        if rows:
            best = min(rows, key=lambda row: (row["rt_filter_status"] == OUTLIER, row["rt_residual_min"] or 0.))
            result = {field: best[field] for field in RT_FIELDS}
        else:
            target = targets[feature["target_id"]]
            check = (target.get("is_internal_standard") or feature.get("extraction_source") == "ms2_triggered"
                     or feature.get("isf_status") == "isf_suspected")
            key = _target_key(target) if check else None
            result = _assess(planes, key, feature["rt_apex"])
        feature.update(result)

