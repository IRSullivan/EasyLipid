"""Sample-local RPLC calibration on the same MS1 traces for analytes and internal standards."""
from __future__ import annotations

import csv
import io
import json
import math
import re
from collections import defaultdict
from functools import lru_cache

import numpy as np
from scipy.integrate import trapezoid
from scipy.optimize import least_squares
from scipy.special import erfc, erfcx
from scipy.stats import exponnorm
from sklearn.linear_model import Ridge
from sklearn.metrics import r2_score
from sklearn.model_selection import LeaveOneOut
from sklearn.preprocessing import StandardScaler

from ead import parse_chain
from lipid_isotopes import isotope_envelope
from lipid_ms import _RULES, _assemble, _combine, _formula, _ion, _parse

QUANT_FIELDS = ("Calculated_Concentration", "Concentration_Unit", "Quant_Model_Used",
                "Effective_IS_Response", "Isotopic_Correction_Factor", "Quant_Flag")
_MOLARITY = {"M": 1e6, "mM": 1e3, "uM": 1., "nM": .001, "pM": .000001,
             "mmol/L": 1e3, "umol/L": 1., "nmol/L": .001, "pmol/L": .000001,
             "nmol/mL": 1., "pmol/uL": 1.}
_DEUTERIUM = re.compile(r"-d([1-9]\d*)$", re.I)
_TYPE_II_QC_FRACTION = .05
_SPHINGOLIPIDS = {"SPH", "CER", "SM", "HEXCER", "LACCER"}


def _optional_number(value, label):
    if value in (None, ""):
        return None
    number = float(value)
    if not math.isfinite(number) or number < 0:
        raise ValueError(f"{label} 必须是有限非负数")
    return number


@lru_cache(maxsize=32)
def _saturated_reference(head):
    if head in _SPHINGOLIPIDS:
        chains = ["d18:0"] if head == "SPH" else ["d18:0", "16:0"]
    else:
        chains = ["16:0"] if head.startswith("L") else ["16:0", "16:0"]
    return _assemble(head, chains)


def chain_response_features(chains, double_bonds):
    if not chains:
        return 2 * (double_bonds / 2)**1.5, 0.
    carbons = [chain["C"] for chain in chains]
    return sum(chain["D"]**1.5 for chain in chains), float(max(carbons) - min(carbons))


def inferred_chain_response(assignments):
    resolved = set()
    for item in assignments:
        labels = item["chain_labels"]
        if not labels:
            return None
        sph = item["lipid_class"].upper() in _SPHINGOLIPIDS
        chains = [parse_chain(label, ("LCB", "NAcyl")[i] if sph else "GP") for i, label in enumerate(labels)]
        resolved.add(chain_response_features(chains, item["double_bonds"]))
    return next(iter(resolved)) if len(resolved) == 1 else None


def _standard_structure(row, name, head):
    structure = str(row.get("structure") or name).strip()
    structure_label, name_label = _DEUTERIUM.search(structure), _DEUTERIUM.search(name)
    if structure_label and name_label and structure_label[1] != name_label[1]:
        raise ValueError(f"{name} 的名称与结构氘代数不一致")
    label = structure_label or name_label
    d = int(label[1]) if label else 0
    match = re.fullmatch(r"([A-Za-z]+)\s*(?:\((.+)\)|\s+(.+))", _DEUTERIUM.sub("", structure))
    if not match or ":" not in (match[2] or match[3]):
        return None, [], d
    if match[1].upper() != head:
        raise ValueError(f"{name} 的结构与 lipid_class 不一致")
    kind = ("LCB", "NAcyl") if head in _SPHINGOLIPIDS else ("GP", "GP")
    inputs = re.split(r"\s*[/_]\s*|(?<=[0-9)])\s*-\s*(?=(?:[OP]-|[dmt])?\d+:)", match[2] or match[3])
    if len(inputs) not in (1, 2):
        raise ValueError(f"{name} 的结构需要一条或两条链")
    parsed = [parse_chain(chain, kind[i]) for i, chain in enumerate(inputs)]
    assembled = _assemble(head, [p["label"] for p in parsed])
    if assembled["name"].split()[0].upper() != head:
        raise ValueError(f"{name} 的结构与 lipid_class 不一致")
    return assembled, parsed, d


def _standard_formula(row, name, reference, assembled, parsed, d):
    double_bonds = _optional_number(row.get("double_bonds"), "double_bonds")
    if double_bonds is not None and not double_bonds.is_integer():
        raise ValueError("double_bonds 必须是整数")
    if parsed:
        inferred = sum(p["D"] for p in parsed)
        if double_bonds is not None and double_bonds != inferred:
            raise ValueError(f"{name} 的结构与 double_bonds 不一致")
        double_bonds = inferred
    formula = str(row.get("formula") or (assembled or {}).get("formula", "")).strip()
    if not formula:
        raise ValueError(f"{name} 需要中性 formula 或脂质结构")
    atoms = _combine(_parse(formula))
    if not atoms["C"] or sum(atoms.values()) > 4096:
        raise ValueError(f"{name} 的中性分子式无效")
    if d and not atoms["D"]:
        atoms = _combine(atoms, {"D": d}, loss={"H": d})
    elif d and atoms["D"] != d:
        raise ValueError(f"{name} 的氘代数与分子式不一致")
    if assembled:
        unlabeled = _combine(atoms, {"H": atoms["D"]}, loss={"D": atoms["D"]})
        if unlabeled != _parse(assembled["formula"]):
            raise ValueError(f"{name} 的中性分子式与结构不一致")
    if double_bonds is None:
        base = _parse(reference["formula"])
        # Infer DB only within the standard class's saturated reference series.
        delta = base["H"] + 2 * (atoms["C"] - base["C"]) - atoms["H"] - atoms["D"]
        if delta < 0 or delta % 2 or any(atoms[x] != base[x] for x in ("N", "O", "P", "S")):
            raise ValueError(f"{name} 的分子式无法唯一按标准亚类推导双键数，请填写 double_bonds")
        double_bonds = delta // 2
    return atoms, int(double_bonds)


def _standard_target(row, index):
    if not isinstance(row, dict):
        raise ValueError("内标表中每行必须是对象")
    name = str(row.get("is_name") or "").strip()
    head = str(row.get("lipid_class") or "").strip().upper()
    if not name or not head:
        raise ValueError("每条内标必须填写 is_name 和 lipid_class")
    reference = _saturated_reference(head)
    assembled, parsed, d = _standard_structure(row, name, head)
    atoms, double_bonds = _standard_formula(row, name, reference, assembled, parsed, d)
    adducts = row.get("adducts") or list(reference["precursors"])
    if isinstance(adducts, str):
        adducts = re.split(r"[,;\s]+", adducts.strip())
    if not isinstance(adducts, list) or not adducts or any(key not in reference["precursors"] for key in adducts):
        raise ValueError(f"{name} 的 adducts 不适用于该亚类")
    ions = {}
    for key in dict.fromkeys(adducts):
        rule = _RULES["adducts"][key]
        ions[key] = _ion(_combine(atoms, _parse(rule["delta"])), rule["z"])
    unit = str(row.get("unit") or "").strip().replace("μ", "u").replace("µ", "u")
    concentration = _optional_number(row.get("concentration"), "concentration")
    if unit not in _MOLARITY or concentration is None or not concentration:
        raise ValueError(f"{name} 需要正浓度及明确的摩尔单位，例如 µM 或 nM")
    concentration *= _MOLARITY[unit]
    if not math.isfinite(concentration) or concentration <= 0:
        raise ValueError(f"{name} 的浓度超出可计算范围")
    lo = _optional_number(row.get("rt_min"), "rt_min")
    hi = _optional_number(row.get("rt_max"), "rt_max")
    if lo is not None and hi is not None and lo >= hi:
        raise ValueError(f"{name} 的 rt_min 必须小于 rt_max")
    ref_carbons = 18 if head == "SPH" else 34 if head in _SPHINGOLIPIDS else 16 if head.startswith("L") else 32
    total_carbons = atoms["C"] - _parse(reference["formula"])["C"] + ref_carbons
    return dict(id=f"IS{index}", name=name, head=head, double_bonds=double_bonds, ions=ions,
                total_carbons=total_carbons,
                chain_features=chain_response_features(parsed, double_bonds) if parsed else None,
                formula=_formula(atoms), concentration=concentration, rt_min=lo, rt_max=hi,
                is_internal_standard=True)


def prepare_quantification(options):
    """Validate the optional CSV/JSON list and convert all working concentrations to µM."""
    if not isinstance(options, dict):
        raise ValueError("RPLC 定量设置必须是对象")
    rows = options.get("standards")
    if rows is None:
        raw = options.get("standards_text")
        if not isinstance(raw, str) or not raw.strip():
            raise ValueError("请上传或填写 RPLC 内标清单")
        raw = raw.lstrip("\ufeff \t\r\n")
        rows = json.loads(raw) if raw.startswith(("[", "{")) else list(csv.DictReader(io.StringIO(raw)))
    if isinstance(rows, dict):
        rows = rows.get("standards")
    if not isinstance(rows, list) or not rows or len(rows) > 256:
        raise ValueError("RPLC 内标清单须含 1–256 条记录")
    settings = {key: options.get(key, default) for key, default in
                (("type_i", True), ("type_ii", True), ("sum_adducts", False))}
    if any(type(value) is not bool for value in settings.values()):
        raise ValueError("RPLC 定量开关须为布尔值")
    standards = [_standard_target(row, i) for i, row in enumerate(rows, 1)]
    if len({t["name"].casefold() for t in standards}) != len(standards):
        raise ValueError("RPLC 内标名称不能重复")
    ion_windows = defaultdict(list)
    for target in standards:
        lo = -math.inf if target["rt_min"] is None else target["rt_min"]
        hi = math.inf if target["rt_max"] is None else target["rt_max"]
        for ion in target["ions"].values():
            windows = ion_windows[(ion["z"], ion["exact_mz"])]
            if any(other != target["id"] and max(lo, a) <= min(hi, b) for a, b, other in windows):
                raise ValueError(f'{target["name"]} 与另一个内标具有相同的离子质量和重叠的 RT 窗口')
            windows.append((lo, hi, target["id"]))
    return standards, settings


def _fit_emg(x, y, width, cadence):
    """Fit a normalized EMG shape. Its integral is used only to delineate the measured trace."""
    steps = np.diff(x)
    if not steps.size or np.any(steps <= 0) or not np.isfinite(steps).all():
        return None
    cadence = min(cadence, float(np.median(steps)))
    origin = x[np.argmax(y)]
    x = x - origin
    span = x[-1] - x[0]
    if not 0 < cadence < span or y.max() <= 0:
        return None
    scale = y.max()
    initial_sigma = float(np.clip(width, cadence / 4, min(span, max(cadence, span / 12))))

    def model(params):
        area, skew, loc, sigma = params
        return area * exponnorm.pdf(x, skew, loc=loc, scale=sigma)

    fit = least_squares(lambda p: model(p) - y / scale, [initial_sigma * 3, 2, -initial_sigma, initial_sigma],
                        bounds=([0., .05, x[0] - span, cadence / 4], [span * 10, 25., x[-1], span]),
                        loss="soft_l1", f_scale=.025, max_nfev=140)
    if not fit.success:
        return None
    predicted = model(fit.x) * scale
    if np.linalg.norm(predicted - y) > .20 * np.linalg.norm(y):
        return None
    area, skew, loc, sigma = fit.x
    return lambda t: area * scale * exponnorm.pdf(t - origin, skew, loc=loc, scale=sigma)


def _integration_window(rt, peak, cadence):
    apex = peak["apex_index"]
    width = max(4 * cadence, min(.30, .055 + .007 * rt[apex]))
    left, right = np.searchsorted(rt, [rt[apex] - 3 * width, rt[apex] + 8 * width])
    return (max(peak["left_valley_index"], min(peak["left_index"], left)),
            min(peak["right_valley_index"], max(peak["right_index"], right)), width)


def _edge_levels(raw):
    n = max(2, min(8, len(raw) // 8))
    return raw[:n], raw[-n:]


def _half_height(x, y, apex):
    height = y[apex]
    if height <= 0:
        return 0, None, None, None
    before = np.flatnonzero(y[:apex] < .5 * height)
    after = np.flatnonzero(y[apex + 1:] < .5 * height)
    lower = int(before[-1] + 1) if before.size else 0
    upper = apex + int(after[0]) + 1 if after.size else len(x)
    left = np.interp(.5 * height, y[lower-1:lower+1], x[lower-1:lower+1]) if before.size else None
    right = np.interp(.5 * height, y[upper-1:upper+1][::-1], x[upper-1:upper+1][::-1]) if after.size else None
    return upper - lower, float(right - left) if left is not None and right is not None else None, left, right


def _baseline_runs(low):
    return np.flatnonzero(low[:-2] & low[1:-1] & low[2:])


def _tail_window(rt, y, right, apex, left, limit, width, baseline, floor, predict):
    if predict is None:
        return right
    while right < limit:
        x = rt[left:right + 1]
        low = (y[left:right + 1] - baseline <= floor) & (predict(x) <= floor)
        if np.any(_baseline_runs(low) >= apex - left):
            break
        next_rt = rt[right] + max(width, rt[right] - rt[apex])
        right = min(limit, max(right + 1, int(np.searchsorted(rt, next_rt))))
    return right


def _single_peak(rt, y, peak, cadence, fit_tail):
    apex = peak["apex_index"]
    left, right, width = _integration_window(rt, peak, cadence)
    x, raw = rt[left:right + 1], y[left:right + 1]
    local = apex - left
    edge = min(_edge_levels(raw), key=np.median)
    baseline = float(np.median(edge))
    differences = np.diff(edge)
    noise = 1.4826 * np.median(np.abs(differences - np.median(differences))) / math.sqrt(2)
    corrected = np.maximum(0., raw - baseline)
    floor = max(3 * noise, .001 * corrected[local])
    _, _, leading, trailing = _half_height(x, corrected, local)
    predict = None
    if fit_tail and len(raw) >= 8 and leading is not None and trailing is not None:
        if trailing - x[local] > 1.25 * (x[local] - leading):
            predict = _fit_emg(x, corrected, width, cadence)
    right = _tail_window(rt, y, right, apex, left, peak["right_valley_index"], width, baseline, floor, predict)
    x, corrected = rt[left:right + 1], np.maximum(0., y[left:right + 1] - baseline)
    low = corrected <= floor
    if predict is not None:
        low &= predict(x) <= floor
    runs = _baseline_runs(low)
    before, after = runs[runs + 2 <= local], runs[runs >= local]
    lower = before[-1] + 2 if before.size else 0
    upper = after[0] if after.size else len(x) - 1
    seg_x, seg_y = x[lower:upper + 1], corrected[lower:upper + 1]
    left_edge = bool(apex == 0 or (left == 0 and not before.size and not low[0]))
    right_edge = bool(apex == len(rt) - 1 or (right == len(rt) - 1 and not after.size and not low[-1]))
    above, fwhm, _, _ = _half_height(x, corrected, local)
    qc = ["Truncated_Peak"] if left_edge or right_edge else []
    if corrected[local] > 0 and above < 5:
        qc.append("Severely_Undersampled" if above < 3 else "Low_Sampling_Density")
    return dict(rt_start=float(seg_x[0]), rt_end=float(seg_x[-1]), baseline=baseline,
                method="EMG Raw Trapezoid" if predict is not None else "Raw Trapezoid",
                integration_method="single_emg", area_m0=float(trapezoid(seg_y, seg_x)),
                trace=(seg_x, seg_y), left_boundary_limited=not before.size, right_boundary_limited=not after.size,
                acquisition_left_truncated=left_edge, acquisition_right_truncated=right_edge,
                points_above_half_height=above, fwhm_min=fwhm,
                local_scan_interval_min=float(np.median(np.diff(seg_x))) if len(seg_x) > 1 else None, qc_flags=qc)


def _bounded_peak_clusters(signal, peaks):
    if len(peaks) == 1:
        yield peaks
        return
    right = np.array([p["right_valley_index"] for p in peaks[:-1]])
    left = np.array([p["left_valley_index"] for p in peaks[1:]])
    height = np.array([p["height"] for p in peaks])
    ratios = signal[right] / np.minimum(height[:-1], height[1:])
    breaks = 1 + np.flatnonzero((right != left) | (ratios <= .10))
    bounds = np.r_[0, breaks, len(peaks)]
    pending = list(zip(bounds[:-1], bounds[1:]))[::-1]
    while pending:
        lo, hi = pending.pop()
        if hi - lo <= 5:
            yield peaks[lo:hi]
            continue
        split = lo + 1 + np.argmin(ratios[lo:hi - 1])
        pending.extend(((split, hi), (lo, split)))


def _emg_components(x, parameters):
    area, mu, sigma, tau = parameters.T
    u = (x[:, None] - mu) / sigma
    ratio = sigma / tau
    z = (ratio - u) / math.sqrt(2)
    # The erfcx form is stable for positive z. For negative z, its equivalent
    # erfc form has a nonpositive exponential and avoids the erfcx overflow.
    scaled = np.exp(-.5 * u**2) * erfcx(np.maximum(z, 0.))
    tail = np.exp(np.minimum(ratio * (.5 * ratio - u), 0.)) * erfc(z)
    return area / (2 * tau) * np.where(z >= 0., scaled, tail)


def _fit_coupled_emg(x, raw, apex, fwhm):
    if len(x) <= 2 + 4 * len(apex) or raw.max() <= 0:
        return None, None, None, None
    scale, origin = raw.max(), x[0]
    t, y = x - origin, raw / scale
    apex, span = apex - origin, t[-1]
    cadence = np.median(np.diff(t))
    midpoints = (apex[:-1] + apex[1:]) / 2
    mu_min = np.maximum(apex - .5 * fwhm, np.r_[-np.inf, midpoints])
    mu_max = np.minimum(apex + .5 * fwhm, np.r_[midpoints, np.inf])
    spread = np.maximum(fwhm / 2.355, cadence / 3)
    low = np.column_stack((np.full(len(apex), 1e-12), mu_min, np.full(len(apex), cadence / 5),
                           np.full(len(apex), cadence / 20)))
    high = np.column_stack((np.full(len(apex), 10 * span), mu_max, np.full(len(apex), span),
                            np.full(len(apex), span)))
    bounds = np.r_[0., 0., low.ravel()], np.r_[1., 1., high.ravel()]
    edges = np.array([np.median(edge) for edge in _edge_levels(y)])
    slope = t / span

    def residual(p):
        fitted = np.interp(slope, [0., 1.], p[:2]) + _emg_components(t, p[2:].reshape(-1, 4)).sum(axis=1)
        return fitted - y

    best = None
    for skew in (.5, 1.5):
        tail = spread * skew
        initial = np.column_stack((np.maximum(np.interp(apex, t, y) - np.mean(edges), .02)
                                   * spread * 2.5, apex - .7 * tail, spread, tail))
        start = np.clip(np.r_[edges, initial.ravel()], *bounds)
        fit = least_squares(residual, start, bounds=bounds, method="trf", x_scale="jac", max_nfev=240)
        if fit.success and (best is None or fit.cost < best.cost):
            best = fit
    if best is None:
        return None, None, None, None
    quality = float(r2_score(y, y + best.fun))
    if quality < .90 or np.linalg.matrix_rank(best.jac) < best.x.size:
        return None, None, None, quality
    params = best.x[2:].reshape(-1, 4).copy()
    params[:, 0] *= scale
    return params[:, 0], _emg_components(t, params), np.interp(slope, [0., 1.], best.x[:2]) * scale, quality


def _coupled_peak_integrations(rt, y, peaks, cadence):
    left = _integration_window(rt, peaks[0], cadence)[0]
    right = _integration_window(rt, peaks[-1], cadence)[1]
    x, raw = rt[left:right + 1], y[left:right + 1]
    apex = np.array([p["apex_index"] for p in peaks])
    fwhm = np.maximum([p["fwhm_min"] for p in peaks], cadence)
    areas, traces, baseline, quality = _fit_coupled_emg(x, raw, rt[apex], fwhm)
    if areas is None:
        baseline = np.interp(x, x[[0, -1]], [np.median(edge) for edge in _edge_levels(raw)])
    else:
        total = traces.sum(axis=1)
    for index, peak in enumerate(peaks):
        record = _single_peak(rt, y, peak, cadence, False)
        if areas is None:
            lo = max(left, peak["left_valley_index"]) - left
            hi = min(right, peak["right_valley_index"]) - left + 1
            seg_x = x[lo:hi]
            signal = np.maximum(0., raw[lo:hi] - baseline[lo:hi])
            method, integration_method = "Valley Drop", "valley_drop_fallback"
            area = trapezoid(signal, seg_x)
        else:
            seg_x, signal = x, traces[:, index]
            method, integration_method = "Coupled EMG", "coupled_multi_emg"
            area = areas[index]
            # Coeluting receiver components share one isotope leak at each RT.
            record["_type_ii_share"] = np.divide(signal, total, out=np.zeros_like(signal), where=total > 0.)
        yield dict(record, rt_start=float(seg_x[0]), rt_end=float(seg_x[-1]),
                   cluster_rt_start=float(x[0]), cluster_rt_end=float(x[-1]), cluster_peak_count=len(peaks),
                   baseline=float(baseline[apex[index] - left]), method=method, integration_method=integration_method,
                   emg_r_squared=quality, trace=(seg_x, signal), area_m0=float(area))


def integrate_rplc_peaks(rt, signal, peaks, *, fit_tail=True):
    """Integrate peak areas without allowing a shared chromatographic tail to count twice."""
    if not peaks:
        return []
    tx, y = np.asarray(rt, dtype=float), np.asarray(signal, dtype=float)
    cadence = float(np.median(np.diff(tx)))
    if not fit_tail:
        return [_single_peak(tx, y, peak, cadence, False) for peak in peaks]
    integrated = []
    for cluster in _bounded_peak_clusters(y, peaks):
        if len(cluster) == 1:
            integrated.append(_single_peak(tx, y, cluster[0], cadence, True))
        else:
            integrated.extend(_coupled_peak_integrations(tx, y, cluster, cadence))
    return integrated


def _blocking_peak_qc(integration):
    return set(integration.get("qc_flags", ())) & {
        "Truncated_Peak", "Severely_Undersampled", "Incomplete_TypeII_Donor", "TypeII_Overcorrection",
        "Shared_Analyte_IS_Signal", "Duplicate_IS_Signal", "Potential_Unconfigured_TypeII_Donor",
    }


def type_ii_candidate(ion, ms1_ppm):
    """Mass-only monitor for the adjacent unsaturation series, with the same label and adduct."""
    if not ion["formula"]:
        return None
    atoms = _parse(ion["formula"])
    if atoms["H"] < 2 or not atoms["C"]:
        return None
    donor = _ion(_combine(atoms, loss={"H": 2}), ion["z"])
    mass = float(donor["exact_mz"])
    receiver = float(ion["exact_mz"])
    _, (_, envelope) = isotope_envelope(donor["formula"])
    components = [(shift, ratio) for shift, ratio in envelope
                  if abs(mass + shift - receiver) <= receiver * ms1_ppm * 1e-6]
    if components:
        return mass, components
    return None


def _correct_isotopes(features, targets, ms1_ppm, settings, donor_monitors=None):
    series = defaultdict(list)
    for f in features:
        target = targets[f.get("quant_target_id",f["target_id"])]
        if not f["formula"] or f["flags"] or f["adduct"] == "H-H2O":
            continue
        atoms = _parse(f["formula"])
        fixed = tuple(sorted((el, n) for el, n in atoms.items() if el != "H" and n))
        key = (target["head"].upper(), f["adduct"], f["polarity"], fixed)
        series[key].append((target["double_bonds"], f))
    for group in series.values():
        by_db = defaultdict(list)
        for db, feature in sorted(group, key=lambda item: (-item[0], item[1]["rt_apex"])):
            integration = feature["_quant_signal"]
            tx, initial = integration["trace"]
            corrected = initial.copy()
            share = integration.get("_type_ii_share", 1.)
            details, potential = [], []
            observed, covered_apexes = set(), set()
            qc = list(integration.get("qc_flags", []))
            if settings["type_ii"]:
                for donor, donor_x, donor_y, envelope in by_db[db + 1]:
                    if min(tx[-1], donor_x[-1]) <= max(tx[0], donor_x[0]):
                        continue
                    tol = feature["mz"] * ms1_ppm * 1e-6
                    if abs(feature.get("quant_exact_mz",feature["mz"]) -
                           donor.get("quant_exact_mz",donor["mz"]) - 2.01565006) > .00001:
                        continue
                    peak_key = donor.get("signal_id") or (round(donor["mz"], 7), round(donor["rt_apex"], 6))
                    if peak_key in observed:
                        continue
                    overlap = [(shift, r) for shift, r in envelope
                               if abs(donor["mz"] + shift - feature["mz"]) <= tol]
                    if not overlap:
                        continue
                    observed.add(peak_key)
                    covered_apexes.add(donor["rt_apex"])
                    if _blocking_peak_qc(donor["quant_integration"]):
                        if "Incomplete_TypeII_Donor" not in qc:
                            qc.append("Incomplete_TypeII_Donor")
                        continue
                    interference = np.interp(tx, donor_x, donor_y, left=0., right=0.) * sum(r for _, r in overlap) * share
                    corrected -= interference
                    details.append(dict(feature_id=donor["id"], mz=donor["mz"], rt_apex=donor["rt_apex"],
                                        shifts_da=[shift for shift, _ in overlap],
                                        estimated_area=float(trapezoid(interference, tx))))
            monitor = (donor_monitors or {}).get((feature.get("quant_target_id",feature["target_id"]), feature["adduct"]))
            if monitor:
                mass, components, donor_peaks = monitor
                ratio = sum(r for _, r in components)
                for apex, (donor_x, donor_y) in donor_peaks:
                    if apex in covered_apexes or min(tx[-1], donor_x[-1]) <= max(tx[0], donor_x[0]):
                        continue
                    estimate = float(trapezoid(np.interp(tx, donor_x, donor_y, left=0., right=0.) * ratio * share, tx))
                    if estimate > 0:
                        potential.append(dict(mz=mass, rt_apex=apex, estimated_area=estimate,
                                              shifts_da=[shift for shift, _ in components]))
                if sum(d["estimated_area"] for d in potential) > _TYPE_II_QC_FRACTION * integration["area_m0"]:
                    qc.append("Potential_Unconfigured_TypeII_Donor")
            overcorrected = float(trapezoid(np.maximum(0., -corrected), tx))
            if overcorrected > _TYPE_II_QC_FRACTION * integration["area_m0"]:
                qc.append("TypeII_Overcorrection")
            corrected = np.maximum(0., corrected)
            # Coupled EMG provides a full model area. The measured RT segment
            # determines only how much Type-II interference was subtracted.
            removed = float(trapezoid(initial - corrected, tx))
            area = max(0., integration["area_m0"] - removed)
            fraction, (_, envelope) = isotope_envelope(feature["formula"])
            factor = 1 / fraction if settings["type_i"] else 1.
            feature["quant_integration"] = dict(
                (k, v) for k, v in integration.items() if k not in ("trace", "_type_ii_share")
            ) | dict(type_ii_removed=max(0., integration["area_m0"] - area), type_ii_donors=details,
                     corrected_m0_area=area, corrected_total_area=area * factor,
                     monoisotopic_fraction=fraction, correction_factor=factor,
                     type_ii_overcorrected_area=overcorrected, type_ii_potential_donors=potential, qc_flags=qc)
            by_db[db].append((feature, tx, corrected, envelope))


def _ridge_coordinates(rt, db, center, scale, db_center, db_scale):
    r = (np.asarray(rt) - center) / scale
    return np.column_stack((r, r * r, (np.asarray(db) - db_center) / db_scale))


def _ridge_design(rows):
    rt = np.asarray([r["rt"] for r in rows])
    db = np.asarray([r["double_bonds"] for r in rows])
    return (float(rt.mean()), max(float(np.ptp(rt)) / 2, .01),
            float(db.mean()), max(float(np.std(db)), 1.))


def _loo_errors(x, y):
    errors = np.empty(len(y))
    for train, held in LeaveOneOut().split(x):
        errors[held] = y[held] - Ridge(alpha=.01).fit(x[train], y[train]).predict(x[held])
    return errors


def _anchor_chain_features(row):
    return row.get("chain_features") or chain_response_features((), row["double_bonds"])


def _supports_chain_response(rows):
    resolved = [row["chain_features"] for row in rows if row.get("chain_features") is not None]
    return len(resolved) >= 3 and bool(np.any(np.ptp(resolved, axis=0) > 0.))


class _ChainResponse:
    def __init__(self, rows):
        self.origin = float(np.mean([row["rt"] for row in rows]))
        design = np.array([self.coordinates(row["rt"], _anchor_chain_features(row)) for row in rows])
        self.scaler = StandardScaler().fit(design)
        self.ridge = Ridge(alpha=.01).fit(self.scaler.transform(design), np.log([row["response"] for row in rows]))

    def coordinates(self, rt, structure):
        centered = rt - self.origin
        return centered, centered**2, *structure

    def gradient(self, rt):
        point = self.coordinates(rt, self.scaler.mean_[2:])
        return self.ridge.predict(self.scaler.transform([point]))[0]

    def chain_delta(self, structure):
        centered = (np.asarray(structure) - self.scaler.mean_[2:]) / self.scaler.scale_[2:]
        return float(centered @ self.ridge.coef_[2:])


def _calibration_errors(rows):
    if not _supports_chain_response(rows):
        x = _ridge_coordinates([row["rt"] for row in rows], [row["double_bonds"] for row in rows],
                               *_ridge_design(rows))
        return _loo_errors(x, np.log([row["response"] for row in rows]))
    errors = np.empty(len(rows))
    for train, held in LeaveOneOut().split(rows):
        model = _ChainResponse([rows[i] for i in train])
        row = rows[held[0]]
        errors[held] = math.log(row["response"]) - model.gradient(row["rt"]) - model.chain_delta(
            _anchor_chain_features(row))
    return errors


def _exclude_is_outliers(anchors):
    excluded = []
    while len(anchors) >= 4:
        errors = _calibration_errors(anchors)
        candidates = np.flatnonzero((errors < math.log(.65)) | (errors > math.log(1.35)))
        if not candidates.size:
            break
        # Refit after removing each suspect so a high-leverage contaminant
        # cannot make several internally consistent standards look anomalous.
        def remaining_error(index):
            remaining = anchors[:index] + anchors[index + 1:]
            return float(np.median(np.abs(_calibration_errors(remaining))))

        worst = min(candidates, key=lambda j: (remaining_error(j), -abs(errors[j])))
        excluded.append(dict(anchors.pop(worst), log_residual=float(errors[worst]), flag="IS_QC_Warning"))
    return excluded


class ResponseCurve:
    """Fit one class, polarity and measured adduct set within a single injection."""

    def __init__(self, standards):
        self.anchors = sorted(standards, key=lambda row: row["rt"])
        self.excluded = _exclude_is_outliers(self.anchors)
        n = len(self.anchors)
        self._chain = _ChainResponse(self.anchors) if _supports_chain_response(self.anchors) else None
        if self._chain is not None or n >= 4:
            self.name = "Multi-IS Ridge Curve"
            if self._chain is None:
                self._coordinates = _ridge_design(self.anchors)
                x = _ridge_coordinates([row["rt"] for row in self.anchors],
                                       [row["double_bonds"] for row in self.anchors], *self._coordinates)
                self._model = Ridge(alpha=.01).fit(x, np.log([row["response"] for row in self.anchors]))
        elif n >= 2:
            self.name = "Piecewise Linear IS"
            nodes = defaultdict(list)
            for anchor in self.anchors:
                nodes[anchor["rt"]].append(anchor["response"])
            self._nodes = tuple(nodes), tuple(sum(values) / len(values) for values in nodes.values())
        else:
            self.name = "Single-IS Fallback" if n else None

    def diagnostics(self):
        if not self.anchors:
            return dict(anchor_count=0, unique_rt_count=0, qc_flags=["No_Eligible_Internal_Standards"],
                        chain_response_enabled=False)
        times = sorted({row["rt"] for row in self.anchors})
        bonds = [row["double_bonds"] for row in self.anchors]
        flags = []
        if len(times) < len(self.anchors):
            flags.append("Repeated_Anchor_RT")
        if len(self.anchors) == 1:
            flags.append("Single_Anchor")
        loo = None
        if self.name == "Multi-IS Ridge Curve":
            if min(bonds) == max(bonds):
                flags.append("No_DB_Variation")
            loo = [math.expm1(error) if error < 709 else None for error in _calibration_errors(self.anchors)]
        return dict(anchor_count=len(self.anchors), unique_rt_count=len(times), rt_min=times[0], rt_max=times[-1],
                    db_min=min(bonds), db_max=max(bonds), chain_response_enabled=self._chain is not None,
                    max_anchor_gap_min=max((b - a for a, b in zip(times, times[1:])), default=None),
                    loo_observed_over_predicted=loo, qc_flags=flags)

    def chain_factor(self, db, structure):
        if self._chain is None:
            return 1.
        if structure is None:
            structure = chain_response_features((), db)
        delta = self._chain.chain_delta(structure)
        return math.exp(float(np.clip(delta, -math.log(2.), math.log(2.))))

    def predict(self, rt, db, structure=None):
        if not self.anchors:
            raise ValueError("响应模型没有有效内标")
        if len(self.anchors) == 1:
            return self.anchors[0]["response"], False
        first, last = self.anchors[0], self.anchors[-1]
        clamped = rt < first["rt"] or rt > last["rt"]
        rt = min(max(rt, first["rt"]), last["rt"])
        if self._chain is not None:
            return math.exp(self._chain.gradient(rt)) * self.chain_factor(db, structure), clamped
        if self.name == "Multi-IS Ridge Curve":
            pred = self._model.predict(_ridge_coordinates([rt], [db], *self._coordinates))[0]
            return math.exp(pred), clamped
        return float(np.interp(rt, *self._nodes)), clamped


def _quant_fields(*, response=None, concentration=None, factor=None, model=None, flags=()):
    return dict(Calculated_Concentration=concentration, Concentration_Unit="µM" if concentration is not None else None,
                Quant_Model_Used=model, Effective_IS_Response=response, Isotopic_Correction_Factor=factor,
                Quant_Flag=" | ".join(flags) or "Normal")


def _area(feature, field="corrected_total_area"):
    return feature.get("quant_integration", {}).get(field, 0.)


def quantify_groups(groups, targets, settings, ms1_ppm, *, donor_monitors=None):
    """Apply physical corrections before calibrating each matched analyte/adduct group."""
    all_features = [f for group in groups for f in group]
    standards = {ident: t for ident, t in targets.items() if t.get("is_internal_standard")}
    is_groups = defaultdict(list)
    roles = defaultdict(set)
    for f in all_features:
        if f.get("signal_id"):
            roles[f["signal_id"]].add(f["target_id"])
    for f in all_features:
        integration = f.get("_quant_signal")
        if integration is None:
            continue
        sources = roles.get(f.get("signal_id"), set())
        standards_on_signal = sources & standards.keys()
        if standards_on_signal and sources - standards.keys():
            integration["qc_flags"].append("Shared_Analyte_IS_Signal")
        elif len(standards_on_signal) > 1:
            integration["qc_flags"].append("Duplicate_IS_Signal")

    _correct_isotopes(all_features, targets, ms1_ppm, settings, donor_monitors)

    def eligible(f):
        q = f.get("quant_integration", {})
        return not _blocking_peak_qc(q) and _area(f) > 0

    for group in groups:
        if group[0]["target_id"] in standards:
            is_groups[group[0]["target_id"]].append(group)
    models, used_models = {}, set()

    def calibration(head, polarity, adducts):
        key = (head, polarity, adducts)
        if key not in models:
            anchors = []
            for ident, target in standards.items():
                if target["head"] != head:
                    continue
                options = []
                for group in is_groups[ident]:
                    selected = [f for f in group if f["polarity"] == polarity and f["adduct"] in adducts and eligible(f)]
                    if len(selected) == len(adducts):
                        options.append(selected)
                if options:
                    chosen = max(options, key=lambda selection: sum(_area(f) for f in selection))
                    area = sum(_area(f) for f in chosen)
                    response = area / target["concentration"]
                    if math.isfinite(response) and response > 0:
                        anchors.append(dict(is_name=target["name"], rt=max(chosen, key=_area)["rt_apex"],
                                            double_bonds=target["double_bonds"], response=response,
                                            chain_features=target["chain_features"], area_total=area, feature_ids=[f["id"] for f in chosen]))
            curve = models[key] = ResponseCurve(anchors)
            curve.id = f"CAL{len(models)}"
        return models[key]

    quantified_signals = set()
    for group in groups:
        target = targets[group[0].get("quant_target_id",group[0]["target_id"])]
        if target.get("is_internal_standard"):
            continue
        original = next((f for f in group if f["quantifier"]), None)
        for feature in group:
            feature["quantifier"] = False
            flags = feature.get("quant_integration", {}).get("qc_flags", [])
            labels = [row["flag"] for row in feature["flags"] if row["flag"] == "ecn_manifold_outlier"]
            if feature["duplicate_status"] == "collapsed_secondary_rt":
                labels.append(feature["duplicate_status"])
            feature.update(_quant_fields(flags=labels or flags or ["Not_Quantifier" if original else "Excluded_Feature"]))
        if original is None:
            continue
        if not target["head"]:
            original.update(_quant_fields(flags=["Missing_Lipid_Composition"]))
            continue

        candidate_ions = [f for f in group if (f["is_primary_peak"] or f.get("targeted_quantification")) and eligible(f)]
        if not candidate_ions:
            q = original.get("quant_integration", {})
            original.update(_quant_fields(factor=q.get("correction_factor"),
                                          flags=q.get("qc_flags") or ["Below_Quantifiable_Signal"]))
            continue
        signals = {f["signal_id"] for f in candidate_ions if f.get("signal_id")}
        if signals & quantified_signals:
            original.update(_quant_fields(flags=["Shared_Analyte_Signal"]))
            continue

        candidates = []
        for f in candidate_ions:
            selected = [a for a in candidate_ions if a["polarity"] == f["polarity"]] if settings["sum_adducts"] else [f]
            adducts = tuple(sorted(a["adduct"] for a in selected))
            curve = calibration(target["head"].upper(), f["polarity"], adducts)
            if curve.anchors:
                candidates.append((f, selected, adducts, curve))
        if not candidates:
            q = original.get("quant_integration", {})
            original.update(_quant_fields(factor=q.get("correction_factor"),
                                          flags=[*q.get("qc_flags", []), "No_Matching_Internal_Standard"]))
            continue
        representative, selected, adducts, curve = max(
            candidates, key=lambda c: (all("Low_Sampling_Density" not in a["quant_integration"]["qc_flags"] for a in c[1]),
                                       len(c[3].anchors), c[0]["area"]))
        area_m0 = sum(_area(f, "corrected_m0_area") for f in selected)
        area_total = sum(_area(f) for f in selected)
        factor = area_total / area_m0
        flags = list(dict.fromkeys(flag for f in selected for flag in f["quant_integration"]["qc_flags"]))
        structure = representative.get("_quant_chain_features", target["chain_features"])
        try:
            response, clamped = curve.predict(representative["rt_apex"], target["double_bonds"], structure)
        except OverflowError:
            response, clamped = 0., False
        concentration = area_total / response if response > 0 and math.isfinite(response) else math.inf
        if not math.isfinite(concentration):
            representative.update(_quant_fields(factor=factor, flags=[*flags, "Invalid_IS_Response"]))
            continue
        if clamped:
            flags.append("Extrapolated_Clamped")
        if curve.excluded:
            flags.append("IS_Outlier_Excluded")
        if curve.name == "Multi-IS Ridge Curve":
            anchor_db = [p["double_bonds"] for p in curve.anchors]
            if not min(anchor_db) <= target["double_bonds"] <= max(anchor_db):
                flags.append("DB_Outside_Calibration_Range")
        representative["quantifier"] = True
        representative["quant_chain_response_factor"] = curve.chain_factor(target["double_bonds"], structure)
        representative["quant_chain_features"] = structure or chain_response_features((), target["double_bonds"])
        representative["quant_adducts"] = list(adducts)
        representative["quant_calibration_id"] = curve.id
        representative["quant_feature_ids"] = [f["id"] for f in selected]
        representative["quant_area_total"] = area_total
        representative["quant_is_rt_distance_min"] = min(abs(representative["rt_apex"] - a["rt"]) for a in curve.anchors)
        representative.update(_quant_fields(response=response, concentration=concentration, factor=factor,
                                            model=curve.name, flags=flags))
        quantified_signals.update(signals)
        used_models.add(curve)

    report = []
    for ident, standard in standards.items():
        observed = [f for g in is_groups[ident] for f in g]
        report.append(dict(id=ident, is_name=standard["name"], lipid_class=standard["head"], formula=standard["formula"],
                           concentration=standard["concentration"], unit="µM", double_bonds=standard["double_bonds"],
                           status=("Detected" if any(eligible(f) for f in observed) else "Ineligible" if observed else "Missing"),
                           features=[{key: f[key] for key in
                                      ("id", "adduct", "polarity", "mz", "rt_apex", "area", "quant_integration", "signal_id",
                                      "has_ms2", "extraction_source", "fwhm_min", "predicted_rt_min",
                                      "rt_residual_min", "rt_filter_status")}
                                     for f in observed if "quant_integration" in f]))
    calibration_rows = [dict(id=curve.id, lipid_class=head, polarity=polarity, adducts=adducts, model=curve.name,
                             used=curve in used_models, anchors=curve.anchors, excluded=curve.excluded,
                             **curve.diagnostics())
                        for (head, polarity, adducts), curve in models.items()]
    exclusions = [dict(row, lipid_class=head, polarity=polarity, adducts=adducts)
                  for (head, polarity, adducts), curve in models.items() if curve in used_models
                  for row in curve.excluded]
    rejected = [
        dict(is_name=record["is_name"], feature_id=f["id"],
             flags=sorted(_blocking_peak_qc(f["quant_integration"])))
        for record in report for f in record["features"] if _blocking_peak_qc(f["quant_integration"])
    ]
    return dict(settings=settings, standards=report, calibrations=calibration_rows, qc_warnings=exclusions,
                rejected_standard_peaks=rejected,
                type_ii_scope="configured_targets_and_internal_standards" if settings["type_ii"] else "disabled",
                type_ii_candidate_policy="mass_only_qc" if settings["type_ii"] else "disabled",
                type_ii_qc_fraction=_TYPE_II_QC_FRACTION)
