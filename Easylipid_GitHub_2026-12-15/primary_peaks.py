"""Select one reportable retention time per lipid assignment and adduct."""
from bisect import bisect_left, bisect_right
from collections import defaultdict
import math

from ecn_rt import OUTLIER, RT_FIELDS, has_structural_ms2
from lipid_isotopes import isotope_conflict, isotope_cosine
from lipid_ms import _RULES, _combine, _formula, _parse
from mzml_signal import xic_shape

SECONDARY = "collapsed_secondary_rt"
DISTANT = "distant_isobaric_ambiguity"
ADDUCT_RT_TOL = .05
ADDUCT_SHAPE_MIN = .75
LINKABLE_ADDUCTS = {"H","Na","NH4","K"}
RT_LINK_FIELDS = ("rt_sync_source","rt_anchor_min","rt_anchor_feature_id","adduct_coelution_score",
                  "adduct_group_status","undetected_sibling_adducts")
PRIMARY_FIELDS = ("is_primary_peak", "peak_rank", "duplicate_status", "Primary_Peak_Score", "primary_feature_id", "primary_tier", "rt_selection_status")


def species_name(row):
    head, chains, _, _, _, c, d = row
    prefix = chains[0][:2] if chains[0].startswith(("O-","P-")) else ""
    if head in ("SM","Cer"):
        oxygen = {"m":1,"d":2,"t":3}[chains[0][0]] + int(chains[1].startswith("h"))
        return f"{head} {c}:{d};O{oxygen}"
    return f"{head} {prefix}{c}:{d}"


def _neutral_key(head, adduct, formula):
    return head.upper(), _formula(_combine(_parse(formula), loss=_parse(_RULES["adducts"][adduct]["delta"])))


def _recovered_assignment(feature, target, method, isotope, anchor=None):
    chains = tuple(chain["label"] for chain in target["parsed"])
    carbon = sum(chain["C"] for chain in target["parsed"])
    db = sum(chain["D"] for chain in target["parsed"])
    head, adduct, formula = target["head"], feature["adduct"], feature["formula"]
    label = species_name((head, chains, None, adduct, formula, carbon, db))
    row = dict(Identified_Lipid=label, LSI_Confidence_Level=4, FCG_Causal_Score=None, FCG_Margin=None,
               FCG_Null_ZScore=None, Isomer_Fraction=None, Deconvolution_Status="Aggregate_Annotation",
               lipid_class=head, ion_formula=formula, inferred_adduct=adduct, total_carbons=carbon,
               double_bonds=db, chain_labels=(), isotope_cosine=isotope, evidence={}, geometry=[],
               position_label=None, annotation_flag=method, fragment_response_calibrated=None,
               Calculated_Concentration=None, **{field: feature[field] for field in RT_FIELDS})
    if anchor is not None:
        row.update({key:feature[key] for key in RT_LINK_FIELDS if key in feature})
    feature.update(peak_rescue_method=method, _quant_chain_features=None,
                   _fcg=dict(status="Aggregate_Annotation", assignments=[row]))


def _feature_key(feature, target):
    rows = (feature.get("_fcg") or {}).get("assignments",())
    head = rows[0]["lipid_class"] if rows else target["head"]
    return _neutral_key(head,feature["adduct"],feature["formula"]) if head and feature["formula"] else None


def _structural_rows(feature):
    return [row for row in (feature.get("_fcg") or {}).get("assignments",()) if has_structural_ms2(row)
            and row["rt_filter_status"] != OUTLIER and row.get("isf_status") != "isf_confirmed"]


def _adduct_anchors(features):
    anchors = [f for f in features if _structural_rows(f) and not f["flags"] and f["has_ms2"]]
    return sorted(anchors,key=lambda f:(f["rt_apex"],f["id"]))


def _eligible_isotope(feature):
    envelope = feature["isotope"]
    cosine = isotope_cosine(envelope)
    conflict = (envelope["possible_multicharge"] or envelope.get("likely_type_ii_isotope")
                or isotope_conflict(envelope) or not envelope["M0_intensity"])
    return not conflict and (cosine is None or cosine >= .95),cosine


def _try_adduct_link(feature, target, anchors, times):
    apex, adduct = feature["rt_apex"], feature["adduct"]
    siblings = [f for f in anchors if f["adduct"] != adduct and f["polarity"] == feature["polarity"]]
    if not siblings or _structural_rows(feature):
        return False
    lo, hi = bisect_left(times,apex-ADDUCT_RT_TOL-1e-10),bisect_right(times,apex+ADDUCT_RT_TOL+1e-10)
    local = [(xic_shape(feature,f),f) for f in anchors[lo:hi] if f["adduct"] != adduct
             and f["polarity"] == feature["polarity"]]
    local = sorted(((r,f) for r,f in local if r >= ADDUCT_SHAPE_MIN),key=lambda pair:(-pair[0],pair[1]["id"]))
    eligible, cosine = _eligible_isotope(feature)
    if local and eligible and not feature["flags"] and target["parsed"]:
        shape, anchor = local[0]
        if any(abs(f["rt_apex"]-anchor["rt_apex"]) > ADDUCT_RT_TOL for _,f in local):
            return False
        feature.update(adduct_coelution_score=shape, rescue_parent_feature_id=anchor["id"],
                       rt_sync_source="anchored_by_sibling_adduct", rt_anchor_min=anchor["rt_apex"],
                       rt_anchor_feature_id=anchor["id"], adduct_group_status="coeluting_adduct")
        rows = (feature.get("_fcg") or {}).get("assignments",())
        if rows:
            for row in rows:
                row.update({key:feature[key] for key in RT_LINK_FIELDS})
        else:
            _recovered_assignment(feature,target,"MS1_Coeluting_Adduct",cosine,anchor)
        return True
    if not local and max(f["rt_apex"] for f in siblings)-min(f["rt_apex"] for f in siblings) <= ADDUCT_RT_TOL:
        anchor = min(siblings,key=lambda f:abs(f["rt_apex"]-apex))
        if abs(anchor["rt_apex"]-apex) > ADDUCT_RT_TOL:
            feature.update(adduct_group_status=DISTANT, rt_anchor_feature_id=anchor["id"],
                           rt_anchor_min=anchor["rt_apex"])
            return True
    return False


def rescue_ms1(features, targets):
    groups = defaultdict(list)
    for feature in features:
        if feature["adduct"] in LINKABLE_ADDUCTS:
            key = _feature_key(feature,targets[feature["target_id"]])
            if key is not None:
                groups[key].append(feature)
    for members in groups.values():
        anchors = _adduct_anchors(members)
        times = [f["rt_apex"] for f in anchors]
        for feature in members:
            target = targets[feature["target_id"]]
            handled = _try_adduct_link(feature,target,anchors,times)
            if not handled and not feature["flags"]:
                _ecn_rescue(feature,target)
        for anchor in anchors:
            _missing_adducts(anchor,members,targets[anchor["target_id"]])


def _missing_adducts(anchor, members, target):
    requested = LINKABLE_ADDUCTS.intersection(target["ions"]) - {anchor["adduct"]}
    observed = {f["adduct"] for f in members if f["adduct"] in requested and not f["flags"]
                and abs(f["rt_apex"]-anchor["rt_apex"])<=ADDUCT_RT_TOL+1e-10
                and (_structural_rows(f) or f.get("rt_anchor_feature_id")==anchor["id"])}
    missing = sorted(requested-observed)
    if missing:
        anchor["undetected_sibling_adducts"] = missing
        for row in _structural_rows(anchor):
            row["undetected_sibling_adducts"] = missing


def _ecn_rescue(feature, target):
    if feature["has_ms2"] or feature["extraction_source"] != "ms2_triggered" or not target["parsed"]:
        return
    eligible, cosine = _eligible_isotope(feature)
    close = feature["rt_filter_status"] == "pass" and feature["rt_residual_min"] <= 2*feature["rt_sigma_min"]
    if eligible and feature["trace_has_ms2"] and close and cosine is not None and cosine >= .97:
        _recovered_assignment(feature,target,"MS1_ECN_Rescued",cosine)


def _state(primary=False, rank=None, status="excluded", score=None, feature_id=None, tier=None, rt_status=None):
    return dict(zip(PRIMARY_FIELDS, (primary, rank, status, score, feature_id, tier, rt_status)))


def _score(row, feature, max_height):
    relative = math.log1p(feature["height"]) / math.log1p(max_height) if max_height > 0 else 0.
    sigma = row["rt_sigma_min"]
    rt_fit = math.exp(-.5 * (row["rt_residual_min"] / sigma)**2) if sigma else 0.
    faith = [hit["mass_fidelity"] for hits in row.get("evidence",{}).values() for hit in hits
             if "mass_fidelity" in hit]
    return (.40*(row["FCG_Causal_Score"] or 0.) + .20*(sum(faith)/len(faith) if faith else 0.)
            + .17*rt_fit + .15*(row["isotope_cosine"] or 0.) + .05*(feature.get("adduct_coelution_score") or 0.)
            + .03*relative)


def _tier(feature, row):
    method = feature.get("peak_rescue_method")
    if method:
        return 3 if method == "MS1_Coeluting_Adduct" else 4
    return 1 if row["LSI_Confidence_Level"] <= 3 else 2


def _rank_group(group):
    highest = max(feature["height"] for feature,_ in group)
    ordered = sorted(((_tier(f,row),-_score(row,f,highest),f,row) for f,row in group),
                     key=lambda item:(item[0],item[1],-item[2]["height"],item[2]["rt_apex"],item[2]["id"]))
    tier, score, winner, _ = ordered[0]
    competing = next((other for other in ordered[1:] if other[2]["id"] != winner["id"]),None)
    ambiguous = competing is not None and tier == competing[0] and competing[1]-score < .08
    for rank,(candidate_tier,neg_score,_,row) in enumerate(ordered,1):
        row.update(_state(rank==1,rank,"primary" if rank==1 else SECONDARY,
                          -neg_score,winner["id"],candidate_tier,"RT_Ambiguity" if ambiguous else "selected"))


def rank_primary_peaks(features):
    groups = defaultdict(list)
    for feature in features:
        rows = (feature.get("_fcg") or {}).get("assignments", ())
        distant = feature.get("adduct_group_status") == DISTANT
        feature.update(_state(status=DISTANT if distant else "excluded" if rows else "not_ranked"))
        for row in rows:
            row.update(_state())
            if distant:
                row.update(_state(status=DISTANT,feature_id=feature["rt_anchor_feature_id"]))
                row.update({key:feature[key] for key in RT_LINK_FIELDS if key in feature})
                continue
            if row.get("isf_status") == "isf_confirmed":
                continue
            key = row["Identified_Lipid"], row["inferred_adduct"]
            groups[key].append((feature,row))
    for group in groups.values():
        _rank_group(group)
    for feature in features:
        rows = [r for r in (feature.get("_fcg") or {}).get("assignments", ()) if r["peak_rank"] is not None]
        if rows:
            row = min(rows,key=lambda r:(r["peak_rank"],r["primary_tier"],-r["Primary_Peak_Score"]))
            feature.update({field:row[field] for field in PRIMARY_FIELDS})
