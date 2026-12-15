
"""Sample-local ECN filtering and exclusion of rejected lipid bindings."""
import numpy as np
import pytest

from ecn_rt import OUTLIER, apply_retention_filter
from lipid_ms import _assemble
from mzml_local import analyze_file
from rplc_quant import prepare_quantification
from test_dda_adaptive_peak_picking import _write_dda


def _feature(ident, rt, assignment=None, flags=()):
    feature = dict(target_id=ident, rt_apex=rt, height=1000., flags=list(flags), ms2_purity=.9)
    if assignment is not None:
        head, carbons, db, level, score = assignment
        feature["_fcg"] = dict(assignments=[dict(lipid_class=head, total_carbons=carbons, double_bonds=db,
                                                 LSI_Confidence_Level=level, FCG_Causal_Score=score,
                                                 evidence={"HCD": [{"ion_role": "acyl"}]})])
    return feature


def _pe_features():
    coordinates = [(32, 0), (34, 2), (36, 1), (36, 3)]
    anchors = [_feature(str(i), -2 + .30*c - .22*db, ("PE", c, db, 3, .85))
               for i, (c, db) in enumerate(coordinates)]
    return anchors, {str(i): {"parsed": []} for i in range(len(anchors))}


def test_pe_wrong_class_rt_is_blocked_and_evidence_remains_available():
    features, targets = _pe_features()
    mismatch = _feature("wrong", 10.5, ("PE", 34, 1, 4, .9))
    valid = _feature("valid", 7.99, ("PE", 34, 1, 3, .64))
    targets.update(wrong={"parsed": []}, valid={"parsed": []})
    apply_retention_filter([*features, mismatch, valid], [], targets)
    assert mismatch["predicted_rt_min"] == pytest.approx(7.98, abs=.02)
    assert mismatch["rt_residual_min"] > .8
    assert mismatch["rt_filter_status"] == OUTLIER
    assert not mismatch["flags"]
    assert mismatch["_fcg"]["assignments"][0]["rt_filter_status"] == OUTLIER
    assert valid["rt_filter_status"] == "pass"


@pytest.mark.parametrize("scenario", ["three_anchors", "negative_slope", "duplicate_composition"])
def test_unsafe_calibration_keeps_candidates(scenario):
    anchors, targets = _pe_features()
    if scenario == "three_anchors":
        anchors = anchors[:3]
    elif scenario == "negative_slope":
        for anchor in anchors:
            anchor["rt_apex"] = 15 - anchor["rt_apex"]
    else:
        anchors[-1]["_fcg"] = anchors[0]["_fcg"]
    candidate = _feature("candidate", 11.5, ("PE", 34, 1, 4, .9))
    targets["candidate"] = {"parsed": []}
    apply_retention_filter([*anchors, candidate], [], targets)
    assert candidate["rt_filter_status"] == "insufficient_anchors"
    assert candidate["predicted_rt_min"] is None and candidate["rt_residual_min"] is None
    assert not candidate["flags"]


def test_borrowed_parent_class_slope_only_supplies_local_support():
    anchors, targets = _pe_features()
    local = [_feature(str(i), t, ("LPE", c, 0, 3, .80)) for i, (t, c) in enumerate(((3., 16), (3.6, 18)), 4)]
    near = _feature("near", 3.30, ("LPE", 17, 0, 4, .80))
    far = _feature("far", 11.5, ("LPE", 17, 0, 4, .80))
    targets.update({f["target_id"]: {"parsed": []} for f in [*local, near, far]})
    apply_retention_filter([*anchors, *local, near, far], [], targets)
    assert near["rt_filter_status"] == "borrowed_support"
    assert near["predicted_rt_min"] == pytest.approx(3.30, abs=.03)
    assert far["rt_filter_status"] == "insufficient_anchors" and not far["flags"]


def _mz(head, chains):
    return float(_assemble(head, chains)["precursors"]["H"]["exact_mz"])


def test_lpc_isf_is_screened_using_sample_internal_standards(tmp_path):
    rt = np.arange(2.5, 12.4, .015)
    rows = [dict(is_name=f"LPC {label}-d7", lipid_class="LPC", concentration=1, unit="uM", adducts=["H"],
                 rt_min=center-.12, rt_max=center+.12)
            for label, center in (("16:0", 3.), ("17:0", 3.4), ("18:1", 3.6), ("20:1", 4.4))]
    standards, _ = prepare_quantification({"standards": rows})
    def signal(center, height):
        return height*np.exp(-.5*((rt-center)/.06)**2)
    peaks = [(float(standard["ions"]["H"]["exact_mz"]), signal(row["rt_min"]+.12, 10_000))
             for standard, row in zip(standards, rows)]
    lpc, pc = _mz("LPC", ["18:1"]), _mz("PC", ["16:0", "18:1"])
    peaks.extend([(lpc, signal(3.6, 4000) + signal(11.5, 6000)), (pc, signal(11.5, 50_000))])
    path = tmp_path / "lpc-isf.mzML"
    _write_dda(path, rt, peaks, [(3.6, lpc, False), (11.5, pc, False)],
               {lpc: [(184.0733, 1000.)], pc: [(184.0733, 1000.),(lpc,5000.)]})
    targets = [dict(head="LPC", chains=["18:1"], adducts=["H"]),
               dict(head="PC", chains=["16:0", "18:1"], adducts=["H"])]
    result = analyze_file(path, targets, min_height=500.,
                          quantification={"standards": rows, "type_ii": False})
    real, fake = [f for f in result["features"] if f["target_name"].startswith("LPC")]
    assert real["is_primary_peak"] and real["rt_apex"] == pytest.approx(3.6, abs=.01)
    assert fake["isf_status"] == "isf_suspected" and not fake["is_primary_peak"]
    assert fake["predicted_rt_min"] == pytest.approx(3.6, abs=.05)
    assert fake["rt_residual_min"] > 7
    assert fake["rt_filter_status"] == OUTLIER and not fake["flags"]
    assert not fake["quantifier"] and fake["Calculated_Concentration"] is None
    cluster, = [g for g in result["clusters"] if fake["id"] in g["feature_ids"]]
    assert cluster["quantifier_id"] is None and cluster["area"] is None
    assert [row["feature_id"] for row in result["identified_lipids"] if row["lipid_class"] == "LPC"] == [real["id"]]
