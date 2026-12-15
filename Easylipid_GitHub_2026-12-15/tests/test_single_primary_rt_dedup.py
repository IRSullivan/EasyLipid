
"""Primary RT grouping, headgroup-only identification and XIC split suppression."""
import csv

import numpy as np
import pytest
from scipy.signal import find_peaks

from ead import generate_ead
from lipid_ms import _assemble
from mzml_local import analyze_file, write_features
from rplc_quant import prepare_quantification
from test_dda_adaptive_peak_picking import _gaussian, _write_dda
from mzml_signal import detect_features
from primary_peaks import SECONDARY, rank_primary_peaks
from test_mzml import cv, precursor, spectrum


def _candidate(ident, rt, *, identity="PC 34:1", level=4, score=.30, isotope=.75, residual=.20, height=1000.):
    row = dict(Identified_Lipid=identity, LSI_Confidence_Level=level, FCG_Causal_Score=score,
               lipid_class="PC", ion_formula="C42H83NO8P", inferred_adduct="H", total_carbons=34, double_bonds=1,
               isotope_cosine=isotope, rt_residual_min=residual, rt_sigma_min=.10, rt_filter_status="pass")
    return dict(id=ident, height=height, rt_apex=rt, flags=[], rt_filter_status="pass",
                _fcg=dict(assignments=[row]))


def test_same_identity_retains_one_primary_rt_and_records_candidate_rank():
    peaks = [_candidate(str(i), rt, height=5000.) for i, rt in enumerate((9.2, 11.1, 11.8, 13.8))]
    main = _candidate("main", 11.45, score=.85, isotope=.99, residual=.012)
    rank_primary_peaks([*peaks, main])
    assert main["is_primary_peak"] and main["peak_rank"] == 1
    expected = (.40*.85 + .15*.99 + .17*np.exp(-.012**2 / (2*.10**2))
                + .03*np.log1p(1000.) / np.log1p(5000.))
    assert main["Primary_Peak_Score"] == pytest.approx(expected)
    assert sorted(peak["peak_rank"] for peak in peaks) == [2, 3, 4, 5]
    assert all(not peak["is_primary_peak"] and peak["duplicate_status"] == SECONDARY
               and peak["primary_feature_id"] == "main" for peak in peaks)


def test_resolved_isomers_and_adducts_keep_independent_primary_rts():
    a = _candidate("a", 9., identity="PC 16:0_18:1", level=3)
    b = _candidate("b", 10., identity="PC 16:1_18:0", level=3)
    coarse = _candidate("coarse", 11., score=.99, isotope=.99, residual=.001)
    sodium = _candidate("na", 9.01, identity="PC 16:0_18:1", level=3)
    sodium["_fcg"]["assignments"][0]["inferred_adduct"] = "Na"
    rank_primary_peaks([coarse, a, b, sodium])
    assert all(peak["is_primary_peak"] and peak["peak_rank"] == 1 for peak in (a, b, sodium))
    assert coarse["is_primary_peak"] and coarse["primary_feature_id"] == "coarse"


def test_top_notch_is_removed_by_smoothing_without_altering_the_raw_trace():
    steps = np.arange(101)
    rt = steps * .005
    y = 1000 * np.exp(-.5*((rt-.25)/.055)**2) - 250 * np.exp(-.5*(steps-46)**2)
    original = y.copy()
    assert len(find_peaks(y, prominence=5, width=5, rel_height=.92)[0]) == 2
    peak, = detect_features(rt, y)
    assert peak["rt_apex"] == pytest.approx(.25, abs=.005)
    np.testing.assert_array_equal(y, original)


def _write_headgroup_run(path, peak_times, heights, mass):
    times = np.linspace(8.8, 14.2, 541)
    profile = sum(height * np.exp(-.5*((times-center)/.06)**2) for center, height in zip(peak_times, heights))
    events = dict(zip(times.searchsorted(np.array(peak_times) - .0001), heights))
    header = ('<mzML><referenceableParamGroupList count="1"><referenceableParamGroup id="mz">'
              + cv(1000514, "m/z array") + '</referenceableParamGroup></referenceableParamGroupList>'
              '<run><spectrumList>')
    with path.open("w", encoding="utf-8") as output:
        output.write(header)
        for i, (time, intensity) in enumerate(zip(times, profile)):
            parent = f"s{i}"
            output.write(spectrum(parent, 2*i, time, [(mass, intensity)]))
            if i in events:
                output.write(spectrum(f"scan{i}", 2*i+1, time+.002, [(184.07332135, 1500.)],
                                      precursor(parent, mass, "HCD")))
        output.write("</spectrumList></run></mzML>")


def test_headgroup_only_mzml_has_one_species_primary_and_one_csv_row(tmp_path):
    peak_times = (9.2, 10.25, 11.45, 12.6, 13.8)
    path = tmp_path / "same-composition.mzML"
    _write_headgroup_run(path, peak_times, (1200., 5200., 20000., 8200., 3000.), 760.58508187)
    target = dict(head="PC", chains=["16:0", "18:1"], adducts=["H"])
    result = analyze_file(path, [target])
    assert [feature["rt_apex"] for feature in result["features"]] == pytest.approx(peak_times)
    main, = (feature for feature in result["features"] if feature["is_primary_peak"])
    assert main["rt_apex"] == pytest.approx(11.45)
    assert sum(feature["quantifier"] for feature in result["features"]) == 1
    assert sum(cluster["area"] is not None for cluster in result["clusters"]) == 1
    hit, = result["identified_lipids"]
    assert (hit["lipid_name"], hit["LSI_Confidence_Level"], hit["adduct"]) == ("PC 34:1", 4, "H")
    table = tmp_path / "primary.csv"
    write_features(result, table)
    with table.open(encoding="utf-8-sig") as stream:
        row, = csv.DictReader(stream)
    assert row["lipid_name"] == "PC 34:1" and float(row["rt_apex"]) == pytest.approx(11.45)


@pytest.mark.parametrize("with_sibling", [True, False])
def test_dda_track_rescues_true_h_peak_and_excludes_remote_headgroup(tmp_path, with_sibling):
    rt = np.arange(5.1, 10.3, .01)
    labels = ["16:0", "18:2"]
    ions = _assemble("PC", labels)["precursors"]
    h, na = (float(ions[key]["exact_mz"]) for key in ("H", "Na"))
    actual = _gaussian(rt, 8.4, .13)
    signals = [(h, actual + _gaussian(rt, 5.8, .14, 200_000)), (h+1.003355, .47*actual),
               (h+2.006710, .12*actual), (na, _gaussian(rt, 8.41, .13, 85_000))]
    standards = [dict(is_name=f"PC {chains}-d7", lipid_class="PC", concentration=1, unit="uM", adducts=["H"])
                 for chains in ("14:0/16:0", "14:0/18:1", "15:0/19:1", "18:1/18:2")]
    anchors, _ = prepare_quantification({"standards": standards})
    signals.extend((float(row["ions"]["H"]["exact_mz"]), _gaussian(rt, center, .14))
                   for row, center in zip(anchors, (7.2, 7.8, 8.6, 9.0)))
    fragments = {h: [(184.0733, 3000.)], na: [
        (float(f["exact_mz"]), 2800.) for f in generate_ead("PC", labels, adduct="Na", ordered=True)["fragments"]
        if f["layer"] in ("headgroup", "regio")]}
    triggers = [(5.8, h, False)] + ([(8.41, na, False)] if with_sibling else [])
    path = _write_dda(tmp_path / "rescue.mzML", rt, signals, triggers, fragments)
    result = analyze_file(path, [dict(head="PC", chains=labels, adducts=["H", "Na"])], min_height=500,
                          quantification={"standards": standards, "type_ii": False})
    fake, true = [f for f in result["features"] if f["adduct"] == "H"]
    assert fake["has_ms2"] and fake["rt_filter_status"] == "ecn_manifold_outlier"
    assert fake["is_primary_peak"] is (not with_sibling)
    if not with_sibling:
        assert not true["is_primary_peak"] and true["peak_rescue_method"] == "MS1_ECN_Rescued"
        return
    assert not true["has_ms2"] and true["is_primary_peak"] and true["rt_apex"] == pytest.approx(8.4)
    assert true["peak_rescue_method"] == ("MS1_Coeluting_Adduct" if with_sibling else "MS1_ECN_Rescued")
    assert true["rt_residual_min"] <= 2 * true["rt_sigma_min"]
    hit, = [row for row in result["identified_lipids"] if row["adduct"] == "H"]
    assert hit["lipid_name"] == "PC 34:2" and hit["LSI_Confidence_Level"] == 4
    assert true["FCG_Causal_Score"] is None
