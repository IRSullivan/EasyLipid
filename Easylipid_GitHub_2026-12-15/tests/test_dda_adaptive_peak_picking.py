
"""Backend-only DDA peak detection, exclusive spectrum ownership and IS calibration."""
import math

import numpy as np
import pytest

from mzml_analysis import DdaPeakPicking, _dda_peak_windows
from mzml_local import analyze_file
from mzml_signal import detect_features
from test_mzml import cv, precursor, spectrum
from test_rplc_quant import ADDUCT_MASS, _pc


TARGET = dict(head="PC", chains=["16:0", "18:2"], adducts=["H"])
MASS = 758.569432
FRAGMENTS = [(184.0733, 100_000), (224.1046, 8500), (226.0839, 9200),
             (489.3214, 800), (607.4208, 180), (621.4364, 360), (646.4442, 100),
             (647.4521, 350), (661.4677, 390), (686.4756, 120), (687.4834, 400),
             (688.4912, 210), (701.4990, 220), (715.5147, 200), (729.5303, 190)]


def _gaussian(rt, apex, fwhm, height=120_000):
    return height * np.exp(-4 * math.log(2) * ((rt - apex) / fwhm)**2)


def _write_dda(path, rt, signals, triggers, fragments=None):
    # A trigger tuple contains its RT, selected m/z and whether only isolation metadata is present.
    scan_times = np.asarray(rt)
    indices = scan_times.searchsorted([spec[0] for spec in triggers], side="right") - 1
    scans = [(t, spectrum(f"s{i}", i, t, [(m, y[i]) for m, y in signals], seconds=bool(i % 2)))
             for i, t in enumerate(rt)]
    for i, ((t, mz, window_only), j) in enumerate(zip(triggers, indices)):
        pre = precursor(f"s{j}", mz, "EAD", wide=window_only)
        scans.append((t, spectrum(f"dda{i}", len(rt) + i, t, fragments[mz] if fragments else FRAGMENTS, pre=pre)))
    header = ('<mzML><referenceableParamGroupList count="1"><referenceableParamGroup id="mz">'
              + cv(1000514, "m/z array") + '</referenceableParamGroup></referenceableParamGroupList>'
              '<run><spectrumList>')
    path.write_text(header + "".join(xml for _, xml in sorted(scans, key=lambda row: row[0]))
                    + "</spectrumList></run></mzML>", encoding="utf-8")
    return path


def test_heterogeneous_peak_widths_control_scan_eligibility(tmp_path):
    rt = np.arange(1, 5.001, .005)
    y = _gaussian(rt, 2, .10) + _gaussian(rt, 4, .42)
    sharp, broad = detect_features(rt, y)
    assert [p["fwhm_min"] for p in (sharp, broad)] == pytest.approx([.10, .42], abs=.0003)
    path = _write_dda(tmp_path / "widths.mzML", rt, [(MASS, y)],
                      [(sharp["rt_end"] + .07, MASS, False), (broad["rt_end"] + .06, MASS, False)])
    result = analyze_file(path, [TARGET], peak_picking_mode="ms1_all")
    sharp, broad = result["features"]
    assert [sharp["ms2_rt_buffer_min"], broad["ms2_rt_buffer_min"]] == pytest.approx([.03, .084], abs=.0001)
    assert not sharp["has_ms2"] and broad["has_ms2"]
    assert [scan["id"] for scan in broad["ms2_scans"]] == ["dda1"]
    narrower = analyze_file(path, [TARGET], ms2_rt_tol_max=.05)
    assert len(narrower["features"]) == 2
    assert all(not f["has_ms2"] and not f["is_primary_peak"] for f in narrower["features"])


def test_three_close_peaks_are_clamped_and_one_owns_shared_boundary(tmp_path):
    rt = np.arange(7.6, 8.45, .002)
    y = sum(_gaussian(rt, t, .093, h) for t, h in [(7.92, 120_000), (8.06, 73_000), (8.22, 90_000)])
    peaks = detect_features(rt, y)
    assert len(peaks) == 3
    valley = peaks[0]["rt_right_valley"]
    assert valley == peaks[1]["rt_left_valley"]
    assert peaks[1]["rt_right_valley"] == peaks[2]["rt_left_valley"]
    path = _write_dda(tmp_path / "adjacent.mzML", rt, [(MASS, y)], [(valley, MASS, False)])
    result = analyze_file(path, [TARGET], peak_picking_mode="ms1_all")
    left, middle, right = result["features"]
    assert left["ms2_rt_end"] == middle["ms2_rt_start"]
    assert left["ms2_rt_end"] == pytest.approx(valley, abs=1e-12)
    assert middle["ms2_rt_end"] <= right["ms2_rt_start"]
    assert [peak["has_ms2"] for peak in (left, middle, right)] == [False, True, False]


@pytest.fixture
def isolated_peaks(tmp_path):
    rt = np.linspace(8.8, 14.2, 1081)
    y = sum(_gaussian(rt, t, .14) for t in (9.2, 11.45, 13.8))
    events = [(9.2, MASS, True), (11.45, MASS, False), (13.8, MASS + .05, False)]
    return _write_dda(tmp_path / "isobars.mzML", rt, [(MASS, y)], events)


def test_no_trigger_internal_standard_is_in_rt_whitelist_and_calibrates(tmp_path):
    rt = np.linspace(3, 7, 801)
    neutral, _, _ = _pc(33, 1, 7)
    standard_mz = neutral + ADDUCT_MASS["H"]
    standard_trace = _gaussian(rt, 4., .16) + _gaussian(rt, 5., .16, 400_000)
    signals = [(MASS, _gaussian(rt, 6., .16, 240_000)), (standard_mz, standard_trace)]
    path = _write_dda(tmp_path / "standards.mzML", rt, signals, [(6., MASS, False)])
    standard = dict(is_name="PC 15:0-18:1-d7", lipid_class="PC", concentration=2, unit="uM",
                    rt_min=3.9, rt_max=4.1, adducts=["H"])
    result = analyze_file(path, [TARGET], quantification=dict(standards=[standard], type_i=False, type_ii=False))
    feature, = result["features"]
    report, = result["quantification"]["standards"]
    anchor, = report["features"]
    assert report["status"] == "Detected"
    assert anchor["rt_apex"] == pytest.approx(4.)
    assert not anchor["has_ms2"] and anchor["extraction_source"] == "is_whitelist"
    assert feature["Quant_Model_Used"] == "Single-IS Fallback"
    assert feature["Calculated_Concentration"] == pytest.approx(4., rel=.01)


def test_ms1_all_retains_areas_without_assigning_names_to_unfragmented_peaks(isolated_peaks):
    result = analyze_file(isolated_peaks, [TARGET], peak_picking_mode="ms1_all")
    assert [f["rt_apex"] for f in result["features"]] == pytest.approx([9.2, 11.45, 13.8])
    early, identified, late = result["features"]
    assert early["has_ms2"]  # Unambiguous isolation-only metadata is now eligible.
    assert identified["has_ms2"] and identified["fcg_assignments"]
    assert identified["Identified_Lipid"].startswith("PC ")
    assert {row["feature_id"] for row in result["identified_lipids"]} <= {early["id"],identified["id"]}
    for feature in (late,):
        assert feature["area"] > 0 and not feature["has_ms2"]
        assert feature["extraction_source"] == "ms1_all"
        assert feature["Deconvolution_Status"] == "MS1_Only_Unidentified"
        assert feature["fcg_assignments"] == []
        assert "Identified_Lipid" not in feature and not feature["tracks"]


def test_cadence_buffer_minimum_maximum_and_config_validation():
    rt = np.arange(101) * .05
    peaks = detect_features(rt, _gaussian(rt, 2., .5))
    _dda_peak_windows(peaks, rt, [], DdaPeakPicking(ms2_rt_tol_max=.07))
    assert peaks[0]["ms2_rt_buffer_min"] == pytest.approx(.07)
    _dda_peak_windows(peaks, rt, [], DdaPeakPicking(ms2_rt_tol_min=.12, ms2_rt_tol_max=.2))
    assert peaks[0]["ms2_rt_buffer_min"] == pytest.approx(.12)
    with pytest.raises(ValueError, match="peak_picking_mode"):
        DdaPeakPicking("dia")
    with pytest.raises(ValueError, match="MS2 RT"):
        DdaPeakPicking(ms2_rt_tol_min=.2)


def test_overlapping_ppm_targets_compete_for_one_physical_scan(tmp_path):
    rt = np.linspace(10.9, 12.0, 221)
    early, late = MASS - .0055, MASS + .0055
    signals = [(early, _gaussian(rt, 11.43, .14)), (late, _gaussian(rt, 11.46, .14))]
    path = _write_dda(tmp_path / "overlapping-ppm.mzML", rt, signals, [(11.455, MASS, False)])
    targets = [{"mz": early}, {"mz": late}]
    result = analyze_file(path, targets, ms1_ppm=10, identification=False, peak_picking_mode="ms1_all")
    first, second = result["features"]
    assert not first["has_ms2"]
    assert [scan["id"] for scan in second["ms2_scans"]] == ["dda0"]
    only, = (f for f in analyze_file(path, targets, ms1_ppm=10, identification=False)["features"]
             if f["has_ms2"])
    assert only["mz"] == late
