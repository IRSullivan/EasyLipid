"""Tests for absolute intake, time-domain fragment tracking and final mode filters."""
import pytest

from mzml_signal import (apply_mode_threshold_filter, build_consensus_and_deconvolve,
                         ingest_raw_ms2_scan)


@pytest.mark.parametrize("instrument, floor", [("QTOF", 5), ("ZenoTOF", 5), ("unknown", 5), ("Orbitrap", 100)])
def test_intake_absolute_only_and_sorted(instrument, floor):
    mz, intensity, effective_floor = ingest_raw_ms2_scan(
        [704, 184, 222, 710, 801, 104, 99], [floor, 1e7, 0, floor - 1, floor + 1, -1, float("nan")],
        instrument, with_floor=True,
    )
    assert (mz, intensity) == ((184, 704, 801), (1e7, floor, floor + 1))
    assert effective_floor == floor


def test_intake_low_signal_and_explicit_relative_units():
    assert ingest_raw_ms2_scan([100], [2], "Orbitrap", with_floor=True) == ((100,), (2,), 2)
    assert ingest_raw_ms2_scan([], [], with_floor=True) == ((), (), 5)
    assert ingest_raw_ms2_scan([100, 200, 300], [1, 2, 3], with_floor=True) == ((200, 300), (2, 3), 1.1)
    mz, intensity, floor = ingest_raw_ms2_scan(
        [100, 200, 300, 400], [100, .01, .20, .40], intensity_unit="MS:1000132", with_floor=True
    )
    assert (mz, intensity) == ((100, 300, 400), (100, .20, .40))
    assert floor == pytest.approx(.0385)


def test_consensus_weighted_mass_time_correlation_and_single_scans():
    times = [1, 1.05, 1.10, 1.15, 1.20]
    reference = [1, 4, 10, 4, 1]
    interference = [10, 4, 1, 0, 0]
    scans = []
    for index, (rt, intensity, shifted) in enumerate(zip(times, reference, interference)):
        peaks = [(600 + .0002 * index, intensity * 6), (500, shifted), (650, 12)]
        if index == 2:
            # Two centroids in one scan still count as one acquisition.
            peaks.extend([(700, 9), (700.001, 3)])
        scans.append(dict(rt=rt, peaks=peaks))
    ref_times = [1, 1.025, 1.05, 1.075, 1.10, 1.125, 1.15, 1.175, 1.20]
    ref_values = [1, 2.5, 4, 7, 10, 7, 4, 2.5, 1]
    result = build_consensus_and_deconvolve(scans[::-1], (ref_times, ref_values))
    raw = {p["min_mz"]: p for p in result["raw_consensus"]}
    clean = {p["min_mz"]: p for p in result["deconvoluted_consensus"]}
    assert set(raw) == {500, 600, 650, 700}
    assert set(clean) == {600, 650, 700}
    assert clean[600]["mz"] == pytest.approx(600.0004, abs=1e-9)
    assert clean[600]["intensity"] == 120
    assert clean[600]["scan_count"] == 5
    assert clean[600]["coelution_r"] == pytest.approx(1)
    assert clean[650]["coelution_r"] is None
    assert clean[700]["scan_count"] == 1
    assert clean[700]["source_scan_ids"] == ["2"]
    exclusions = {p["min_mz"]: p for p in result["filtered_out_peaks"]}
    assert exclusions[500]["reason"] == "low_coelution_corr"
    assert exclusions[500]["tracks"] == ["deconvoluted_consensus"]
    assert exclusions[500]["apex_shift_min"] == pytest.approx(.10)
    assert exclusions[500]["coelution_r"] < .70


def test_low_correlation_alone_keeps_synchronous_fragment():
    rt = [1, 1.05, 1.10, 1.15, 1.20]
    ref = [1, 4, 10, 4, 1]
    fragment = [9, 0, 10, 0, 9]
    scans = [dict(rt=t, peaks=[(650, i), (190,100)]) for t, i in zip(rt, fragment)]
    result = build_consensus_and_deconvolve(scans, (rt, ref))
    p = next(p for p in result["deconvoluted_consensus"] if p["mz"] == 650)
    assert p["coelution_r"] < .70
    assert p["apex_shift_min"] == 0


def test_single_scan_and_mass_tolerance():
    one = [dict(rt=8.5, peaks=[(700, 5), (701, 100)])]
    result = build_consensus_and_deconvolve(one, ([8.4, 8.5, 8.6], [0, 100, 0]))
    assert len(result["raw_consensus"]) == len(result["deconvoluted_consensus"])
    assert len(result["raw_consensus"]) == 2
    assert all(p["coelution_r"] is None for p in result["deconvoluted_consensus"])
    assert result["filtered_out_peaks"] == []
    scans = [dict(rt=1, peaks=[(700, 10)]), dict(rt=1.01, peaks=[(700.010, 20)])]
    assert len(build_consensus_and_deconvolve(scans, ([], []), ppm_tol=10)["raw_consensus"]) == 2
    merged = build_consensus_and_deconvolve(scans, ([], []), ppm_tol=20)["raw_consensus"]
    assert len(merged) == 1
    assert merged[0]["intensity"] == 30
    assert merged[0]["scan_count"] == 2


def test_ead_window_retains_high_mass_peaks_below_global_threshold():
    peaks = [dict(mz=184, intensity=100000), dict(mz=500, intensity=20)]
    peaks += [dict(mz=675 + j, intensity=30 - j) for j in range(7)]
    peaks += [dict(mz=700, intensity=15), dict(mz=699.9, intensity=14),
              dict(mz=698, intensity=5, coelution_r=.75, coelution_rt_points=4), dict(mz=697, intensity=4.99, coelution_r=1),
              dict(mz=1000, intensity=7.49), dict(mz=1100, intensity=7.50)]
    kept, rejected = apply_mode_threshold_filter(peaks)
    assert {p["mz"] for p in rejected} == {699.9, 697, 1000}
    assert {500, 698, 700, 1100} <= {p["mz"] for p in kept}
    assert all(p["reason"] == "below_mode_and_window_topk" for p in rejected)


@pytest.mark.parametrize("mode", ["CID", "HCD"])
def test_collision_mode_top_six_and_absolute_threshold(mode):
    peaks = [dict(mz=184, intensity=100000)]
    peaks += [dict(mz=675 + j, intensity=160 - j) for j in range(5)]
    peaks += [dict(mz=700, intensity=149), dict(mz=699, intensity=148, coelution_r=1),
              dict(mz=900, intensity=9.99), dict(mz=1000, intensity=10)]
    kept, rejected = apply_mode_threshold_filter(peaks, mode)
    assert {p["mz"] for p in rejected} == {699, 900}
    assert {700, 1000} <= {p["mz"] for p in kept}


def test_flat_trace_has_no_feature():
    from mzml_signal import detect_features
    assert detect_features([i / 100 for i in range(501)], [100] * 501) == []


def test_empty_ms2_cannot_disqualify_one_informative_scan():
    one = dict(rt=1, peaks=[(500, 6), (600, 20)])
    empty = dict(rt=1.05, peaks=[])
    two = dict(rt=1.1, peaks=[(500, 7)])
    reference = ([1, 1.05, 1.1], [1, 2, 3])
    result = build_consensus_and_deconvolve([one, empty], reference)
    assert len(result["raw_consensus"]) == len(result["deconvoluted_consensus"]) == 2
    assert result["detail"]["empty_scan_count"] == 1
    assert result["detail"]["informative_scan_count"] == 1
    pair = build_consensus_and_deconvolve([one, two], reference)
    assert pair["deconvoluted_consensus"][0]["coelution_r"] is None
