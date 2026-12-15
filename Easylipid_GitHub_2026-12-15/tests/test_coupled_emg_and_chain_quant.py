
"""Synthetic RPLC validation for overlapping EMG profiles and chain-aware response."""
import math

import numpy as np
import pytest
from scipy.stats import exponnorm

from ead import parse_chain
from mzml_local import analyze_file
from mzml_signal import detect_features
from rplc_quant import (ResponseCurve, _bounded_peak_clusters, _correct_isotopes, chain_response_features,
                        inferred_chain_response, integrate_rplc_peaks)
from test_rplc_quant import ADDUCT_MASS, _pc, _write_run

TRUE_AREAS = np.array([100., 300., 150.])


def _triple_xic():
    rt = np.arange(3.2, 6.4, .004)
    signal = 12 + 1.7 * (rt - 3.2)
    for apex, sigma, tau, area in zip((4.4, 4.7, 5.0), (.065, .067, .073), (.035, .045, .045), TRUE_AREAS):
        signal += area * exponnorm.pdf(rt, tau / sigma, loc=apex, scale=sigma)
    return rt, signal, detect_features(rt, signal, min_height=30)


def test_coupled_emg_recovers_three_known_areas_through_mzml(tmp_path):
    rt, signal, peaks = _triple_xic()
    assert len(peaks) == 3
    assert all(signal[a["right_valley_index"]] > .20 * min(a["height"], b["height"])
               for a, b in zip(peaks, peaks[1:]))
    target = dict(head="PC", chains=["16:0", "18:1"], adducts=["H"])
    standard = dict(is_name="PC 15:0/18:1-d7", lipid_class="PC", concentration=1, unit="uM", adducts=["H"])
    path = tmp_path / "coupled.mzML"
    _write_run(path, rt, [(_pc(34, 1)[0] + ADDUCT_MASS["H"], signal)])
    result = analyze_file(path, [target], min_height=30., peak_picking_mode="ms1_all",
                          quantification=dict(standards=[standard], type_i=False, type_ii=False))
    q = [row["quant_integration"] for row in result["features"]]
    assert [row["integration_method"] for row in q] == ["coupled_multi_emg"] * 3
    assert all(row["emg_r_squared"] >= .90 and not row["qc_flags"] for row in q)
    assert [row["area_m0"] for row in q] == pytest.approx(TRUE_AREAS, rel=.05)
    assert [row["corrected_m0_area"] for row in q] == pytest.approx(TRUE_AREAS, rel=.05)


def test_single_peak_and_noisy_cluster_take_their_safe_paths():
    rt, signal, peaks = _triple_xic()
    separate = 10 + sum(100 * exponnorm.pdf(rt, .6, loc=center, scale=.065) for center in (4.1, 5.2))
    isolated = integrate_rplc_peaks(rt, separate, detect_features(rt, separate, min_height=30))
    assert [row["integration_method"] for row in isolated] == ["single_emg"] * 2
    noisy = signal.copy()
    noisy[np.searchsorted(rt, [4.50, 4.74, 4.89])] += 18_000
    rejected = integrate_rplc_peaks(rt, noisy, peaks)
    assert [row["integration_method"] for row in rejected] == ["valley_drop_fallback"] * 3
    assert all(row["emg_r_squared"] is None or row["emg_r_squared"] < .90 for row in rejected)
    assert rejected[0]["rt_end"] == rejected[1]["rt_start"]


def test_oversized_cluster_splits_at_deepest_valley():
    signal = np.array([10., 8., 10., 7., 10., 2., 10., 8., 10., 7., 10.])
    peaks = [dict(height=10., apex_index=i, left_valley_index=max(0, i - 1),
                  right_valley_index=min(10, i + 1)) for i in range(0, 11, 2)]
    clusters = list(_bounded_peak_clusters(signal, peaks))
    assert [[p["apex_index"] for p in cluster] for cluster in clusters] == [[0, 2, 4], [6, 8, 10]]


def test_type_ii_debit_across_coupled_receivers_is_counted_once():
    rt, signal, peaks = _triple_xic()
    fits = integrate_rplc_peaks(rt, signal, peaks)
    tx = fits[0]["trace"][0]
    donor_y = 10 * exponnorm.pdf(tx, .5, loc=4.7, scale=.065)
    base_mz = _pc(34, 1)[0] + ADDUCT_MASS["H"]
    donor = dict(id="donor", target_id="donor", formula="C42H81NO8P", mz=base_mz - 2.01565006,
                 adduct="H", polarity=1, flags=[], rt_apex=4.7,
                 _quant_signal=dict(trace=(tx, donor_y), area_m0=10.))
    receivers = [dict(id=f"receiver{i}", target_id="receiver", formula="C42H83NO8P", mz=base_mz,
                      adduct="H", polarity=1, flags=[], rt_apex=peak["rt_apex"], _quant_signal=fit)
                 for i, (peak, fit) in enumerate(zip(peaks, fits))]
    targets = {key: {"head": "PC", "double_bonds": db} for key, db in (("donor", 2), ("receiver", 1))}
    _correct_isotopes([donor, *receivers], targets, 20., dict(type_i=False, type_ii=True))
    q = [row["quant_integration"] for row in receivers]
    shifts = q[0]["type_ii_donors"][0]["shifts_da"]
    from lipid_isotopes import isotope_envelope
    ratio = sum(prob for shift, prob in isotope_envelope(donor["formula"])[1][1] if shift in shifts)
    assert sum(row["type_ii_removed"] for row in q) == pytest.approx(10 * ratio, rel=.01)


def _descriptors(chains):
    parsed = [parse_chain(label, "GP") for label in chains]
    db = sum(chain["D"] for chain in parsed)
    return db, chain_response_features(parsed, db)


def _response(rt, structure):
    phi_db, phi_asym = structure
    return math.exp(9 - .17 * rt - .012 * rt**2 + .08 * phi_db + .08 * phi_asym)


def _standards():
    chains = [("16:0", "20:4"), ("18:0", "18:1"), ("18:2", "18:2"), ("18:1", "18:2"),
              ("16:1", "20:1"), ("16:0", "20:4"), ("16:0", "18:0"), ("17:2", "19:2")]
    rows = []
    for rt, labels in enumerate(chains, 2):
        db, structure = _descriptors(labels)
        rows.append(dict(rt=float(rt), double_bonds=db, chain_features=structure,
                         response=_response(rt, structure)))
    return rows


def test_chain_aware_response_differentiates_isobars_and_clamps():
    curve = ResponseCurve(_standards())
    assert curve.diagnostics()["chain_response_enabled"]
    first, second = [row["chain_features"] for row in _standards()[0:3:2]]
    assert first == (8., 4.) and second == pytest.approx((2 * 2**1.5, 0.))
    for structure in (first, second):
        assert curve.predict(5., 4, structure)[0] == pytest.approx(_response(5., structure), rel=.025)
    assert curve.chain_factor(4, first) > curve.chain_factor(4, second)
    assert curve.chain_factor(50, (250., 50.)) == 2.
    assert curve.chain_factor(0, (-100., -100.)) == .5
    assert curve.predict(20., 4, first) == (curve.predict(9., 4, first)[0], True)


def test_sparse_and_species_level_use_compatible_fallbacks():
    rows = _standards()
    assert ResponseCurve(rows[:1]).predict(5., 2, (20., 8.)) == (rows[0]["response"], False)
    two = ResponseCurve(rows[:2])
    assert two.predict(2.5, 2, (20., 8.)) == two.predict(2.5, 2)
    assert ResponseCurve(rows[:3]).diagnostics()["chain_response_enabled"]
    flat = ResponseCurve([dict(row, chain_features=(1., 0.), double_bonds=1,
                               response=_response(row["rt"], (1., 0.))) for row in rows[:4]])
    assert flat.name == "Multi-IS Ridge Curve" and not flat.diagnostics()["chain_response_enabled"]
    species = dict(lipid_class="PC", chain_labels=(), double_bonds=2)
    structure = inferred_chain_response([species])
    assert structure is None and chain_response_features((), 2) == (2., 0.)
    curve = ResponseCurve(rows)
    assert curve.predict(5., 2, structure) == curve.predict(5., 2, (2., 0.))


def test_mzml_quantification_uses_parsed_standard_and_analyte_chains(tmp_path):
    varied = [("13:0", "16:4"), ("14:0", "16:1"), ("16:2", "16:2"), ("16:1", "17:2"),
              ("16:1", "18:1"), ("16:0", "19:4"), ("18:0", "18:0"), ("18:2", "19:2")]
    rt = np.linspace(0., 10., 1001)
    standards, signals = [], []
    for apex, chains in enumerate(varied, 2):
        standards.append(dict(is_name=f'PC {"/".join(chains)}-d7', lipid_class="PC", concentration=1.,
                              unit="uM", adducts=["H"]))
        carbon = sum(int(chain.split(":")[0]) for chain in chains)
        db, structure = _descriptors(chains)
        density = exponnorm.pdf(rt, .05, loc=apex, scale=.060)
        signals.append((_pc(carbon, db, 7)[0] + ADDUCT_MASS["H"], _response(apex, structure) * density))
    target = dict(head="PC", chains=["16:0", "20:4"], adducts=["H"])
    analyte = 8 * _response(5.5, (8., 4.)) * exponnorm.pdf(rt, .05, loc=5.5, scale=.060)
    signals.append((_pc(36, 4)[0] + ADDUCT_MASS["H"], analyte))
    path = tmp_path / "chain-response.mzML"
    _write_run(path, rt, signals)
    result = analyze_file(path, [target], peak_picking_mode="ms1_all",
                          quantification=dict(standards=standards, type_i=False, type_ii=False))
    feature, = result["features"]
    calibration, = result["quantification"]["calibrations"]
    assert calibration["chain_response_enabled"] and len(calibration["anchors"]) == len(varied)
    assert feature["quant_chain_features"] == (8., 4.)
    assert feature["quant_chain_response_factor"] > 1.
    assert feature["Calculated_Concentration"] == pytest.approx(8., rel=.05)
