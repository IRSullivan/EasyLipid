
"""Bounded FCG matching, ambiguity and mass-shift controls."""
import math

import numpy as np
import pytest

from identification_fcg import Spectrum, build_graph, identify, score_graph, settings
from lipid_ms import _assemble
from test_fcg_isomer_deconv import HEAD, PC34_1, ABSENT_ISOTOPE


CHAINS = ("16:0", "18:1(9Z)")
FORWARD = 491.33702664
COMPETITOR = 493.35267670
EAD = [(HEAD, 100_000), (FORWARD, 2000), (647.45205636, 400), (621.43640630, 400),
       (646.44423133, 400), (648.45988139, 400), (620.42858127, 400), (622.44423133, 400)]


def _identify(tracks, *, mz=PC34_1, adduct="H", ppm=40.):
    feature = dict(tracks={mode: {"deconvoluted_consensus": peaks} for mode, peaks in tracks.items()},
                   adduct=adduct, polarity=1 if adduct == "H" else -1, ms2_scans=[])
    return identify(feature, mz, lambda *_: ABSENT_ISOTOPE, settings(True, 10.), ppm, "PC")


def test_bounded_mode_fusion_replaces_ead_score_after_position_resolution():
    ead_graph = build_graph("PC", CHAINS, "H", "EAD")
    hcd_graph = build_graph("PC", ("16:0", "18:1"), "H", "HCD")
    hcd = [(HEAD, 1000), (239.23694197, 400), (265.25259203, 200)]

    ead_only = _identify({"EAD": EAD})["assignments"][0]
    both = _identify({"EAD": EAD, "HCD": hcd})["assignments"][0]
    assert ead_only["position_label"] == "PC 16:0/18:1(9)"
    ead_score = score_graph(ead_graph, Spectrum(EAD, 40.))[0]
    hcd_score = score_graph(hcd_graph, Spectrum(hcd, 40.))[0]
    assert 0 <= ead_only["FCG_Causal_Score"] <= 1
    assert 0 <= both["FCG_Causal_Score"] <= 1
    assert ead_only["FCG_Causal_Score"] == pytest.approx(ead_score)
    assert both["FCG_Causal_Score"] == pytest.approx(.7 * ead_score + .3 * hcd_score)


def test_headgroup_does_not_swamp_weak_diagnostics_and_same_level_margin():
    right = build_graph("PC", CHAINS, "H", "EAD")
    wrong = build_graph("PC", ("16:1(9Z)", "18:0"), "H", "EAD")
    evidence = Spectrum(EAD, 40.)
    assert score_graph(right, evidence)[0] - score_graph(wrong, evidence)[0] > .15
    # Give the alternative a sub-3% sn-2 peak so both enter the same LSI level.
    result = _identify({"EAD": [*EAD, (COMPETITOR, 5)]})
    row, = result["assignments"]
    assert row["Identified_Lipid"] == "PC 16:0/18:1"
    assert row["FCG_Margin"] == result["FCG_Margin"] > .15


def test_mass_fidelity_and_unexplained_strong_peaks():
    graph = build_graph("PC", CHAINS, "H", "EAD")
    def shifted(error):
        return Spectrum([(mass * (1 + error * 1e-6), signal) for mass, signal in EAD], 40.)
    near, evidence = score_graph(graph, shifted(1.5))
    edge, edge_evidence = score_graph(graph, shifted(38.))
    assert len(evidence) == len(edge_evidence)
    assert all(row["mass_error_ppm"] == pytest.approx(1.5, abs=.0003) for row in evidence)
    assert all(row["mass_fidelity"] == pytest.approx(math.exp(-.5 * (38 / 16)**2), abs=.0001)
               for row in edge_evidence)
    assert near > 8 * edge
    baseline, matched = score_graph(graph, Spectrum(EAD, 40.))
    spiked, spiked_matches = score_graph(graph, Spectrum([*EAD, (201.5, 90_000),
                                                         (303.2, 90_000), (444.3, 90_000)], 40.))
    assert spiked_matches == matched
    # The extra peaks do not change the matched intensities or coverage.
    explained_intensity = 1 + math.sqrt(.4) + 6 * math.sqrt(.08)
    assert spiked / baseline == pytest.approx(math.sqrt(explained_intensity / (explained_intensity + 3.)))
    assert spiked < .75 * baseline


def test_observability_and_duplicate_theoretical_ions_stay_bounded():
    graph = build_graph("PC", CHAINS, "H", "EAD")
    theory = [(node, ion) for node, ion in graph.nodes(data=True) if node != "root"]
    observed = sorted({(ion["mz"], 1000.) for _, ion in theory})
    score, _ = score_graph(graph, Spectrum(observed, 40.))
    duplicate = graph.copy()
    node, ion = theory[0]
    duplicate.add_node("same_mass", **ion)
    duplicate.add_edges_from((parent, "same_mass", graph[parent][node]) for parent in graph.predecessors(node))
    assert 0 < score <= 1
    assert score_graph(duplicate, Spectrum(observed, 40.))[0] == pytest.approx(score)


def test_low_margin_downgrades_nonmixtures_but_keeps_resolved_coelution():
    mz = float(_assemble("PC", ("16:0", "18:1"))["precursors"]["HCOO"]["exact_mz"])
    hcd = [(168.0431, 1000), (255.2330, 600), (281.2486, 600), (253.2173, 600), (283.2643, 600)]
    result = _identify({"HCD": hcd}, mz=mz, adduct="HCOO")
    row, = result["assignments"]
    assert result["status"] == "Ambiguous_FCG_Margin"
    assert 0 <= row["FCG_Margin"] < .05
    assert (row["Identified_Lipid"], row["LSI_Confidence_Level"], row["Isomer_Fraction"]) == ("PC 34:1", 4, None)
    assert len(result["alternatives"]) == 2
    mixture = _identify({"EAD": [*EAD, (COMPETITOR, 2000)]})
    assert mixture["FCG_Margin"] < .05
    assert len(mixture["assignments"]) == 2
    assert sum(row["Isomer_Fraction"] for row in mixture["assignments"]) == pytest.approx(1.)


def test_mass_offset_null_zscore_and_zero_variance():
    only_head = _identify({"HCD": [(HEAD, 1000)]})["assignments"][0]
    assert only_head["FCG_Null_ZScore"] is None
    assert only_head["FCG_Margin"] is None
    peaks = [(HEAD, 1000), (HEAD + 7.0513, 250)]
    row, = _identify({"HCD": peaks})["assignments"]
    control_graph = build_graph("PC", ("16:0", "18:1"), "H", "HCD")
    spectrum = Spectrum(peaks, 40.)
    displaced, _ = score_graph(control_graph, spectrum, mass_offset=7.0513)
    controls = [displaced, *([0.] * 15)]
    expected = (row["FCG_Causal_Score"] - np.mean(controls)) / np.std(controls, ddof=1)
    assert row["FCG_Null_ZScore"] == pytest.approx(expected)
