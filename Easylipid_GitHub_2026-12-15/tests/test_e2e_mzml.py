"""End-to-end extraction checks against the supplied and extended synthetic spectra."""
import hashlib
import json
import math
from pathlib import Path
import re
import pytest

from generate_mock_mzml import build
from mzml_local import analyze_file
from mzml_reader import MzML

TARGETS=[
    {"head":"PC","chains":["16:0","18:2(9Z,12Z)"],"adducts":["H","HCOO"]},
    {"head":"LPC","chains":["16:0"],"adducts":["H"]},
    {"head":"SM","chains":["d18:1","16:0"],"adducts":["H"]},
    {"head":"PC","chains":["O-16:0","18:1(9Z)"],"adducts":["H"]},
]


@pytest.fixture(scope="module")
def files(tmp_path_factory):
    tmp=tmp_path_factory.mktemp("benchmark")
    original,extended=tmp/"benchmark_ead_hcd.mzML",tmp/"benchmark_audit_extended.mzML"
    build(original,extended)
    return original,extended


def _at(result,rt,target=None):
    matches=[f for f in result["features"] if abs(f["rt_apex"]-rt)<.005
             and (target is None or f["target_name"].startswith(target))]
    assert len(matches)==1,[(f["target_name"],f["rt_apex"]) for f in matches]
    return matches[0]


def _masses(feature,track):
    return {round(mz,4) for mz,_ in feature["tracks"][track]["deconvoluted_consensus"]}


def test_supplied_mzml_checksum_index_and_metadata(files):
    raw=files[0].read_bytes()
    marker=re.search(rb"<indexListOffset>(\d+)</indexListOffset>",raw)
    assert raw[int(marker[1]):].startswith(b"<indexList")
    for m in re.finditer(rb'<offset idRef="([^"]+)">(\d+)</offset>',raw):
        assert raw[int(m[2]):].startswith(b"<spectrum")
        assert b'id="'+m[1]+b'"' in raw[int(m[2]):int(m[2])+150]
    cutoff=raw.index(b"<fileChecksum>")+len(b"<fileChecksum>")
    assert hashlib.sha1(raw[:cutoff]).hexdigest().encode()==raw[cutoff:cutoff+40]
    with MzML(files[0]) as src:
        assert src.index_source=="indexedmzML"
        assert src.decoded_scans==0
        assert (src.metadata["suggested_ms1_ppm"],src.metadata["suggested_ms2_ppm"])==(20,40)
        assert any(s.rt==8.5 and s.level==1 for s in src.scans)


def test_supplied_full_run(files):
    result=analyze_file(files[0],TARGETS,include_catalog=True,ms1_ppm=10,ms2_ppm=20,peak_picking_mode="ms1_all")
    assert len(result["features"])==5
    a=_at(result,8.5,"PC")
    b=_at(result,9.1,"PC")
    assert set(a["tracks"])==set(b["tracks"])=={"EAD"}
    assert {489.3214,687.4834,621.4364}.issubset(_masses(a,"EAD"))
    assert {465.3214,687.4834,621.4364}.issubset(_masses(b,"EAD"))
    assert 489.3214 not in _masses(b,"EAD") and 465.3214 not in _masses(a,"EAD")
    assert {s["id"] for s in a["ms2_scans"]}.isdisjoint(s["id"] for s in b["ms2_scans"])
    assert a["isotope"]["M1"]["status"]==a["isotope"]["M2"]["status"]=="consistent"
    for f,height in [(a,1_000_000),(b,650_000)]:
        independent=height*(4.5/60)*math.sqrt(2*math.pi)
        assert abs(f["area"]/independent-1)<.015
    assert a["target_name"] == b["target_name"] == "PC 16:0_18:2"
    assert not {"lipid_name", "evidence_level", "interpretation_note"} & b.keys()
    assert not {"score", "geometry", "mirror"} & a["tracks"]["EAD"].keys()
    lpc=_at(result,8.5,"LPC")
    assert lpc.get("isf_status") != "isf_confirmed"
    assert not lpc["quantifier"]
    sm=_at(result,10.2)
    assert {225.0999,264.2686,464.3374}.issubset(_masses(sm,"EAD"))
    ether=_at(result,11.5)
    assert {"HCD"}==set(ether["tracks"])
    assert all(a["rt"][0]<=a["rt"][-1] and len(a["rt"])==len(a["intensity"]) for a in result["xics"])


def test_extended_weak_fragments_and_hcd_polarity(files):
    result=analyze_file(files[1],TARGETS,ms1_ppm=10,ms2_ppm=20)
    for rt,regio in [(8.5,489.3214),(9.1,465.3214)]:
        feature=_at(result,rt,"PC")
        assert regio in _masses(feature,"EAD")
        track=feature["tracks"]["EAD"]
        consensus=dict(track["deconvoluted_consensus"])
        match=next(i for m,i in consensus.items() if abs(m-regio)<.0001)
        assert match/max(consensus.values())==pytest.approx(.002)
        assert all(math.isfinite(m) and i>0 for m,i in track["deconvoluted_consensus"])
    hcd=[f for f in result["features"] if abs(f["rt_apex"]-10.9)<.008 and f["target_name"].startswith("PC")]
    assert len(hcd)==2
    assert len({f["adduct_cluster_id"] for f in hcd})==1
    assert all(f["target_name"]=="PC 16:0_18:2" for f in hcd)
    neg=next(f for f in hcd if f["polarity"]==-1)
    assert {742.5392,255.2330,279.2330}.issubset(_masses(neg,"HCD"))
    assert {224.1046,226.0839,489.3214}.issubset(_masses(next(f for f in hcd if f["polarity"]==1),"HCD"))
    negative=analyze_file(files[1],TARGETS,polarity=-1)
    assert negative["features"] and all(f["polarity"]==-1 for f in negative["features"])


@pytest.mark.parametrize("fixture_index", [0, 1])
def test_weak_pc_ead_peaks_survive_all_three_tracks(fixture_index):
    # Independent masses and intensities from the benchmark's injected EAD scans.
    expected = {
        607.4208: .0018, 621.4364: .0036, 647.4521: .0035, 661.4677: .0039,
        686.4756: .0012, 687.4834: .0040, 688.4912: .0021, 701.4990: .0022,
        715.5147: .0020, 729.5303: .0019, 743.5460: .0025,
    }
    if fixture_index == 1:
        expected.update({489.3214: .0020, 646.4442: .0010})
    benchmark = Path(__file__).with_name(("benchmark_ead_hcd.mzML", "benchmark_audit_extended.mzML")[fixture_index])
    result = analyze_file(benchmark, TARGETS, ms1_ppm=10, ms2_ppm=20)
    track = _at(result, 8.5, "PC")["tracks"]["EAD"]
    for spectrum in (track["apex_single_scan"]["spectrum"], track["raw_consensus"], track["deconvoluted_consensus"]):
        counts = {round(mz, 4): intensity for mz, intensity in spectrum}
        base = max(counts.values())
        assert {mz: counts.get(mz, 0) / base for mz in expected} == pytest.approx(expected, abs=1e-8)
    apex_peaks = {round(p["mz"], 4): p for p in track["apex_single_scan"]["peaks"]}
    assert all(apex_peaks[mz]["retained_in_consensus"] and apex_peaks[mz]["filter_reason"] is None for mz in expected)
    assert track["deconvolution"]["feature"]["ppm_tol"] == 20


def test_canonical_contract_contains_three_spectra(files):
    result = analyze_file(files[0], TARGETS, ms1_ppm=10, ms2_ppm=20)
    tracks = [track for feature in result["features"] for track in feature["tracks"].values()]
    assert tracks
    assert all({"apex_single_scan","raw_consensus","deconvoluted_consensus"} <= track.keys() for track in tracks)
    assert all(not {"consensus","unfiltered_consensus","apex_spectrum"}.intersection(track) for track in tracks)


def test_identical_xic_windows_reuse_ms1_extraction(files, monkeypatch):
    import mzml_analysis
    original = mzml_analysis._window_intensities
    windows = []

    def observed(spectrum, lower, upper):
        windows.append((lower.tolist(), upper.tolist()))
        return original(spectrum, lower, upper)

    monkeypatch.setattr(mzml_analysis, "_window_intensities", observed)
    monkeypatch.setattr(mzml_analysis, "detect_features", lambda *a, **k: [])
    target = {"mz": 758.5694, "polarity": 1}
    one = analyze_file(files[0], [target])
    expected = list(windows)
    windows.clear()
    many = analyze_file(files[0], [target] * 128)
    assert expected and windows == expected
    assert len(many["xics"]) == 128
    assert all(row["intensity"] == one["xics"][0]["intensity"] for row in many["xics"])


def test_disk_backed_xics_and_spectrum_output_match_complete_report(files, tmp_path, monkeypatch):
    import numpy as np
    import mzml_analysis
    from mzml_output import FeatureSpool, make_preview, write_result

    options = dict(ms1_ppm=10, ms2_ppm=20, include_catalog=True)
    expected = json.loads(json.dumps(analyze_file(files[0],TARGETS,**options)))
    monkeypatch.setattr(mzml_analysis,"XIC_MEMORY_BYTES",1)
    monkeypatch.setattr(mzml_analysis.tempfile,"tempdir",str(tmp_path))
    path=tmp_path/"result.json"
    spool=FeatureSpool(tmp_path)
    try:
        with MzML(files[0]) as reader, mzml_analysis.analyze_compact(reader,TARGETS,ms2_sink=spool.add,**options) as result:
            assert len(list(tmp_path.glob("easylipid-xic-*"))) == 1
            assert isinstance(result["xics"][0]["intensity"],np.memmap)
            preview=make_preview(result,"test")
            assert preview["catalog_in_download"] is True and "catalog" not in preview
            assert "tracks" not in preview["features"][0] and preview["features"][0]["ms2_count"] > 0
            write_result(result,path,feature_spool=spool)
        assert not list(tmp_path.glob("easylipid-xic-*"))
        assert json.loads(path.read_text(encoding="utf-8")) == expected
    finally:
        spool.close()


def test_download_replacement_preserves_in_progress_file(tmp_path):
    import tempfile
    from mzml_output import ResultDownloads

    downloads=ResultDownloads()
    old=tempfile.TemporaryDirectory(dir=tmp_path)
    new=tempfile.TemporaryDirectory(dir=tmp_path)
    old_path=Path(old.name)/"result.json"
    old_path.write_bytes(b"old")
    new_path=Path(new.name)/"result.json"
    new_path.write_bytes(b"new")
    try:
        old_id=downloads.publish(old,{})
        with downloads.open(old_id) as (stream,length):
            new_id=downloads.publish(new,{})
            with downloads.open(old_id) as old_report:
                assert old_report is None
            assert old_path.is_file() and stream.read(length) == b"old"
        assert not old_path.exists()
        with downloads.open(new_id) as (stream,length):
            assert stream.read(length) == b"new"
    finally:
        downloads.close()


def test_xic_preview_keeps_extrema_and_endpoints():
    import numpy as np
    from mzml_output import _envelope

    rt=list(range(10_000))
    signal=np.zeros(len(rt))
    signal[1531],signal[9987]=8,10
    times, values=_envelope(rt,signal,600)
    assert len(times)<=600 and times == sorted(set(times))
    assert times[0] == 0 and times[-1] == 9999
    assert values[times.index(1531)] == 8 and values[times.index(9987)] == 10
