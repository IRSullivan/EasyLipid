"""Acceptance cases for the DDA precursor-to-publication pipeline."""
import csv
import json
from pathlib import Path
import shutil
import subprocess

import numpy as np
import pytest

from build import render
from identification_fcg import Spectrum, build_graph, score_graph
from mzml_analysis import _isf, _normalize_times
from mzml_local import analyze_file, write_features
from mzml_reader import Scan
from mzml_signal import build_consensus_and_deconvolve, detect_features
from primary_peaks import rank_primary_peaks
from test_dda_adaptive_peak_picking import _gaussian, _write_dda
from test_single_primary_rt_dedup import _candidate

MASS = 760.58508187
TARGET = dict(head="PC",chains=["16:0","18:1"],adducts=["H"])


@pytest.fixture
def report(tmp_path):
    rt = np.linspace(8.1,8.9,161)
    y = _gaussian(rt,8.5,.13)
    signals = [(MASS,y),(MASS+1.00335484,.47*y),(MASS+2.00670968,.12*y)]
    path = _write_dda(tmp_path/"rounded.mzML",rt,signals,[(8.5,760.6,False)],
                      {760.6:[(184.07332135,10000.),(491.337,9000.)]})
    return analyze_file(path,[TARGET],ms1_ppm=10)


def test_rounded_header_is_refined_and_bound(report):
    hit, = report["identified_lipids"]
    assert hit["lipid_name"].startswith("PC ")
    assert hit["mz"] == pytest.approx(MASS,abs=.0001)
    feature, = report["features"]
    assert feature["ms2_scans"][0]["refined_mz"] == pytest.approx(MASS,abs=.0001)
    assert hit["rt_apex"] == pytest.approx(8.5)


def test_high_purity_single_peak_survives_without_cross_scan_support():
    scans=[dict(id="mixed",rt=8.48,peaks=[(400.,500.)],isolation_purity=.30),
           dict(id="clean",rt=8.50,peaks=[(489.3214,10.)],isolation_purity=.90),
           dict(id="head",rt=8.52,peaks=[(184.07332135,10000.)],isolation_purity=.90)]
    result=build_consensus_and_deconvolve(scans,([8.48,8.50,8.52],[1,3,1]))
    assert any(row["mz"]==400. for row in result["raw_consensus"])
    peaks={row["mz"]:row for row in result["deconvoluted_consensus"]}
    assert set(peaks)=={184.07332135,489.3214}
    assert peaks[489.3214]["source_scan_ids"]==["clean"]
    spectrum=Spectrum([(mz,p["intensity"]) for mz,p in peaks.items()],20,
                      sources={mz:p["source_scan_ids"] for mz,p in peaks.items()})
    _,evidence=score_graph(build_graph("PC",("16:0","18:2"),"H","EAD"),spectrum)
    assert not any(hit["cooperative"] for hit in evidence)


def test_coelution_alone_is_not_isf():
    trace=([8.48,8.5,8.52],[2,8,2])
    fields=dict(rt_start=8.48,rt_apex=8.5,rt_end=8.52,polarity=1,adduct="H",_trace=trace,flags=[])
    child=dict(fields,id="L",target_id="L",height=8.,mz=496.3398,tracks={})
    parent=dict(fields,id="P",target_id="P",height=80.,mz=760.5851,tracks={})
    targets={"L":dict(head="LPC",parsed=[dict(label="16:0")]),
             "P":dict(head="PC",parsed=[dict(label="16:0"),dict(label="18:1")])}
    _isf([child,parent],targets,10,20)
    assert "isf_status" not in child
    parent["tracks"]={"HCD":{"deconvoluted_consensus":[(child["mz"],100.)]}}
    _isf([child,parent],targets,10,20)
    assert child["isf_status"]=="isf_suspected" and not child["flags"]


def test_tiers_and_rt_ambiguity_keep_isomers_separate():
    direct = _candidate("direct",8.5,score=.50)
    second = _candidate("second",8.7,score=.49)
    rescued = _candidate("rescue",9.,score=None,isotope=.99,residual=0.)
    rescued["peak_rescue_method"]="MS1_Coeluting_Adduct"
    a = _candidate("a",9.1,identity="PC 16:0_18:1",level=3)
    b = _candidate("b",9.2,identity="PC 16:1_18:0",level=3)
    rank_primary_peaks([direct,second,rescued,a,b])
    assert direct["is_primary_peak"] and direct["rt_selection_status"]=="RT_Ambiguity"
    assert not second["is_primary_peak"] and not rescued["is_primary_peak"]
    assert a["is_primary_peak"] and b["is_primary_peak"]


def test_published_rt_is_shared_by_csv_and_pathway(report,tmp_path):
    output = tmp_path/"lipids.csv"
    write_features(report,output)
    with output.open(encoding="utf-8-sig") as stream:
        line, = csv.DictReader(stream)
    hit, = report["identified_lipids"]
    assert line["lipid_name"] == hit["lipid_name"]
    assert float(line["rt_apex"]) == hit["rt_apex"]
    assert hit["pathway_selected"]
    root = Path(__file__).resolve().parents[1]
    assert (root/"Easylipid.html").read_text(encoding="utf-8") == render()
    node = shutil.which("node")
    if node:
        script = """const {pathwayExportAdapter,publishedRows,pathwayCsv}=require('./pathway-export.js');
          const data=JSON.parse(require('fs').readFileSync(0,'utf8'));
          const [[,record]]=publishedRows(data.features,data.identified_lipids);
          console.log(JSON.stringify({mainRt:record.rt_apex,
           csv:pathwayCsv([data.identified_fields,data.identified_fields.map(f=>record[f])]),
           rt:pathwayExportAdapter(data).lipidRtCsv}));"""
        result=subprocess.run([node,"-e",script],input=json.dumps(report),text=True,check=True,
                              cwd=root,capture_output=True,encoding="utf-8")
        data=json.loads(result.stdout)
        assert data["mainRt"] == hit["rt_apex"]
        assert list(csv.DictReader(data["csv"].splitlines())) == [line]
        row, = csv.DictReader(data["rt"].splitlines())
        assert float(row["RT_min"]) == hit["rt_apex"] and row["Adduct"] == hit["adduct"]


def test_locally_inferred_rt_and_truncated_signal():
    a = Scan("a",1,8.49,1,False,None,1,2,0)
    b = Scan("b",2,None,1,False,None,2,3,0,unresolved_rt=510.)
    c = Scan("c",1,8.51,1,False,None,3,4,0)
    result = _normalize_times([a,b,c])
    assert result[1].rt == pytest.approx(8.5)
    assert result[1].rt_unit_source == "inferred_second"
    assert not detect_features(np.linspace(0,1,61),np.linspace(0,1000,61))
