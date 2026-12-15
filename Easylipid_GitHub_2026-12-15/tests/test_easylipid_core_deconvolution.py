"""Synthetic acceptance for the EAD ablations and cross-adduct RT assignment."""
import csv
import json
from pathlib import Path
import shutil
import subprocess

import numpy as np
import pytest

from build import render
from ead import generate_ead
from identification_fcg import DECONVOLUTION_MODES, _fit_db
from lipid_ms import _assemble
from mzml_analysis import _likely_type_ii
from mzml_local import analyze_file, write_features
from test_dda_adaptive_peak_picking import _gaussian, _write_dda
from test_ead_db_isomer_deconv import PAIR, PC34_1, _ladder

TARGET = dict(head="PC",chains=["16:0","18:1"],adducts=["H"])


def _combined(inputs):
    values = {}
    for profile,scale in inputs:
        for mz,intensity in profile.items():
            values[mz] = values.get(mz,0.) + intensity*scale
    return [(184.07332135,30_000.),(491.33703986,25_000.),*values.items()]


def _ablation_fixture(tmp_path):
    rt = np.arange(8.15,8.85,.005)
    y = _gaussian(rt,8.5,.17)
    noise_mz = PC34_1+.16
    contaminant = np.where(np.abs(rt-8.46)<.011,y*3.,0.)
    pure = [_ladder(name.split(" ",1)[1].split("/")) for name in PAIR]
    response = [(.35,pure[0]),(1.5,pure[1])]
    profiles = [dict(mode="EAD",adduct="H",lipid=name,peaks=[(m,scale*i) for m,i in spectrum.items()])
                for name,(scale,spectrum) in zip(PAIR,response)]
    h2 = PC34_1+.003
    clean = _combined([(pure[0],.30*.35*3000),(pure[1],.70*1.50*3000)])
    mixed = _combined([(pure[0],1.7*3000),(pure[1],.20*3000)])
    path = _write_dda(tmp_path/"ablation.mzML",rt,[(PC34_1,y),(PC34_1+1.003355,.47*y),
                      (PC34_1+2.006710,.12*y),(noise_mz,contaminant)],
                      [(8.46,h2,False),(8.5,PC34_1,False)],{h2:mixed,PC34_1:clean})
    return path,profiles


def test_asymmetric_blinded_mixture_across_all_ablation_modes(tmp_path):
    path,profiles = _ablation_fixture(tmp_path)
    results = {mode:analyze_file(path,[TARGET],ms1_ppm=10,deconvolution_mode=mode,
                                identification={"fragment_responses":profiles,"ead_closed_calibration_panel":True}) for mode in DECONVOLUTION_MODES}
    errors = {}
    for mode,report in results.items():
        feature, = report["features"]
        shares = {r["Identified_Lipid"]:r["Isomer_Fraction"] for r in feature["fcg_assignments"]}
        assert sum(shares.values()) == pytest.approx(1.), (mode,feature.get("ead_db_diagnostics"))
        errors[mode] = abs(shares.get(PAIR[0],0.)-.30)
    feature, = results["full_scan_traceable"]["features"]
    assert errors["full_scan_traceable"] < .025
    assert all(error > errors["full_scan_traceable"]+.08 for mode,error in errors.items()
               if mode!="full_scan_traceable")
    assert feature["ead_db_diagnostics"]["response_source"]=="calibrated"
    assert feature["ead_db_diagnostics"]["calibration_kind"]=="isomer_profiles"
    assert feature["ead_db_diagnostics"]["diagnostic_scan_id"]=="dda1"


def test_near_collinear_and_incompatible_models_refuse_proportions():
    matrix = np.array([[.51,.50],[.49,.50]])
    assert _fit_db(matrix,np.array([.5,.5]))[1]=="high_collinearity"
    matrix = np.array([[1.,0.],[0.,1.],[0.,0.]])
    assert _fit_db(matrix,np.array([.1,.1,10.]))[1]=="high_relative_residual"


@pytest.mark.parametrize("local_h",[True,False])
def test_sibling_anchor_suppresses_distant_headgroup_peak(tmp_path,local_h):
    rt = np.arange(5.7,12.,.01)
    h,na = [float(_assemble("PC",TARGET["chains"])["precursors"][key]["exact_mz"]) for key in ("H","Na")]
    actual = _gaussian(rt,11.45,.14) if local_h else np.zeros(len(rt))
    sodium = _gaussian(rt,11.45,.16)
    distant = _gaussian(rt,6.10,.14)
    signals = [(h,actual+distant),(h+1.003355,.47*(actual+distant)),(h+2.006710,.12*(actual+distant)),
               (na,sodium),(na+1.003355,.47*sodium),(na+2.006710,.12*sodium)]
    ead = generate_ead("PC",TARGET["chains"],adduct="Na",ordered=True)["fragments"]
    fragments = {h:[(184.07332135,15_000.)],na:[(float(r["exact_mz"]),8_000.)
                 for r in ead if r["layer"] in ("headgroup","regio")]}
    path = _write_dda(tmp_path/"siblings.mzML",rt,signals,[(6.10,h,False),(11.45,na,False)],fragments)
    report = analyze_file(path,[dict(TARGET,adducts=["H","Na"])],ms1_ppm=10,min_height=300.)
    far = min((f for f in report["features"] if f["adduct"]=="H"),key=lambda f:f["rt_apex"])
    assert far["adduct_group_status"]=="distant_isobaric_ambiguity" and not far["is_primary_peak"]
    sodium_row, = [row for row in report["identified_lipids"] if row["adduct"]=="Na"]
    assert sodium_row["rt_apex"] == pytest.approx(11.45)
    protons = [row for row in report["identified_lipids"] if row["adduct"]=="H"]
    if not local_h:
        assert not protons and sodium_row["undetected_sibling_adducts"] == ["H"]
        return
    hit, = protons
    assert hit["rt_apex"] == pytest.approx(11.45)
    assert hit["rt_sync_source"]=="anchored_by_sibling_adduct"
    assert hit["adduct_coelution_score"] >= .75
    _verify_exports(report,hit,tmp_path)


def _verify_exports(report,hit,tmp_path):
    root=Path(__file__).resolve().parents[1]
    assert (root/"Easylipid.html").read_text(encoding="utf-8")==render()
    output=tmp_path/"published.csv"
    write_features(report,output)
    with output.open(encoding="utf-8-sig") as stream:
        assert [float(r["rt_apex"]) for r in csv.DictReader(stream) if r["adduct"]=="H"] == [hit["rt_apex"]]
    node=shutil.which("node")
    if node:
        script="""const {publishedRows,pathwayExportAdapter}=require('./pathway-export.js');
          const r=JSON.parse(require('fs').readFileSync(0,'utf8'));
          console.log(JSON.stringify([publishedRows(r.features,r.identified_lipids).map(([,a])=>[a.adduct,a.rt_apex]),
            pathwayExportAdapter(r).lipidRtCsv]));"""
        proc=subprocess.run([node,"-e",script],input=json.dumps(report),encoding="utf-8",cwd=root,
                            capture_output=True,check=True)
        table, export=json.loads(proc.stdout)
        assert [rt for adduct,rt in table if adduct=="H"]==[hit["rt_apex"]]
        assert [float(row["RT_min"]) for row in csv.DictReader(export.splitlines()) if row["Adduct"]=="H"]==[hit["rt_apex"]]


def test_type_ii_candidate_requires_donor_envelope_evidence():
    donor=PC34_1-2.01565006
    masses=np.array([donor,donor+1.00335484,PC34_1])
    formula="C42H83NO8P"
    assert _likely_type_ii((masses,np.array([1000.,450.,80.])),PC34_1,formula,20,80.)
    assert not _likely_type_ii((masses,np.array([1000.,0.,80.])),PC34_1,formula,20,80.)
