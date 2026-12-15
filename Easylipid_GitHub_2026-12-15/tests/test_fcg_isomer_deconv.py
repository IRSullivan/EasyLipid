"""FCG evidence, response calibration and full mzML RPLC regression fixtures."""
import csv
import json
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

import networkx as nx
import numpy as np
import pytest

from identification_fcg import Spectrum, build_graph, identify, score_graph, settings, solve_allocation
from lipid_ms import _assemble
from mzml_local import analyze_file, write_features
from test_mzml import cv, precursor, spectrum
from test_rplc_quant import _pc, _m0, ADDUCT_MASS

PC34_1 = 760.58508188
PC34_2 = 758.56943181
FORWARD = 491.33703986
REVERSE = 465.32138980
HEAD = 184.07332135
TARGET = dict(head="PC",chains=["16:0","18:1"],adducts=["H"])
PROFILES = {"geometry":[dict(head="PC",adduct="H",chain="18:2",position=pos,energy_ev=10.,
                             z_max=-.2,e_min=.2) for pos in (9,12)]}
RESPONSE_PROFILES = {"fragment_responses":[
    dict(mode="EAD",adduct="H",lipid="PC 16:0/18:1",peaks=[[FORWARD,2.]]),
    dict(mode="EAD",adduct="H",lipid="PC 18:1/16:0",peaks=[[REVERSE,1.]])]}

ABSENT_ISOTOPE = {f"M{i}":{"observed_ratio":None,"expected_ratio":None} for i in (1,2)}


def classify(peaks, mz, mode, config=True, known_adduct="H"):
    feature=dict(tracks={mode:{"deconvoluted_consensus":peaks}},adduct=known_adduct,polarity=1,
                 ms2_scans=[dict(mode=mode,energy=[dict(kind="KE",values=[10.])])])
    return identify(feature,mz,lambda *_:ABSENT_ISOTOPE,settings(config,10.),15.,
                    "PC" if known_adduct=="H" else None)


def test_headgroup_only_is_species_level():
    result=classify([(HEAD,10000)],PC34_1,"HCD")
    row,=result["assignments"]
    assert row["Identified_Lipid"]=="PC 34:1"
    assert row["LSI_Confidence_Level"]==4
    assert row["Isomer_Fraction"] is None
    assert row["annotation_flag"]=="Requires_EAD_or_Negative_MS2"


def test_fcg_double_bond_path_gains_and_geometry():
    graph=build_graph("PC",("16:0","18:2(9Z,12Z)"),"H","EAD")
    assert nx.is_directed_acyclic_graph(graph)
    assert all(abs(graph.nodes[a]["mz"]-graph.nodes[b]["mz"]-attrs["loss_mass"])<.0001
               for a,b,attrs in graph.edges(data=True))
    jumps=[(a,b) for a,b,attrs in graph.edges(data=True) if attrs["reaction"]=="ladder_cooccurrence"]
    assert len(jumps)==2
    assert all(abs(graph.nodes[a]["mz"]-graph.nodes[b]["mz"]-26.01565)<.0001 for a,b in jumps)
    rungs={node for link in jumps for node in link}
    masses=[(graph.nodes[n]["mz"],500.) for n in rungs]
    h_losses=[(a["mz"],100.) for _,a in graph.nodes(data=True) if a["ion_role"]=="allylic_triplet"
              and a["bond"] in (10,13) and "失氢" in a["name"]]
    assert h_losses
    complete=[(HEAD,1000.),(489.3213898,700.)]+masses+h_losses
    scored, rows=score_graph(graph,Spectrum(complete,15))
    isolated, _=score_graph(graph,Spectrum(complete[:2]+masses[:1],15))
    assert 0 <= isolated < scored <= 1
    assert any(r["cooperative"] and r["ion_role"]=="ead_ladder" for r in rows)
    result=classify(complete,PC34_2,"EAD",PROFILES)
    row,=result["assignments"]
    assert row["Identified_Lipid"]=="PC 16:0/18:2(9Z,12Z)"
    assert row["LSI_Confidence_Level"]==1
    assert {g["position"] for g in row["geometry"]}=={9,12}
    coarse,=classify(complete,PC34_2,"EAD")["assignments"]
    assert coarse["LSI_Confidence_Level"]==2 and coarse["position_label"]=="PC 16:0/18:2(9,12)"


def write_mixture(path, fraction, *, truncated=False, noise=False, unequal=False):
    standard_c=[13,16,19,22]
    standards=[dict(is_name=f"PC {n}:0/{n}:0-d7",lipid_class="PC",concentration=1.,unit="uM",
                    adducts=["H"]) for n in standard_c]
    std_centers=[.4,.8,1.2,1.6]
    times=np.arange(0,2.43 if truncated else 3.01,.01)
    def density(t,center):
        sigma=.043
        return math.exp(-.5*((t-center)/sigma)**2)/(sigma*math.sqrt(2*math.pi))
    response=100000.
    standard_masses=[_pc(n*2,0,7)[0]+ADDUCT_MASS["H"] for n in standard_c]
    with Path(path).open("w",encoding="utf-8") as stream:
        stream.write('<mzML><referenceableParamGroupList count="1"><referenceableParamGroup id="mz">'
                     +cv(1000514,"m/z array")+'</referenceableParamGroup></referenceableParamGroupList>'
                     +'<run><spectrumList>')
        for index,t in enumerate(times):
            analyte=response*20*_m0(34,1,0,"H")*density(t,2.4)
            peaks=[(PC34_1,analyte+12.),(PC34_1+1.00335484,.47*analyte),(PC34_1+2.00670968,.12*analyte)]+[(m,response*_m0(n*2,0,7,"H")*density(t,r)+12.)
                for m,n,r in zip(standard_masses,standard_c,std_centers)]
            sid=f"s{index}"
            stream.write(spectrum(sid,index*2,t,peaks))
            if abs(t-2.4)<.082:
                gain=density(t,2.4)*300
                fragments=[(HEAD,gain*2),(FORWARD,gain*fraction*(2 if unequal else 1))]
                other=1-fraction if not noise else .009
                if other:
                    fragments.append((REVERSE,gain*other))
                fragments.extend([(304.1472,gain*.004),(678.5021,gain*.008)])
                stream.write(spectrum(f"p{index}",index*2+1,t+.002,fragments,precursor(sid,PC34_1,"EAD")))
        stream.write("</spectrumList></run></mzML>")
    return standards


def run_mixture(tmp_path, fraction, **kwargs):
    path=tmp_path/"mixture.mzML"
    standards=write_mixture(path,fraction,**kwargs)
    identification={"assume_equal_response":True}
    if kwargs.get("unequal"):
        identification=RESPONSE_PROFILES
    out=analyze_file(path,[TARGET],ms1_ppm=8,ms2_ppm=15,
                     quantification={"standards":standards},identification=identification)
    feature,=out["features"]
    return out,feature


@pytest.mark.parametrize("fraction",[.1,.3,.5,.7,.9])
def test_coeluting_isomers_recover_fraction_and_absolute_concentration(tmp_path,fraction):
    output,feature=run_mixture(tmp_path,fraction)
    rows={r["Identified_Lipid"]:r for r in feature["fcg_assignments"]}
    assert rows.keys()=={"PC 16:0/18:1","PC 18:1/16:0"}
    for name, expected in (("PC 16:0/18:1",fraction),("PC 18:1/16:0",1-fraction)):
        assert rows[name]["Isomer_Fraction"]==pytest.approx(expected,rel=.10)
        assert rows[name]["Calculated_Concentration"]==pytest.approx(20*expected,rel=.10)
    assert sum(r["Calculated_Concentration"] for r in rows.values())==pytest.approx(20,abs=1.)
    assert sum(r["Allocated_Corrected_Area"] for r in rows.values())==pytest.approx(feature["quant_area_total"])
    assert len(output["identified_lipids"])==2
    path=tmp_path/"results.csv"
    write_features(output,path)
    with path.open(encoding="utf-8-sig",newline="") as stream:
        exported=list(csv.DictReader(stream))
    assert {r["lipid_name"] for r in exported}==rows.keys()
    assert all("FCG_Margin" in row and "FCG_Null_ZScore" in row for row in exported)
    assert all(float(row["FCG_Margin"]) == feature["FCG_Margin"] for row in exported)


def test_measured_profiles_correct_unequal_fragment_response(tmp_path):
    _,feature=run_mixture(tmp_path,.3,unequal=True)
    rows={row["Identified_Lipid"]:row for row in feature["fcg_assignments"]}
    assert feature["Deconvolution_Status"]=="Calibrated_Fragment_Response"
    assert rows["PC 16:0/18:1"]["Isomer_Fraction"]==pytest.approx(.3,abs=.015)
    assert rows["PC 16:0/18:1"]["Calculated_Concentration"]==pytest.approx(6,rel=.10)


def test_noise_suppression_and_unidentifiable_design(tmp_path):
    _,feature=run_mixture(tmp_path,1.,noise=True)
    row,=feature["fcg_assignments"]
    assert row["Identified_Lipid"]=="PC 16:0/18:1"
    assert row["Isomer_Fraction"]==1.
    assert solve_allocation(np.eye(2),[.991,.009]).tolist()==[1.,0.]
    assert solve_allocation([[1.,1.]],[1.]) is None



def test_negative_acyl_evidence_and_ambiguous_isotope():
    mz=float(_assemble("PC",["16:0","18:1"])["precursors"]["HCOO"]["exact_mz"])
    feature=dict(tracks={"HCD":{"deconvoluted_consensus":[(168.0431,1000),(255.2330,600),(281.2486,500)]}},
                 adduct="HCOO",polarity=-1,ms2_scans=[])
    cfg=settings(True,8.)
    result=identify(feature,mz,lambda *_:ABSENT_ISOTOPE,cfg,15.,"PC")
    row,=result["assignments"]
    assert (row["Identified_Lipid"],row["LSI_Confidence_Level"])==("PC 16:0_18:1",3)
    abnormal={"M1":{"observed_ratio":3.,"expected_ratio":.45},"M2":{"observed_ratio":4.,"expected_ratio":.1}}
    assert not identify(feature,mz,lambda *_:abnormal,cfg,15.,"PC")["assignments"]


def test_raw_mass_infers_calibration_class_and_equal_response_opt_in(tmp_path):
    path=tmp_path/"raw.mzML"
    standards=write_mixture(path,.3)
    options=dict(ms1_ppm=8,ms2_ppm=15,quantification={"standards":standards})
    out=analyze_file(path,[{"mz":PC34_1,"polarity":1}],**options)
    feature,=out["features"]
    assert feature["adduct"]=="H" and feature["quantifier"]
    assert len(feature["fcg_assignments"])==2
    assert all(row["Calculated_Concentration"] is None for row in feature["fcg_assignments"])
    out=analyze_file(path,[{"mz":PC34_1,"polarity":1}],identification={"assume_equal_response":True},**options)
    assert sum(row["concentration"] for row in out["identified_lipids"])==pytest.approx(20.,abs=1.)
    disabled=analyze_file(path,[TARGET],identification=False)
    assert "identified_lipids" not in disabled


def test_shared_headgroup_does_not_pick_an_ether_linkage():
    mz=float(_assemble("PC",["O-16:0","18:1"])["precursors"]["H"]["exact_mz"])
    query=classify([(HEAD,10000.)],mz,"HCD")
    assert query["status"]=="Ambiguous_Species"
    assert set(query["alternatives"])=={"PC O-34:1","PC P-34:0"}
    assert not query["assignments"]


if __name__=="__main__" and len(sys.argv)==3 and sys.argv[1]=="--fixture":
    path=Path(sys.argv[2])
    std=write_mixture(path,.3,unequal=True)
    path.with_suffix(".json").write_text(json.dumps(std),encoding="utf-8")
    path.with_suffix(".profiles.json").write_text(json.dumps(RESPONSE_PROFILES),encoding="utf-8")
