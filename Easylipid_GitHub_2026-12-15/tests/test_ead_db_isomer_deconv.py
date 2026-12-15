"""Exact EAD ladder and coeluting double-bond isomer regressions."""
import math

import numpy as np
import pytest

from ead import generate_ead
from identification_fcg import _fit_db, build_ead_diagnostic_basis, identify, settings, solve_allocation
from lipid_ms import _assemble, _mass, _parse
from mzml_local import analyze_file
from test_fcg_isomer_deconv import ABSENT_ISOTOPE
from test_mzml import cv, precursor, spectrum
from test_rplc_quant import ADDUCT_MASS, _m0, _pc

PC34_1=760.58508188
PAIR=("PC 16:0/18:1(9Z)","PC 16:0/18:1(11Z)")
PUFA=("PC 16:0/18:2(9Z,12Z)","PC 16:0/18:2(6Z,9Z)")
RATIOS=dict(allylic=2.3,saturated=1.,vinylic=.15,double_bond=0.)


def _ladder(chains):
    result=generate_ead("PC",chains,ordered=True)
    label=chains[1]
    sites=[int(token[:-1]) for token in label.split("(")[1][:-1].split(",")]
    geometry=[token[-1] for token in label.split("(")[1][:-1].split(",")]
    ladder={row["bond"]:float(row["exact_mz"]) for row in result["fragments"]
            if row["layer"]=="ladder" and row["source_chain"]=="sn2"}
    def strength(bond):
        if bond-1 in sites and bond+1 in sites:
            return .15
        return 2.3 if any(abs(site-bond)==1 for site in sites) else 1.
    spectrum={mass:strength(bond) for bond,mass in ladder.items()}
    hydrogen=float(_mass(_parse("H")))
    for site,configuration in zip(sites,geometry):
        bond=site+2
        mass=ladder[bond]
        spectrum[mass-hydrogen]=(0.2 if configuration=="Z" else 3.)*strength(bond)
    return spectrum


def _fixture(path, labels, fraction, *, noise=True, weak=False, truncated=False):
    chains=[tuple(label.split(" ",1)[1].split("/")) for label in labels]
    double_bonds=int(chains[0][1].split("(")[0].split(":")[1])
    base=("16:0",f"18:{double_bonds}")
    ion=_assemble("PC",base)["precursors"]["H"]
    mz=float(ion["exact_mz"])
    parent=generate_ead("PC",base,ordered=True)
    sn2=next(float(row["exact_mz"]) for row in parent["fragments"] if row["name"]=="甘油 C1–C2 断裂")
    pure=[_ladder(cs) for cs in chains]
    rng=np.random.default_rng(515)
    standards=[dict(is_name=f"PC {n}:0/{n}:0-d7",lipid_class="PC",concentration=1.,unit="uM",adducts=["H"])
               for n in (13,16,19,22)]
    standard_masses=[_pc(n*2,0,7)[0]+ADDUCT_MASS["H"] for n in (13,16,19,22)]
    def density(t,center):
        sigma=.043
        return math.exp(-.5*((t-center)/sigma)**2)/(sigma*math.sqrt(2*math.pi))
    with path.open("w",encoding="utf-8") as stream:
        stream.write('<mzML><referenceableParamGroupList count="1"><referenceableParamGroup id="mz">'
                     +cv(1000514,"m/z array")+'</referenceableParamGroup></referenceableParamGroupList>'
                     +'<run><spectrumList>')
        for index,t in enumerate(np.arange(0,2.43 if truncated else 3.01,.01)):
            analyte=2e6*_m0(34,double_bonds,0,"H")*density(t,2.4)
            peaks=[(mz,analyte+12.),(mz+1.00335484,.47*analyte),(mz+2.00670968,.12*analyte)]+[(m,1e5*_m0(n*2,0,7,"H")*density(t,r)+12.)
                for m,n,r in zip(standard_masses,(13,16,19,22),(.4,.8,1.2,1.6))]
            sid=f"s{index}"
            stream.write(spectrum(sid,index*2,t,peaks))
            # One scan isolates the count-floor test from consensus summation.
            if (weak and index==240) or (not weak and abs(t-2.4)<.082):
                ions={184.07332135:4000.,sn2:2600.}
                scale=5.7 if weak else 330*density(t,2.4)
                for profile,part in zip(pure,(fraction,1-fraction)):
                    if part:
                        for mass,response in profile.items():
                            perturbation=rng.uniform(.9,1.1) if noise else 1.
                            value=scale*part*response*perturbation
                            if not weak or value>=5:
                                ions[mass]=ions.get(mass,0.)+value
                ions[631.8732]=6.
                stream.write(spectrum(f"p{index}",index*2+1,t+.002,list(ions.items()),precursor(sid,mz,"EAD")))
        stream.write("</spectrumList></run></mzML>")
    return standards,base


def _analyze(tmp_path,labels,fraction,*,identification=None,**kwargs):
    path=tmp_path/"db-mixture.mzML"
    standards,base=_fixture(path,labels,fraction,**kwargs)
    result=analyze_file(path,[dict(head="PC",chains=list(base),adducts=["H"])],ms1_ppm=8,ms2_ppm=15,
                       quantification={"standards":standards},
                       identification={"branching_ratios":RATIOS} if identification is None else identification)
    feature,=result["features"]
    return feature


def test_theoretical_masses_basis_and_condition():
    basis=build_ead_diagnostic_basis(PAIR,PC34_1)
    for fragments,expected in zip(basis["fragments"],([675.4834,661.4677,647.4521],
                                                        [689.4990,649.4677,635.4521])):
        for mz in expected:
            assert min(abs(row["mz"]-mz) for row in fragments if row["mz"] is not None)<=.0001
    assert all(min(abs(basis["mz"]-mz))>.001 for mz in (184.0733,491.3370,745.5616,689.4990))
    assert basis["matrix"].sum(axis=0).tolist()==pytest.approx([1,1])
    assert basis["condition_number"]<2
    assert np.isinf(build_ead_diagnostic_basis((PAIR[0],PAIR[0].replace("9Z","9E")),PC34_1)["condition_number"])


def test_sodiated_sphingolipid_lcb_position_basis():
    labels=("SM d18:1(4E)/24:0","SM d18:1(8E)/24:0")
    mass=float(_assemble("SM",("d18:1","24:0"))["precursors"]["Na"]["exact_mz"])
    basis=build_ead_diagnostic_basis(labels,mass,"[M+Na]+")
    assert basis["matrix"].sum(axis=0)==pytest.approx([1.,1.])
    for site,fragments in zip((4,8),basis["fragments"]):
        assert any(r["source_chain"]=="LCB" and r["bond"]==site and r["weight"]==0. for r in fragments)
        row=next(r for r in fragments if r["source_chain"]=="LCB" and r["bond"]==site+1)
        assert row["bond_type"]=="allylic"
        assert row["triplet"]["h_gain"]-row["triplet"]["radical"]==pytest.approx(1.007825,abs=1e-6)


def test_nonidentifiable_mixture_has_no_arbitrary_allocation():
    design=np.array([[1.,0.,.5],[0.,1.,.5]])
    assert _fit_db(design,np.array([.5,.5]))[:2] == (None,"high_collinearity")


def test_four_double_bonds_build_dynamic_ladder():
    chains=("16:0","20:4")
    mass=float(_assemble("PC",chains)["precursors"]["H"]["exact_mz"])
    labels=("PC 16:0/20:4(5,8,11,14)","PC 16:0/20:4(6,9,12,15)")
    basis=build_ead_diagnostic_basis(labels,mass)
    assert basis["condition_number"]<2.
    assert [{r["bond"] for r in rows if r["bond_type"]=="double_bond"} for rows in basis["fragments"]]==[
        {5,8,11,14},{6,9,12,15}]


@pytest.mark.parametrize("fraction",[.1,.3,.5,.7,.9])
def test_coeluting_double_bond_position_gradient(tmp_path,fraction):
    feature=_analyze(tmp_path,PAIR,fraction)
    assert feature["Deconvolution_Status"]=="resolved"
    diagnostics=feature["ead_db_diagnostics"]
    assert diagnostics["diagnostic_scan_id"] and diagnostics["response_source"]=="calibrated"
    rows={r["Identified_Lipid"]:r for r in feature["fcg_assignments"]}
    assert rows.keys()==set(PAIR)
    for name, part in zip(PAIR,(fraction,1-fraction)):
        # The noisy one-scan regression uses an absolute error budget near minor constituents.
        assert rows[name]["Isomer_Fraction"]==pytest.approx(part,rel=.1,abs=.012)
        assert rows[name]["Calculated_Concentration"]==pytest.approx(part*20,rel=.1,abs=.24)
    assert sum(r["Calculated_Concentration"] for r in rows.values())==pytest.approx(20.,abs=1.)
    assert sum(r["Allocated_Corrected_Area"] for r in rows.values())==pytest.approx(feature["quant_area_total"])


def test_single_component_rejects_competing_position(tmp_path):
    feature=_analyze(tmp_path,PAIR,1.)
    assert len(feature["fcg_assignments"])==1
    assert feature["fcg_assignments"][0]["Identified_Lipid"]==PAIR[0]
    assert feature["Isomer_Fraction"]==1.
    basis=build_ead_diagnostic_basis(PAIR,PC34_1)
    observed=basis["matrix"]@np.array([.994,.006])
    assert solve_allocation(basis["matrix"],observed).tolist()==[1.,0.]


def test_independent_geometry_anchors(tmp_path):
    names=(PAIR[0],PAIR[1].replace("11Z","11E"))
    feature=_analyze(tmp_path,names,.5)
    rows={r["Identified_Lipid"]:r for r in feature["fcg_assignments"]}
    assert rows.keys()==set(names)
    assert rows[names[0]]["geometry"][0]["D_bar"]<-.1
    assert rows[names[1]]["geometry"][0]["D_bar"]>.05
    assert all(row["Isomer_Fraction"]==pytest.approx(.5,rel=.1) for row in rows.values())


def test_low_counts_retains_backbone_assignment():
    names=[label.split(" ",1)[1].split("/") for label in PAIR]
    basis=build_ead_diagnostic_basis(PAIR,PC34_1)
    low=[(float(mz),8.) for mz in basis["mz"]]
    # Include both exact bounding radicals so low counts trigger the explicit fallback.
    for chains in names:
        low.extend((mass,8.) for mass in _ladder(chains) if 630<mass<700)
    feature=dict(tracks={"EAD":{"deconvoluted_consensus":[(184.07332135,4000.),(491.33703986,3500.),*low],
                 "deconvolution":{"feature":{"abs_noise_floor":5.}}}},polarity=1,adduct="H",
                 ms2_scans=[dict(mode="EAD",energy=[dict(kind="KE",values=[10.])])])
    result=identify(feature,PC34_1,lambda *_:ABSENT_ISOTOPE,settings(True,8.),15.,"PC")
    assert result["status"]=="unresolvable"
    assert result["db_diagnostics"]["reason"]=="low_diagnostic_snr"
    row,=result["assignments"]
    assert (row["Identified_Lipid"],row["LSI_Confidence_Level"])==("PC 16:0/18:1",2)
    assert row["Isomer_Fraction"] is None


def test_pufa_position_mixture_rejects_rank_deficient_candidate_matrix(tmp_path):
    feature = _analyze(tmp_path,PUFA,.5)
    row, = feature["fcg_assignments"]
    assert row["deconvolution_reason"]=="high_collinearity"
    assert row["Isomer_Fraction"] is None
    assert row["Identified_Lipid"]=="PC 16:0/18:2"


def test_default_branching_retains_estimates_without_absolute_concentration(tmp_path):
    feature=_analyze(tmp_path,PAIR,.5,identification=True)
    assert feature["Deconvolution_Status"]=="resolved"
    assert all(row["Calculated_Concentration"] is None for row in feature["fcg_assignments"])
    assert sum(row["Isomer_Fraction"] for row in feature["fcg_assignments"])==pytest.approx(1.)


def test_truncated_peak_is_not_published(tmp_path):
    path=tmp_path/"truncated.mzML"
    standards,base=_fixture(path,PAIR,.3,truncated=True)
    result=analyze_file(path,[dict(head="PC",chains=list(base),adducts=["H"])],ms1_ppm=8,ms2_ppm=15,
                        quantification={"standards":standards})
    assert not result["features"] and not result["identified_lipids"]

