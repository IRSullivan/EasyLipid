"""Literal user references and independent elemental mass checks."""
from decimal import Decimal as D
import re

import pytest

from ead import generate_ead
from lipid_ms import calculate

# NIST isotope data and CODATA m_e/u. No application symbols provide oracle masses.
ATOMS={"C":D("12"),"H":D("1.00782503223"),"N":D("14.00307400443"),"O":D("15.99491461957"),
       "P":D("30.97376199842"),"Na":D("22.9897692820"),"K":D("38.9637064864")}
ELECTRON=D("0.0005485799090441")
TOL=D("0.0001")
ADDUCTS={"H":"H","Na":"Na","K":"K","NH4":"NH4","-H":"H","HCOO":"CHO2","CH3COO":"C2H3O2"}
OFFSETS={"H":"1.007276","Na":"22.989221","NH4":"18.033826","-H":"-1.007276","HCOO":"44.998203","CH3COO":"59.013853"}
MASS=[
    ("PC",["16:0","18:2"],"C42H80NO8P","757.5622",("758.5694","780.5514","802.5604")),
    ("PC",["18:2","16:0"],"C42H80NO8P","757.5622",("758.5694","780.5514","802.5604")),
    ("SM",["d18:1","16:0"],"C39H79N2O6P","702.5676",("703.5749","725.5568","747.5658")),
    ("Cer",["d18:1","12:0"],"C30H59NO3","481.4495",("482.4568","504.4387","526.4477")),
    ("Cer",["t18:0","24:0"],"C42H85NO4","667.6479",("668.6551","690.6371","712.6461")),
    ("PC",["O-16:0","18:1"],"C42H84NO7P","745.5985",("746.6058","768.5878","790.5967")),
    ("PC",["P-16:0","18:0"],"C42H84NO7P","745.5985",("746.6058","768.5878","790.5967")),
    ("PE",["O-16:0","18:1"],"C39H78NO7P","703.5516",("704.5589","726.5408","748.5498")),
]
FORWARD=["16:0","18:2(9Z,12Z)"]
REVERSE=FORWARD[::-1]
LADDER={17:("CH3","743.5460"),16:("C2H5","729.5303"),15:("C3H7","715.5147"),14:("C4H9","701.4990"),
        13:("C5H11","687.4834"),11:("C7H13","661.4677"),10:("C8H15","647.4521"),8:("C10H17","621.4364"),7:("C11H19","607.4208")}


def neutral(formula):
    tokens=re.findall(r"([A-Z][a-z]?)(\d*)",formula)
    assert "".join(a+b for a,b in tokens)==formula
    return sum(ATOMS[a]*int(b or 1) for a,b in tokens)


def near(actual,expected):
    error=abs(D(actual)-D(expected))
    assert error<=TOL,(actual,str(expected),str(error))


def fragment(result,mz,layer=None):
    candidates=[r for r in result["fragments"] if layer is None or r["layer"]==layer]
    assert candidates
    match=min(candidates,key=lambda r:abs(D(r["exact_mz"])-D(mz)))
    near(match["exact_mz"],mz)
    return match


@pytest.mark.parametrize("adduct,offset",OFFSETS.items())
def test_table_a(adduct,offset):
    value=calculate("PC",["16:0","18:2"])["precursors"][adduct]["exact_offset"]
    near(value,offset)


@pytest.mark.parametrize("head,chains,formula,mass,ions",MASS)
def test_table_b_seven_adducts(head,chains,formula,mass,ions):
    d=calculate(head,chains,ordered=head in ("PE","PC"))
    assert d["formula"]==formula
    near(d["exact_neutral_mass"],mass)
    for name,value in zip(("H","Na","HCOO"),ions):
        near(d["precursors"][name]["exact_mz"],value)
    for name,delta in ADDUCTS.items():
        z=-1 if name in ("-H","HCOO","CH3COO") else 1
        ref=neutral(formula)+(-1 if name=="-H" else 1)*neutral(delta)-z*ELECTRON
        near(d["precursors"][name]["exact_mz"],ref)


@pytest.mark.parametrize("chains,sn,loss,absent",[
    (FORWARD,"489.3214","269.2481","465.3214"),(REVERSE,"465.3214","293.2481","489.3214"),
    (["O-16:0","18:1(9Z)"],"491.3370","255.2688",None),(["P-16:0","18:0"],"493.3527","253.2531",None)])
def test_pc_anchors(chains,sn,loss,absent):
    d=generate_ead("PC",chains,ordered=True)
    for mz in ("184.0733","224.1046","226.0839"):
        fragment(d,mz,"headgroup")
    f=fragment(d,sn,"regio")
    near(f["exact_loss_mass"],loss)
    if absent:
        assert not any(abs(D(r["exact_mz"])-D(absent))<=TOL for r in d["fragments"])


def test_sphingolipid_backbone_and_double_dehydration():
    sm=generate_ead("SM",["d18:1","16:0"])
    for expected in ["184.0733","225.0999","264.2686","464.3374"]:
        fragment(sm,expected)
    assert not {"224.1046","226.0839"}.intersection(r["mz"] for r in sm["fragments"])
    cer=generate_ead("Cer",["d18:1","12:0"],adduct="Na")
    near(fragment(cer,"265.2012","lcb")["exact_loss_mass"],"239.2375")
    f=fragment(cer,"264.2686")
    assert f["formula"]=="C18H34N"


def test_vinyl_homolysis():
    spl=generate_ead("PC",["P-16:0","18:0"],ordered=True)
    f=fragment(spl,"549.3789","regio")
    assert f["loss_formula"]=="C14H29" and f["radical"]
    near(f["exact_loss_mass"],"197.2269")


def test_table_c_ladder():
    rows={f["bond"]:f for f in generate_ead("PC",FORWARD,ordered=True)["fragments"] if f["layer"]=="ladder"}
    parent=neutral("C42H81NO8P")-ELECTRON
    for k,(loss,value) in LADDER.items():
        near(rows[k]["exact_mz"],value)
        near(rows[k]["exact_mz"],parent-neutral(loss))
        assert rows[k]["loss_formula"]==loss
    for high,low,step in [(17,16,"14.015650"),(13,11,"26.015650"),(10,8,"26.015650")]:
        near(D(rows[high]["exact_mz"])-D(rows[low]["exact_mz"]),step)
    assert 9 not in rows and 12 not in rows


def test_table_c_theoretical_triplets():
    d=generate_ead("PC",FORWARD,ordered=True)
    for mz in ("686.4756","688.4912","646.4442"):
        fragment(d,mz,"triplet")
    radical=fragment(d,"687.4834","ladder")
    for b in ("686.4756","688.4912"):
        near(abs(D(fragment(d,b,"triplet")["exact_mz"])-D(radical["exact_mz"])),"1.007825")
    assert {489.3214, 687.4834}.issubset({float(f["mz"]) for f in d["fragments"]})


@pytest.mark.parametrize("chain,forbidden",[
    ("18:0",[]),("20:4(5Z,8Z,11Z,14Z)",[5,8,11,14]),("22:6(4Z,7Z,10Z,13Z,16Z,19Z)",[4,7,10,13,16,19])])
def test_saturated_and_pufa(chain,forbidden):
    d=generate_ead("PC",["17:0",chain],ordered=True)
    assert sorted(f["bond"] for f in d["forbidden"])==forbidden
    if not forbidden:
        assert not any(f["layer"]=="ladder" for f in d["fragments"])


@pytest.mark.parametrize("head,chains,key",[("PC",["-16:0","18:1"],"H"),("PC",["16:0","18:1"],"Cu"),
                                          ("PC",["16:0","18:2(9Z,9E)"],"H")])
def test_invalid_inputs(head,chains,key):
    with pytest.raises(ValueError):
        generate_ead(head,chains,adduct=key)


def test_lyso_occupied_positions():
    p1=generate_ead("LPC",["16:0"],sn_position=1)
    p2=generate_ead("LPC",["16:0"],sn_position=2)
    assert not any(f["loss_formula"]=="CH3O" for f in p1["fragments"])
    assert any(f["loss_formula"]=="CH3O" and f["loss_mass"]=="31.0184" for f in p2["fragments"])


def test_literal_t18_0_products():
    d=generate_ead("Cer",["t18:0","24:0"],adduct="Na")
    parent_formula="C42H85NO4Na"
    assert d["precursor"]["formula"]==parent_formula
    near(d["precursor"]["exact_mz"],"690.6371")
    main_products=[
        ("C14H30","198.2348","C28H55NO4Na","492.4023",False),
        ("C15H32O","228.2453","C27H53NO3Na","462.3918",False),
        ("C16H33O2","257.2481","C26H52NO2Na","433.3890",True),
    ]
    homolysis_alternatives=[
        ("C14H29","197.2269","C28H56NO4Na","493.4102",True),
        ("C15H31O","227.2375","C27H54NO3Na","463.3996",True),
    ]
    for loss,loss_mass,formula,mz,_ in main_products+homolysis_alternatives:
        near(neutral(loss),loss_mass)
        near(neutral(formula)-ELECTRON,mz)
        assert neutral(parent_formula)-neutral(loss)==neutral(formula)
    by_formula={hit["formula"]:hit for hit in d["fragments"] if hit["layer"]=="lcb"}
    assert {row[2] for row in main_products+homolysis_alternatives} <= by_formula.keys()
    for loss,loss_mass,formula,mz,radical in main_products+homolysis_alternatives:
        hit=by_formula[formula]
        assert (hit["loss_formula"],hit["radical"])==(loss,radical)
        near(hit["exact_loss_mass"],loss_mass)
        near(hit["exact_mz"],mz)


def test_literal_t18_0_low_mass_cluster():
    d=generate_ead("Cer",["t18:0","24:0"],adduct="Na")
    expected=[
        ("[LCB - 2H2O - H]+","C18H34NO","280.2635",False),
        ("[LCB - H2O + Na]+","C18H37NO2Na","322.2717",False),
        ("[C23H47CONH· + Na]+","C24H48NONa","389.3628",True),
    ]
    by_formula={hit["formula"]:hit for hit in d["fragments"]}
    for name,formula,mz,radical in expected:
        near(neutral(formula)-ELECTRON,mz)
        hit=by_formula[formula]
        assert (hit["name"],hit["radical"])==(name,radical)
        near(hit["exact_mz"],mz)
    protonated=generate_ead("Cer",["t18:0","24:0"],adduct="H")
    h_formulas={hit["formula"] for hit in protonated["fragments"]}
    assert "C18H34NO" in h_formulas
    assert not {"C18H37NO2Na","C24H48NONa"} & h_formulas

    other_acyl=generate_ead("Cer",["t18:1(8Z)","20:1(11Z)"],adduct="Na")
    acyl=next(f for f in other_acyl["fragments"] if f["formula"]=="C20H38NONa")
    assert acyl["name"]=="[C19H37CONH· + Na]+"
    near(acyl["exact_mz"],neutral("C20H38NONa")-ELECTRON)


def test_t18_same_retained_fragment_vectors():
    # A distal double bond subtracts H2 from parent and neutral tail alike.
    saturated=generate_ead("Cer",["t18:0","24:0"],adduct="Na")
    distal=generate_ead("Cer",["t18:1(8Z)","24:0"],adduct="Na")
    for formula,mz in [("C28H55NO4Na","492.4023"),("C27H53NO3Na","462.3918"),("C26H52NO2Na","433.3890")]:
        sat_hit=fragment(saturated,mz,"lcb")
        distal_hit=fragment(distal,mz,"lcb")
        assert sat_hit["formula"]==distal_hit["formula"]==formula
        near(distal_hit["exact_mz"],neutral(formula)-ELECTRON)
        near(D(sat_hit["exact_loss_mass"])-D(distal_hit["exact_loss_mass"]),neutral("H2"))
    assert fragment(distal,"492.4023","lcb")["loss_formula"]=="C14H28"
    internal=generate_ead("Cer",["t18:1(2E)","24:0"],adduct="Na")
    assert fragment(internal,"490.3867","lcb")["loss_formula"]=="C14H30"
    assert not any(f["name"].startswith("c ·") for f in internal["fragments"])


def test_literal_ether_radical_pair():
    d=generate_ead("PC",["O-16:0","18:1(9Z)"],ordered=True)
    assert d["precursor"]["formula"]=="C42H85NO7P"
    near(d["precursor"]["exact_mz"],"746.6058")
    pair=[
        (10,"C8H17","113.1330","C34H68NO7P","633.4728"),
        (8,"C10H19","139.1487","C32H66NO7P","607.4571"),
    ]
    ladder={hit["bond"]:hit for hit in d["fragments"]
            if hit["layer"]=="ladder" and hit["source_chain"]=="sn2"}
    hits=[]
    for bond,loss,loss_mass,formula,mz in pair:
        hit=ladder[bond]
        assert (hit["loss_formula"],hit["formula"],hit["radical"])==(loss,formula,True)
        near(hit["exact_mz"],mz)
        near(hit["exact_loss_mass"],loss_mass)
        near(hit["exact_mz"],neutral(formula)-ELECTRON)
        hits.append(D(hit["exact_mz"]))
    near(hits[0]-hits[1],"26.0157")

def test_ether_radical_pair_independent():
    d=generate_ead("PC",["O-16:0","18:1(9Z)"],ordered=True)
    parent=neutral("C42H85NO7P")-ELECTRON
    for loss,mass in [("C8H17","633.4728"),("C10H19","607.4571")]:
        f=fragment(d,mass,"ladder")
        near(f["exact_mz"],parent-neutral(loss))


def test_literal_h_gain_rounding():
    d=generate_ead("PC",FORWARD,ordered=True)
    formula="C34H67NO8P"
    exact=neutral(formula)-ELECTRON
    hit=fragment(d,"648.4599","triplet")
    assert hit["formula"]==formula
    near(hit["exact_mz"],exact)
    assert fragment(d,str(exact),"triplet")["formula"]==formula


def test_ether_mass_overlap_is_not_linkage_evidence():
    d=generate_ead("PC",["O-16:0","18:1(9Z)"],ordered=True)
    f=fragment(d,"549.3789","ladder")
    assert f["source_chain"]=="sn1"
    assert not any(r["layer"]=="regio" and abs(D(r["exact_mz"])-D("549.3789"))<=TOL for r in d["fragments"])
