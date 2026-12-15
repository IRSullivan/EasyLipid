"""Export current fixture runs and a mass-error ledger."""
import argparse
import csv
from decimal import Decimal as D
import json
from pathlib import Path
import sys

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))

from ead import generate_ead
from lipid_ms import calculate
from mzml_local import analyze_file,write_features
from test_e2e_mzml import TARGETS
from test_gold_standard import ADDUCTS, ELECTRON, FORWARD, LADDER, MASS, OFFSETS, TOL,neutral


def collect():
    ledger=[]

    def row(group,case,expect,actual,source):
        err=D(actual)-D(expect) if actual is not None else None
        ledger.append(dict(group=group,case=case,reference=str(expect),application=actual,
                           delta_da=str(err) if err is not None else None,
                           delta_ppm=str((err/abs(D(expect))*D("1e6")).quantize(D(".0001")))
                           if err is not None and D(expect) else None,
                           source=source,status="PASS" if err is not None and abs(err)<=TOL else "FAIL"))

    def named(result,group,case,expected,layer=None):
        rows=[v for v in result["fragments"] if layer is None or v["layer"]==layer]
        best=min(rows,key=lambda f:abs(D(f["exact_mz"])-D(expected)),default=None)
        actual=best["exact_mz"] if best else None
        row(group,case,expected,actual,"Reference table")

    for key,value in OFFSETS.items():
        row("A","Ion offset "+key,value,calculate("PC",["16:0","18:2"])["precursors"][key]["exact_offset"],"User table A")
    for sequence in MASS:
        head,chains,formula,mass,ions=sequence
        d=calculate(head,chains,ordered=head in ("PC","PE"))
        name=d["name"]
        row("B",name+" neutral",mass,d["exact_neutral_mass"],"User table B / NIST formula")
        for key,delta in ADDUCTS.items():
            z=-1 if key in ("-H","HCOO","CH3COO") else 1
            exposure=neutral(formula)+(-1 if key=="-H" else 1)*neutral(delta)-z*ELECTRON
            row("B",name+" "+key,exposure,d["precursors"][key]["exact_mz"],"NIST independent formula")
        for key,expected in zip(("H","Na","HCOO"),ions):
            row("B",name+" "+key,expected,d["precursors"][key]["exact_mz"],"User table B")
    forward=generate_ead("PC",FORWARD,ordered=True)
    reverse=generate_ead("PC",FORWARD[::-1],ordered=True)
    for d,regio in [(forward,"489.3214"),(reverse,"465.3214")]:
        for peak in ["184.0733","224.1046","226.0839",regio]:
            named(d,"EAD",d["name"]+" "+peak,peak)
    for k,(loss,mz) in LADDER.items():
        f=next(a for a in forward["fragments"] if a["layer"]=="ladder" and a["bond"]==k)
        row("C","PC sn2 ladder bond "+str(k),mz,f["exact_mz"],"User table C")
        row("C","PC sn2 neutral "+loss,neutral(loss),f["exact_loss_mass"],"NIST independent formula")
    for mz in ["686.4756","688.4912","646.4442"]:
        named(forward,"C","Allylic "+mz,mz,"triplet")
    named(forward,"C","Allylic H gain","648.4599","triplet")
    row("C","Allylic H gain ionic formula",neutral("C34H67NO8P")-ELECTRON,
        next(f["exact_mz"] for f in forward["fragments"] if f["formula"]=="C34H67NO8P"),"NIST independent formula")
    for head,chains,adduct,peaks in [
        ("SM",["d18:1","16:0"],"H",["184.0733","225.0999","264.2686","464.3374"]),
        ("Cer",["d18:1","12:0"],"Na",["265.2012","264.2686"]),
        ("PC",["P-16:0","18:0"],"H",["493.3527","549.3789"]),
        ("PC",["O-16:0","18:1(9Z)"],"H",["491.3370"]),
    ]:
        d=generate_ead(head,chains,adduct=adduct)
        for mz in peaks:
            named(d,"EAD",d["name"]+" "+mz,mz)
    d=generate_ead("Cer",["t18:0","24:0"],adduct="Na")
    cer_products=[
        ("492.4023","C28H55NO4Na"),("493.4102","C28H56NO4Na"),
        ("462.3918","C27H53NO3Na"),("463.3996","C27H54NO3Na"),("433.3890","C26H52NO2Na"),
        ("280.2635","C18H34NO"),("322.2717","C18H37NO2Na"),("389.3628","C24H48NONa"),
    ]
    for expected,formula in cer_products:
        frag=next(f for f in d["fragments"] if f["formula"]==formula)
        row("EAD","t18:0 "+formula,expected,frag["exact_mz"],"Revised Cer reference")
        row("EAD","t18:0 ionic formula "+formula,neutral(formula)-ELECTRON,frag["exact_mz"],"NIST independent formula")
    d=generate_ead("PC",["O-16:0","18:1(9Z)"])
    for k,mz in [(10,"633.4728"),(8,"607.4571")]:
        frag=next(f for f in d["fragments"] if f.get("source_chain")=="sn2" and f.get("bond")==k and f["layer"]=="ladder")
        row("EAD","O- radical bond "+str(k),mz,frag["exact_mz"],"Revised reference table")
        row("EAD","O- radical formula bond "+str(k),neutral(frag["formula"])-ELECTRON,frag["exact_mz"],"NIST independent formula")
    return ledger


def main():
    p=argparse.ArgumentParser()
    p.add_argument("output",type=Path)
    args=p.parse_args()
    args.output.mkdir(parents=True,exist_ok=True)
    records=collect()
    with (args.output/"mass-ledger.csv").open("w",encoding="utf-8-sig",newline="") as file:
        writer=csv.DictWriter(file,fieldnames=list(records[0]))
        writer.writeheader();writer.writerows(records)
    (args.output/"mass-ledger.json").write_text(json.dumps(records,indent=2,ensure_ascii=False),encoding="utf-8")
    for key,file in [("supplied","benchmark_ead_hcd.mzML"),("extended","benchmark_audit_extended.mzML")]:
        data=analyze_file(ROOT/"tests"/file,TARGETS,include_catalog=True,ms1_ppm=10,ms2_ppm=20)
        (args.output/(key+".json")).write_text(json.dumps(data,ensure_ascii=False,allow_nan=False),encoding="utf-8")
        write_features(data,args.output/(key+".csv"))
    for record in records:
        assert record["status"]=="PASS",record
    passing=[abs(D(r["delta_da"])) for r in records if r["status"]=="PASS"]
    print(len(records),"mass comparisons;",len(passing),"PASS;",str(max(passing)),"Da max absolute error for PASS")


if __name__=="__main__":
    main()
