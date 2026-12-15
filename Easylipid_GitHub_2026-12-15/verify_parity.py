"""Optional full JSON cross-check of the JS and Python implementations. Needs Node.js."""
import itertools
import json
from pathlib import Path
import subprocess

from lipid_ms import calculate, calculate_ead

CASES = [
    ["O-16:0"], ["P-18:0"], ["O-16:0", "18:1"], ["P-18:0", "20:4"], ["2:0"], ["18:1"], ["19:4"], ["20:3"], ["20:4"], ["22:6"],
    ["16:0", "18:1"], ["16:0", "16:0"], ["20:4", "22:6"], ["17:7", "24:1"],
]
ROOT = Path(__file__).resolve().parent
JS = """
const {calculate} = require('./engine.js')(require('./rules.json'));
const cases = JSON.parse(require('fs').readFileSync(0,'utf8'));
const results = cases.map(([head,chains,ordered])=>calculate(head,chains,ordered));
process.stdout.write(JSON.stringify(results));
"""


def verify():
    cases = list(itertools.product(["PA", "PC", "PE", "PG", "PI", "PS"], CASES, [True, False]))
    bases = ["m18:1", "d18:1", "d18:0", "d18:2", "t18:0", "d20:1", "t20:2"]
    cases.extend(("SPH", [base], False) for base in bases)
    cases.extend((head, [base, acyl], False) for head, base, acyl in itertools.product(
        ["Cer", "SM"], bases, ["16:0", "24:1", "20:4", "h16:0", "24:0(2OH)"]))
    raw = subprocess.check_output(
        ["node", "-e", JS], input=json.dumps(cases).encode("utf-8"), cwd=ROOT
    )
    outputs = json.loads(raw)
    if len(outputs) != len(cases):
        raise AssertionError("Unexpected result count")
    for (head, chains, ordered), actual in zip(cases, outputs):
        expected = calculate(head, chains, ordered=ordered)
        if actual != expected:
            raise AssertionError((head, chains, ordered, expected, actual))
    print(f"{len(cases)} complete JSON comparisons passed")


def verify_ead():
    cases = [
        ("PC", ["16:0","18:2(9Z,12Z)"], False, None),
        ("PC", ["18:1(9Z)","20:1(11Z)"], True, None),
        ("LPC", ["18:0"], False, 2),
        ("LPC", ["18:1(n-9E)"], False, None),
        ("PE", ["P-18:0","20:4(5Z,8Z,11Z,14Z)"], False, None),
        ("PA", ["O-18:0","20:4"], False, None),
        ("Cer", ["t18:0","24:0"], False, None),
        ("Cer", ["t18:1","24:0"], False, None),
        ("Cer", ["t18:1(8Z)","20:1(11Z)"], False, None),
        ("Cer", ["t18:1(2E)","24:0"], False, None),
        ("Cer", ["t20:0","h16:0"], False, None),
        ("Cer", ["d18:1(4E)","24:0(2OH)"], False, None),
        ("SM", ["d18:2(4E,8Z)","24:1(15Z)"], False, None),
        ("SPH", ["m18:1"], False, None),
        ("HexCer", ["d18:1(4E)","16:0"], False, None),
        ("LacCer", ["t18:0","24:0"], False, None),
    ]
    for head in ("PC","PE","PS","PG","PI","PA"):
        cases.append((head, ["16:0","18:1"], True, None))
    inputs = [(h,cs,dict(adduct=a,ordered=o,sn_position=sn)) for h,cs,o,sn in cases for a in ("H","Na")]
    script = """
const rules=require('./rules.json');
const ead=require('./ead.js')(rules,require('./engine.js')(rules));
const cases=JSON.parse(require('fs').readFileSync(0,'utf8'));
process.stdout.write(JSON.stringify(cases.map(([h,cs,opts])=>ead.generate(h,cs,opts))));
"""
    raw=subprocess.check_output(["node","-e",script], input=json.dumps(inputs).encode(), cwd=ROOT)
    actual=json.loads(raw)
    assert len(actual)==len(inputs)
    for (head,chains,options), result in zip(inputs,actual):
        expected=calculate_ead(head,chains,**options)
        if expected!=result:
            unequal=[k for k in expected if expected[k]!=result.get(k)]
            raise AssertionError((head,chains,options,unequal))
    print(f"{len(actual)} complete EAD JSON comparisons passed")


if __name__ == "__main__":
    verify()
    verify_ead()
