"""运行 python -B -m unittest -v test_lipid_ms 即可执行，无第三方依赖。"""

import json
import subprocess
import sys
import unittest
from decimal import Decimal, localcontext
from pathlib import Path

from lipid_ms import _format, calculate


class TestLipidMS(unittest.TestCase):
    def test_pc_and_all_adducts(self):
        pc = calculate("PC", ["16:0", "18:1"])
        self.assertEqual(pc["name"], "PC 16:0_18:1")
        self.assertEqual((pc["formula"], pc["neutral_mass"]), ("C42H82NO8P", "759.5778"))
        self.assertEqual({k: v["mz"] for k, v in pc["precursors"].items()}, {
            "H": "760.5851", "Na": "782.5670", "K": "798.5410", "NH4": "777.6116",
            "-H": "758.5705", "HCOO": "804.5760", "CH3COO": "818.5917",
            "Li": "766.5933", "Cl": "794.5472", "-CH3": "744.5549",
        })
        route, = pc["routes"]
        self.assertEqual((route["id"], route["label"]), ("demethylated", "[M-CH3]-"))
        self.assertEqual((route["formula"], route["mz"]), ("C41H79NO8P", "744.5549"))
        self.assertEqual(route["exact_mz"], "744.55487891")
        self.assertEqual([v["loss_mass"] for v in route["via"]], ["60.0211", "74.0368", "49.9923"])
        for v in route["via"]:
            precursor = pc["precursors"][v["precursor"]]
            self.assertEqual(Decimal(precursor["exact_mz"]) - Decimal(v["exact_loss_mass"]),
                             Decimal(route["exact_mz"]))
        self.assertEqual(json.loads(json.dumps(pc)), pc)

    def test_pc_fragments_no_intermediate_rounding(self):
        chains = calculate("PC", [(16, 0), (18, 1)])["acyl_fragments"]
        fields = ("acyl_label", "rcoo_mz", "fa_mass", "ketene_mass", "nl_fa_mz", "nl_ketene_mz")
        # 744.55487891 - 256.24023020 = 488.31464871. 先舍入再相减会错得 488.3147。
        self.assertEqual([tuple(a[k] for k in fields) for a in chains], [
            ("16:0", "255.2330", "256.2402", "238.2297", "488.3146", "506.3252"),
            ("18:1", "281.2486", "282.2559", "264.2453", "462.2990", "480.3096"),
        ])
        self.assertEqual(chains[0]["rcoo_formula"], "C16H31O2")
        self.assertEqual(chains[1]["fa_formula"], "C18H34O2")
        self.assertEqual(chains[1]["ketene_formula"], "C18H32O")

    def test_direct_and_lyso_paths(self):
        for head in ("PA", "PE", "PG", "PI"):
            for chains in (["18:1"], ["16:0", "18:1"]):
                with self.subTest(head=head, chains=chains):
                    result = calculate(head, chains)
                    self.assertEqual(len(result["routes"]), 1)
                    self.assertEqual(result["routes"][0]["id"], "direct")
                    self.assertEqual(result["routes"][0]["mz"], result["precursors"]["-H"]["mz"])
        lpe = calculate("LPE", ["18:1"])
        self.assertEqual(lpe, calculate("pe", [[18, 1]]))
        self.assertEqual(lpe["precursors"]["-H"]["mz"], "478.2939")
        chain, = lpe["acyl_fragments"]
        self.assertEqual((chain["nl_fa_mz"], chain["nl_ketene_mz"]), ("196.0380", "214.0486"))
        self.assertIn("弱", chain["ketene_note"])
        self.assertIn(chain["nl_fa_mz"], [x["mz"] for x in lpe["head_fragments"]])
        lpc = calculate("LPC", ["18:1"])
        self.assertEqual(lpc["routes"][0]["id"], "demethylated")
        self.assertEqual(lpc["acyl_fragments"][0]["nl_fa_mz"], "224.0693")

    def test_ps_and_lps_two_routes(self):
        for chains in (["18:1"], ["16:0", "18:1"]):
            ps, pa = (calculate(h, chains) for h in ("PS", "PA"))
            self.assertEqual([r["id"] for r in ps["routes"]], ["serine", "direct"])
            self.assertEqual(ps["routes"][0]["mz"], pa["precursors"]["-H"]["mz"])
            self.assertEqual(ps["routes"][1]["mz"], ps["precursors"]["-H"]["mz"])
            for a, b in zip(ps["acyl_fragments"], pa["acyl_fragments"]):
                main, secondary = a["losses"]
                self.assertEqual((main["route"], secondary["route"]), ("serine", "direct"))
                for key in ("nl_fa_mz", "nl_ketene_mz"):
                    self.assertEqual(a[key], main[key])
                    self.assertEqual(a[key], b[key])
                    self.assertNotEqual(a[key], secondary[key])
        direct = ps["acyl_fragments"][0]["losses"][1]
        self.assertEqual((direct["nl_fa_mz"], direct["nl_ketene_mz"]), ("504.2732", "522.2837"))

    def test_pufa_thresholds(self):
        for chain, rcoo, decarboxylated in [
            ("20:4", "303.2330", "259.2431"), ("22:6", "327.2330", "283.2431"),
        ]:
            a, = calculate("PI", [chain])["acyl_fragments"]
            self.assertEqual((a["rcoo_mz"], a["co2_loss_mz"]), (rcoo, decarboxylated))
        for a in calculate("PE", ["19:4", "20:3"])["acyl_fragments"]:
            self.assertIsNone(a["co2_loss_mz"])
            self.assertIsNone(a["co2_loss_formula"])

    def test_all_head_formulas_and_identical_chains(self):
        for head, formula in {
            "PA": "C35H69O8P", "PC": "C40H80NO8P", "PE": "C37H74NO8P",
            "PS": "C38H74NO10P", "PG": "C38H75O10P", "PI": "C41H79O13P",
        }.items():
            with self.subTest(head=head):
                result = calculate(head, ["16:0", "16:0"])
                self.assertEqual(result["formula"], formula)
                self.assertEqual(len(result["precursors"]), 10 if head == "PC" else 9)
                first, second = result["acyl_fragments"]
                self.assertEqual(first, second)
                self.assertIsNot(first, second)

    def test_fixed_and_dynamic_head_fragments(self):
        pc = calculate("PC", ["16:0", "18:1"])
        ions = {(f["formula"], f["z"]): f["mz"] for f in pc["head_fragments"]}
        self.assertEqual(ions["C7H15NO5P", +1], "224.0682")
        self.assertEqual(ions["C7H15NO5P", -1], "224.0693")
        self.assertEqual(ions["C4H11NO4P", -1], "168.0431")
        self.assertEqual(ions["C2H5O4PNa", +1], "146.9818")
        for head, expected in {
            "PA": {"H": "97.9769"}, "PC": {"Na": "59.0735"}, "PE": {"H": "141.0191"},
            "PS": {"H": "185.0089", "-H": "87.0320"}, "PG": {"H": "172.0137", "NH4": "189.0402"},
            "PI": {"H": "260.0297", "NH4": "277.0563"},
        }.items():
            with self.subTest(head=head):
                result = calculate(head, ["16:0", "18:1"])
                losses = [f for f in result["head_fragments"] if f["loss_mass"]]
                self.assertEqual({f["precursor"]: f["loss_mass"] for f in losses}, expected)
                for f in losses:
                    target = {"Na": "723.4935", "-H": "673.4814"}.get(f["precursor"], "577.5190")
                    self.assertEqual(f["mz"], target)

    def test_order_and_notes(self):
        self.assertIsNone(calculate("PS", ["16:0", "18:1"])["sn_note"])
        self.assertIn("重合", calculate("PE", ["16:0", "16:0"], ordered=True)["sn_note"])
        self.assertIsNone(calculate("PC", ["16:0"], ordered=True)["sn_note"])
        for head, position in (("PS", "sn-1"), ("PC", "sn-2")):
            result = calculate(head, ["18:1", "16:0"], ordered=True)
            self.assertEqual(result["name"], head + " 18:1/16:0")
            self.assertIn(position, result["sn_note"])

    def test_invalid_inputs_and_boundary(self):
        for head, chains in [
            ("PC", []), ("PC", ["16:0"] * 3), ("LPE", ["16:0"] * 2), ("SM", ["16:0"]),
            ("PC", ["1:0"]), ("PC", ["17:8"]), ("PC", ["18:9"]), ("PC", ["18:-1"]),
            ("PC", ["16.0:0"]), ("PC", ["16:0x"]), ("PC", [(18, True)]), ("PA", [(2, -1)]),
        ]:
            with self.subTest(head=head, chains=chains), self.assertRaises(ValueError):
                calculate(head, chains)
        self.assertEqual(calculate("PE", ["2:0", "17:7"])["name"], "PE 2:0_17:7")

    def test_decimal_context_and_rounding(self):
        self.assertEqual(_format(Decimal("100.00005")), "100.0001")
        with localcontext() as ctx:
            ctx.prec = 5
            self.assertEqual(calculate("PC", ["16:0", "18:1"])["neutral_mass"], "759.5778")

    def test_cli(self):
        cmd = [sys.executable, "-B", str(Path(__file__).with_name("lipid_ms.py"))]
        output = subprocess.check_output(cmd + ["PS", "16:0", "20:4", "--ordered"])
        self.assertEqual(json.loads(output), calculate("PS", ["16:0", "20:4"], ordered=True))
        invalid = subprocess.run(cmd + ["PC", "16:8"], capture_output=True)
        self.assertEqual(invalid.returncode, 2)
        self.assertNotIn(b"Traceback", invalid.stderr)


if __name__ == "__main__":
    unittest.main()
