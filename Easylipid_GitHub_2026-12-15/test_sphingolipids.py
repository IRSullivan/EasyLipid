"""Sphingolipid formula, pathway and regression tests."""
import unittest
from decimal import Decimal

from lipid_ms import calculate


class Sphingolipids(unittest.TestCase):
    def test_lcb_series(self):
        for base, formula, neutral, products in [
            ("d18:1", "C18H37NO2", "299.2824", ["300.2897", "282.2791", "264.2686", "252.2686"]),
            ("d18:0", "C18H39NO2", "301.2981", ["302.3054", "284.2948", "266.2842", "254.2842"]),
            ("t18:0", "C18H39NO3", "317.2930", ["318.3003", "300.2897", "282.2791", "270.2791", "264.2686"]),
            ("m18:1", "C18H37NO", "283.2875", ["284.2948", "266.2842"]),
        ]:
            sph = calculate("SPH", [base])
            self.assertEqual((sph["formula"], sph["neutral_mass"]), (formula, neutral))
            self.assertEqual([f["mz"] for f in sph["lcb_fragments"]], products)
            self.assertEqual(sph["source_ions"][0]["mz"], products[1])
            self.assertFalse(sph["routes"] or sph["acyl_fragments"] or sph["head_fragments"])
            for h in ("Cer", "SM"):
                self.assertEqual(calculate(h, [base, "24:1"])["lcb_fragments"], sph["lcb_fragments"])

    def test_cer_precursors_and_amide(self):
        d = calculate("Cer", ["d18:1", "16:0"])
        self.assertEqual((d["formula"], d["neutral_mass"]), ("C34H67NO3", "537.5121"))
        self.assertEqual([r["mz"] for r in d["precursors"].values()],
                         ["538.5194","560.5013","576.4753","555.5459","536.5048","582.5103","596.5259","544.5275","572.4815"])
        self.assertEqual(d["source_ions"][0]["mz"], "520.5088")
        self.assertEqual(d["routes"][0]["mz"], "536.5048")
        self.assertEqual([r["mz"] for r in d["acyl_fragments"]],
                         ["254.2489","280.2646","296.2595","298.2752","280.2646","281.2486","263.2380"])
        self.assertEqual([r["formula"] for r in d["acyl_fragments"][:3]],
                         ["C16H32NO","C18H34NO","C18H34NO2"])
        self.assertEqual(d["n_acyl"]["amide_mass"], "255.2562")
        self.assertEqual(d["n_acyl"]["ketene_mass"], "238.2297")

    def test_sm_neutral_and_routes(self):
        d = calculate("SM", ["d18:1", "16:0"])
        self.assertEqual(d["formula"], "C39H79N2O6P")
        self.assertEqual(d["neutral_mass"], "702.5676")
        self.assertEqual([r["mz"] for r in d["precursors"].values()],
                         ["703.5749","725.5568","741.5307","720.6014","701.5603","747.5658","761.5814","709.5830","737.5370","687.5446"])
        self.assertFalse(d["source_ions"])
        route, = d["routes"]
        self.assertEqual(route["mz"], "687.5446")
        self.assertEqual([x["loss_mass"] for x in route["via"]], ["60.0211", "74.0368", "49.9923"])
        for entry in route["via"]:
            start = d["precursors"][entry["precursor"]]
            self.assertEqual(Decimal(start["exact_mz"]) - Decimal(entry["exact_loss_mass"]), Decimal(route["exact_mz"]))
        self.assertEqual([r["mz"] for r in d["acyl_fragments"]],
                         ["254.2489","280.2646","296.2595","449.3150","432.2884"])
        self.assertEqual([r["mz"] for r in d["head_fragments"]],
                         ["184.0733","104.1070","86.0964","168.0431","78.9591","96.9696","666.4833","542.4908"])
        self.assertEqual([r["loss_mass"] for r in d["head_fragments"][-2:]], ["59.0735","183.0660"])

    def test_oh_and_chain_independence(self):
        for h in ("SM","Cer"):
            regular = calculate(h, ["d18:1",(16,0)])
            oh = calculate(h, ["d18:1","h16:0"])
            self.assertEqual(oh,calculate(h, ["d18:1","16:0(2OH)"]))
            self.assertEqual(Decimal(oh["exact_neutral_mass"])-Decimal(regular["exact_neutral_mass"]), Decimal("15.99491462"))
            self.assertEqual(oh["acyl_fragments"][0]["mz"], "270.2439")
            self.assertEqual([f["mz"] for f in oh["acyl_fragments"] if f.get("weak")], ["271.2279"] if h=="Cer" else [])
            self.assertFalse(any("羧酸根" in f["name"] for f in regular["acyl_fragments"]))
            for d in (oh, regular, calculate(h, ["d18:1","24:1"])):
                self.assertEqual([f["mz"] for f in d["acyl_fragments"] if f["loss_mass"]],
                                 [f["mz"] for f in regular["acyl_fragments"] if f["loss_mass"]])
                for f in d["acyl_fragments"]:
                    if f["loss_mass"]:
                        self.assertEqual(Decimal(d["routes"][0]["exact_mz"])-Decimal(f["exact_loss_mass"]), Decimal(f["exact_mz"]))

    def test_invalid(self):
        for h,chains in [("SPH",["d18:1","16:0"]),("Cer",["d18:1"]),("SM",["18:1","16:0"]),
                         ("SPH",["x18:1"]),("SPH",["m2:0"]),("Cer",["d18:1","h16:0(2OH)"]),
                         ("Cer",["d18:9","12:0"]),("SM",["t18:0","16:8"]),("PC",["d18:1","16:0"])]:
            with self.subTest(head=h, inputs=chains), self.assertRaises(ValueError):
                calculate(h,chains)
        with self.assertRaises(ValueError):
            calculate("Cer",["d18:1","16:0"],ordered=True)


if __name__ == "__main__":
    unittest.main()
