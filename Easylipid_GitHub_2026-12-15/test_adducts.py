"""Linkage, adduct and MS² routing regression tests."""
import unittest
from decimal import Decimal as D
from lipid_ms import calculate, _parse, _mass, _formula, _combine


def route(result, key, kind):
    return [r for r in result["ms2_by_precursor"][key] if r["kind"] == kind]


class AdductTests(unittest.TestCase):
    def test_bonds_and_naming(self):
        normal = calculate("PE", ["18:0", "20:4"])
        alkyl = calculate("PE", ["O-18:0", "20:4"])
        vinyl = calculate("PE", ["P-18:0", "20:4"])
        self.assertEqual(alkyl, calculate("PE", [(18, 0), "20:4"], bond="ether"))
        self.assertEqual(vinyl["formula"], "C43H78NO7P")
        self.assertEqual(vinyl["name"], "PE P-18:0/20:4")
        self.assertEqual(alkyl["formula"], "C43H80NO7P")
        self.assertEqual(D(normal["exact_neutral_mass"])-D(alkyl["exact_neutral_mass"]), D("13.97926456"))
        self.assertEqual(D(normal["exact_neutral_mass"])-D(vinyl["exact_neutral_mass"]), D("15.99491462"))
        for a in (alkyl,vinyl):
            self.assertEqual([x["acyl_label"] for x in a["acyl_fragments"]], ["20:4"])
            self.assertEqual([x["chain"] for x in route(a, "H", "acylium")], ["20:4"])
            for group in a["ms2_by_precursor"].values():
                for row in group:
                    if row["position"] == "sn-1":
                        self.assertIn(row["kind"], ["ether","vinyl_ether"])
        self.assertEqual(route(alkyl,"H","ether")[0]["formula"], "C18H37")
        self.assertEqual(route(vinyl,"H","vinyl_ether")[0]["loss_formula"], "C20H43NO2")
        self.assertEqual(route(calculate("PA",["P-18:0"]),"H","vinyl_ether")[0]["loss_formula"], "C18H36O")
        for h in ("PA","PC","PE","PS","PI","PG"):
            for prefix in ("O-", "P-"):
                d=calculate("L"+h,[prefix+"18:0"])
                self.assertFalse(d["acyl_fragments"])
                self.assertFalse(route(d,"H","acylium"))
                self.assertFalse(route(d,"HCOO","rcoo"))

    def test_input(self):
        for h,a,kw in [("PC",["16:0","P-18:1"],{}),("SM",["d18:1","16:0"],{"bond":"ether"}),
                       ("PC",["P-18:0"],{"bond":"ether"}),("PI",["18:0"],{"precursor":"-CH3"}),
                       ("PE",["O-18:9"],{}),("PC",["18:0"],{"bond":"unknown"})]:
            with self.assertRaises(ValueError):
                calculate(h,a,**kw)

    def test_nonmetals(self):
        gp = calculate("PC",["16:0","18:1"])
        for key in ("H","NH4"):
            self.assertEqual(route(gp,key,"acylium")[0]["mz"],"239.2369")
            for head in ("SM","Cer"):
                d=calculate(head,["d18:2","16:0"])
                self.assertEqual([r["mz"] for r in d["lcb_fragments"][:3]],["298.2741","280.2635","262.2529"])
                self.assertEqual(route(d,key,"amide")[0]["mz"],"256.2635")
                self.assertEqual(route(d,key,"vinyl_amide")[0]["mz"],"282.2791")

    def test_alkali_metal(self):
        pe = calculate("PE", ["16:0","18:1"])
        self.assertEqual(pe["precursors"]["Li"]["offset"],"7.0155")
        self.assertEqual(pe["precursors"]["Cl"]["offset"],"34.9694")
        self.assertEqual(route(pe,"Na","metal_head")[0]["mz"], "164.0083")
        for metal in ["Li","K","Na"]:
            self.assertFalse(route(pe,metal,"acylium"))
            self.assertEqual(route(pe,metal,"metal_head")[0]["formula"], "C2H8NO4P"+metal)
            combined=[r for r in route(pe,metal,"loss") if r["chain"]]
            self.assertEqual(len(combined),4)
            self.assertTrue(all(metal in r["loss_formula"] and metal not in r["formula"] for r in combined))
        sm=calculate("SM",["d18:1","16:0"])
        sodium=route(sm,"Na","loss")
        self.assertEqual(D(sodium[-2]["exact_mz"])-D(sodium[-1]["exact_mz"]),D("30.01056468"))

    def test_choline(self):
        for h,chains in [("PC",["16:0","18:1"]),("LPC",["18:1"]),("SM",["d18:1","16:0"])]:
            d=calculate(h,chains)
            self.assertEqual(d["precursors"]["-CH3"]["exact_mz"],d["routes"][0]["exact_mz"])
            self.assertFalse(route(d,"-CH3","intermediate"))
            for key in ("HCOO","CH3COO","Cl"):
                self.assertEqual(route(d,key,"intermediate")[0]["exact_mz"],d["routes"][0]["exact_mz"])
                self.assertEqual([r["exact_mz"] for r in d["ms2_by_precursor"][key][1:]],
                                 [r["exact_mz"] for r in d["ms2_by_precursor"]["-CH3"]])
            self.assertEqual([r["loss_mass"] for r in route(d,"-CH3","choline")],["60.0813","86.0970"])
            self.assertEqual(len(route(d,"-CH3","choline_fa")),4 if h=="PC" else 2)
        d=calculate("PC",["16:0","18:1"],precursor="[M-CH3]-")
        self.assertEqual(list(d["ms2_by_precursor"]),["-CH3"])
        self.assertEqual(route(d,"-CH3","loss")[0]["mz"],"488.3146")

    def test_dehydration(self):
        for h,targets in [("PI",["315.0487","297.0381","279.0275"]),("PG",["227.0326","209.0220","191.0115"])]:
            out=calculate(h,["16:0","18:1"])
            self.assertTrue(set(targets).issubset({r["mz"] for r in route(out,"-H","head")}))

    def test_all_step_masses(self):
        inputs=[(h,chains) for h in ("PC","PE","PA","PS","PI","PG")
                for chains in (["16:0","18:1"],["P-18:0","20:4"],["O-18:1"],["2:0"])]
        inputs += [("SM",["d18:2","16:0"]),("Cer",["t18:0","h16:0"]),("SPH",["d18:2"])]
        for h,chains in inputs:
            d=calculate(h,chains)
            for k,group in d["ms2_by_precursor"].items():
                for r in group:
                    self.assertEqual(r["precursor"],k)
                    self.assertEqual(_mass(_parse(r["formula"]),r["z"]),D(r["exact_mz"]))
                    if r["loss_formula"]:
                        self.assertEqual(D(r["exact_start_mz"])-D(r["exact_loss_mass"]),D(r["exact_mz"]))
                        self.assertEqual(D(r["exact_loss_mass"]),_mass(_parse(r["loss_formula"])))


if __name__ == "__main__":
    unittest.main()
