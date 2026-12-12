import unittest
from decimal import Decimal as D
from ead import generate_ead as ead, parse_spectrum, match_spectrum

class EadTests(unittest.TestCase):
    def test_pc_sm_and_sodium(self):
        pc = ead("PC", ["16:0","18:2(9Z,12Z)"])
        self.assertEqual(pc["precursor"]["mz"], "758.5694")
        self.assertEqual([f["mz"] for f in pc["fragments"][:4]], ["184.0733","224.1046","226.0839","489.3214"])
        self.assertTrue(pc["fragments"][3]["radical"])
        self.assertEqual([h["chains"][1]["label"] for h in pc["hypotheses"]], ["18:2","16:0"])
        na = ead("PC", ["16:0","18:2"],adduct="Na",ordered=True)
        self.assertEqual([f["loss_formula"] for f in na["fragments"] if f["layer"]=="regio"],["C17H33O2","C16H32O2","C16H30O"])
        self.assertEqual([f["mz"] for f in ead("SM",["d18:1","16:0"])["fragments"][:2]],["184.0733","225.0999"])
        for head in ["PE","PS","PI","PG"]:
            self.assertTrue(any(f["layer"]=="headgroup" for f in ead(head,["16:0","18:1"],adduct="Na")["fragments"]))

    def test_lyso_and_ether(self):
        lx=ead("LPC",["18:0"])
        lyr=[f for f in lx["fragments"] if f["layer"]=="regio"]
        self.assertEqual([(f["hypothesis"],f["loss_mass"]) for f in lyr],[("sn1","284.2715"),("sn2","31.0184")])
        self.assertEqual(len(ead("LPC",["18:0"],sn_position=1)["hypotheses"]),1)
        p=ead("PE",["P-18:0","20:4"],adduct="Na")
        self.assertTrue(any(f.get("weight")==3 and f["layer"]=="regio" for f in p["fragments"]))
        self.assertFalse(any(f["name"].startswith("O–(C=O)") for f in p["fragments"]))

    def test_sphingolipids(self):
        d=ead("Cer",["d18:1","12:0"],adduct="Na")
        self.assertEqual((d["precursor"]["mz"],d["fragments"][0]["mz"]),("504.4387","265.2012"))
        t=ead("Cer",["t18:1","24:0"],adduct="Na")
        alpha=ead("Cer",["d18:1","24:0(2OH)"],adduct="Na")
        self.assertEqual(t["formula"],alpha["formula"])
        self.assertEqual([f["loss_mass"] for f in t["fragments"]],["198.2348","197.2269","228.2453","257.2481"])
        self.assertEqual(alpha["fragments"][-1]["source_chain"],"NAcyl")
        for h,delta in [("HexCer",D("162.05282340")),("LacCer",D("324.10564680"))]:
            g=ead(h,["d18:1","12:0"],adduct="Na")
            self.assertEqual(D(g["fragments"][0]["exact_mz"])-D(d["fragments"][0]["exact_mz"]),delta)

    def test_ladder(self):
        d=ead("PC",["16:0","18:1(n-9Z)"],ordered=True)
        chain=d["hypotheses"][0]["chains"][1]
        self.assertEqual((chain["db_positions"],chain["db_omega"],chain["db_geometries"]),([9],[9],["Z"]))
        self.assertEqual([f["bond"] for f in d["forbidden"]],[9])
        frags={f["bond"]:f for f in d["fragments"] if f["layer"]=="ladder"}
        self.assertEqual(D(frags[10]["exact_mz"])-D(frags[8]["exact_mz"]),D("26.01565006"))
        self.assertEqual(D(frags[11]["exact_mz"])-D(frags[10]["exact_mz"]),D("14.01565006"))
        self.assertTrue(all(f["radical"] for f in frags.values()))
        self.assertFalse(ead("PC",["16:0","18:2"])["triplets"])
        for invalid in ["18:2(9Z)","18:1(18Z)","18:2(9Z,9E)"]:
            with self.assertRaises(ValueError):
                ead("PC",["16:0",invalid])

    def test_geometry(self):
        d=ead("PC",["16:0","18:1(9Z)"],ordered=True)
        t=next(x for x in d["triplets"] if x["methyl_side"])
        f={x["id"]:x for x in d["fragments"]}
        radical,h_loss,h_gain=[f[t[k]] for k in ("radical_id","h_loss_id","h_gain_id")]
        self.assertEqual(D(radical["exact_mz"])-D(h_loss["exact_mz"]),D("1.00782503"))
        self.assertEqual(D(h_gain["exact_mz"])-D(radical["exact_mz"]),D("1.00782503"))
        self.assertTrue(radical["radical"])
        self.assertFalse(h_loss["radical"] or h_gain["radical"])
        for a,b,klass in [(120,80,"E"),(50,150,"Z"),(100,100,"indeterminate"),(105,95,"indeterminate"),(90,110,"indeterminate")]:
            peaks=parse_spectrum(f'm/z,intensity\n{h_loss["mz"]},{a}\n{radical["mz"]},{b}')
            self.assertEqual(match_spectrum(d,peaks,energy=10)["geometry"][0]["classification"],klass)
            self.assertEqual(match_spectrum(d,peaks,energy=18)["geometry"][0]["classification"],"energy_outside_range")
        self.assertEqual(match_spectrum(d,peaks[:1],energy=10)["geometry"][0]["classification"],"missing")
        self.assertEqual(match_spectrum(d,peaks,energy=10,min_intensity=101)["geometry"][0]["classification"],"missing")


if __name__ == "__main__":
    unittest.main()
