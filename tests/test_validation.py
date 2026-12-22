import unittest,tempfile,sys
from pathlib import Path
from unittest.mock import patch
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import validate as v

class PhysicalChecks(unittest.TestCase):
    def test_yield(self):
        self.assertAlmostEqual(v.radiative_gain(.2,1),.2)
        self.assertAlmostEqual(v.radiative_gain(.2,2),1/3)
        self.assertGreater(v.radiative_gain(.2,2),.2)

    def test_wkb(self):
        c,h=v.transmission(.35,.7,v.M_H,298.15)
        _,d=v.transmission(.35,.7,v.M_D,298.15)
        self.assertTrue(0<c<=d<=h<=1)
        self.assertGreater(v.transmission(.35,.5,v.M_H,298.15)[1],h)
        self.assertAlmostEqual(v.mixture_rate(v.fit_height(.7,298.15,.1,2800),.7,298.15,.1),2800,places=4)

    def test_cgc_fit(self):
        T=298.15; V,w=v.fit_dna_calibration(2800,909,T,.1)
        self.assertAlmostEqual(v.mixture_rate(V,w,T,.1),2800,places=4)
        self.assertAlmostEqual(v.wkb_rate(V,w,v.M_D,T),909,places=4)

    def test_inventory_endpoints(self):
        for m in [1,2,3,4,"infinity"]:
            self.assertAlmostEqual(v.inventory(0,.125,m),1)
            self.assertAlmostEqual(v.inventory(1,.125,m),.125)
            self.assertTrue(.125<v.inventory(.5,.125,m)<1)

    def test_no_target_leakage(self):
        # Deliberately modify withheld observed outcomes; predictions for those
        # outcomes must remain unchanged. Ribosome D endpoint is calibration
        # for the separate inventory experiment; do not compare its predictions.
        import contextlib,io
        original=v.read
        def modified(name):
            rows=original(name)
            for r in rows:
                if name=="optical.csv" and r["wavelength_nm"]=="295" and r["sample"]=="MT":r["yield_fraction"]="0.24"
                elif name=="dna.csv" and r["context"]=="GGC" and r["d2o_fraction"]=="1.0":
                    r["k_ex_s_inv"]="2500"; r["p_excited_fraction"]="0.002"
                elif name=="ribosome.csv" and r["d2o_fraction"]=="1.0":
                    r["absolute_rate_s_inv"]="0.18"; r["normalized_rate"]="0.225"
            return rows
        with tempfile.TemporaryDirectory() as t, contextlib.redirect_stdout(io.StringIO()),patch.object(v,"plot"):
            r1,_=v.run(Path(t)/"a")
            with patch.object(v,"read",side_effect=modified):
                r2,_=v.run(Path(t)/"b")
        for a,b in zip(r1,r2):
            if a["domain"]!="ribosome_inventory" and a["role"].startswith("heldout"):
                self.assertAlmostEqual(a["predicted"],b["predicted"],places=10)

if __name__=="__main__":unittest.main()
