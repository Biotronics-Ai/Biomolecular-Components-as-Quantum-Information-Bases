import unittest
import numpy as np
from quantum_overlap import *
from multisite import *
from benchmark_v3 import loo_predictions
class RefinedValidationTests(unittest.TestCase):
    def test_kie_calibration(self):
        for c0 in [0,.005,.02,.05]:
            for omega in [250,500]:
                self.assertAlmostEqual(quantum_kie(303.15,303.15,729,c0,omega)/729,1,12)
        self.assertAlmostEqual(classical_kie(303.15,303.15,729)/729,1,12)
    def test_quantum_rigid_limit(self):
        self.assertTrue(np.allclose(quantum_kie(np.array([278.15,303.15]),303.15,729),729,rtol=1e-12))
        self.assertGreater(classical_kie(278.15,303.15,729),729)
    def test_overlap_independent_quadrature(self):
        for s in [0,.005,.02,.05]:
            g=fit_action(729,s)
            for q in [1,SQRT_MASS]:
                self.assertLess(abs(overlap_quadrature(q,g,s)/np.exp(log_overlap(q,g,s))-1),1e-11)
    def test_occupancy_normalization(self):
        for n in [1,2,3]:
            for x in [0,.1,.5,1]:
                states=isotope_states(n,x)
                self.assertAlmostEqual(sum(w for f,w in states),1,14)
                self.assertAlmostEqual(sum(w*f for f,w in states),x,14)
    def test_mixed_population_calibration(self):
        T=298.15
        for n in [1,2]:
            dh,dd,dh2,dd2=split_constraints(T,n,.1,.0017,.0016,.0012)
            for actual,expected in [(mixed_population(T,n,.1,dh,dd),.0017),(mixed_population(T,n,1,dh,dd),.0016),(mixed_population(T,n,.1,dh2,dd2),.0012)]:
                self.assertAlmostEqual(actual,expected,12)
    def test_equal_rate_calibration(self):
        args=(298.15,.1,2800,909,6400,.0017,.0016,.0012)
        for model in [q_transfer,c_transfer]:
            pred,p,par=model(*args,n=2,exponent=.5)
            for name,value in [('k_CGC_H_rich',2800),('k_CGC_D',909),('k_GGC_H_rich',6400)]:
                self.assertAlmostEqual(par[name]/value,1,8)
            self.assertGreater(pred,0)
    def test_loo_excludes_target(self):
        T=np.array([278.,283.,288.,293.,298.,303.]);H=np.arange(1,7.)*.01;D=H/600
        p=loo_predictions(T,H,D);D[2]*=100
        changed=loo_predictions(T,H,D)
        for m in p:self.assertAlmostEqual(p[m][2],changed[m][2],13)
    def test_arrhenius_anchor(self):
        self.assertAlmostEqual(arrhenius_H(303.15,303.15,.021,9.9),.021,14)
if __name__=='__main__':unittest.main()
