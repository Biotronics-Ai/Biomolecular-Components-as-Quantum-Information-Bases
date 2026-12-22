import unittest
import numpy as np
from physical_v6 import *
from benchmark_v6 import summarize,row

class TestV6(unittest.TestCase):
    def test_overlap_zero(self):
        self.assertTrue(np.allclose(harmonic_overlap(0.,8),np.eye(8)))
    def test_overlap_complete(self):
        self.assertAlmostEqual(float(harmonic_overlap(1.3,40)[0].sum()),1.,places=12)
    def test_pcet_convergence(self):
        a=pcet_ratio(298.15,.7,400.,n=12,order=64)
        b=pcet_ratio(298.15,.7,400.,n=24,order=96)
        self.assertLess(abs(a/b-1),1e-7)
    def test_classical_gap_mass_independence(self):
        a=pcet_kernel(298.15,.7,400.,1.,quantum=False)
        b=pcet_kernel(298.15,.7,400.,MASS,quantum=False)
        self.assertEqual(a,b)
    def test_fit_training(self):
        r=calibrate_pcet(283.15,66.,400.,n=12,order=40)
        self.assertAlmostEqual(pcet_ratio(283.15,r,400.,n=12,order=40),66.,places=6)
    def test_dna_stationarity(self):
        p,K=dna_network(298.15,[0,3.67,3.24],[21.01,21.02,7.06],scale=1e12)
        np.testing.assert_allclose(p@K,0,atol=1e-8)
        np.testing.assert_allclose(p[:,None]*K,(p[:,None]*K).T,rtol=1e-12)
        self.assertGreater(projected_exchange(p,K),0)
    def test_dna_holdout_absence(self):
        # Transfer function accepts H-rich observations only; no D targets.
        a=dna_transfer(298.15,2800,.0017,.1,np.array([0,3.67,3.24]),np.array([21.01,21.02,7.06]),
          np.array([0,3.48,3.75]),np.array([20.65,20.63,4.21]),True)
        self.assertTrue(a[0]>0 and 0<a[1]<1)
    def test_inventory_H_normalization(self):
        self.assertAlmostEqual(inventory(310.15,0,3,3000,1500,.25,True),1.)
        self.assertAlmostEqual(coupled_inventory(310.15,0,3,3000,1500,.25,True),1.)
    def test_coupled_inventory_classical(self):
        self.assertAlmostEqual(coupled_inventory(310.15,.5,3,3000,1500,.25,False),
                               inventory(310.15,.5,3,3000,1500,.25,False))
    def test_optical_balance(self):
        H=np.array([[0.,1.],[1.,.2]]);G=np.array([[.1,.1],[.1,.1]])
        y,t,X,L=optical_integrals(H,G,.3,.5,np.eye(2)/2)
        self.assertAlmostEqual(y+.3*t,1.,places=10)
        self.assertGreaterEqual(np.min(eigvalsh(X)),0.)
    def test_optical_wave_equivalence(self):
        H=np.array([[0.,1.],[1.,.2]]);G=np.array([[.1,.1],[.1,.1]]);psi=np.array([1.,1j])/np.sqrt(2)
        qy,qt,*_=optical_integrals(H,G,.3,0.,np.outer(psi,psi.conj()))
        wy,wt=coupled_dipole_amplitude(H,G,.3,psi)
        self.assertAlmostEqual(qy,wy,places=11)
        self.assertAlmostEqual(qt,wt,places=11)
    def test_geometry(self):
        J=optical_geometry([[0,0,0],[3,0,0]],[[0,1,0],[0,1,0]])
        self.assertGreater(J[0,1],0);self.assertEqual(J[0,1],J[1,0])
    def test_diffusive_asymptote(self):
        q,cl=uniform_exciton_msd([0,1e5],1,1.)
        self.assertEqual(q[0],0.)
        self.assertLess(abs(q[1]/cl[1]-1),2e-5)
    def test_scoring_unclipped(self):
        s=summarize([row('g','a',1,3,1)])[0]
        self.assertEqual(s['q_MAPE'],200.)
        self.assertEqual(s['C_wins'],1)

if __name__=='__main__':unittest.main()
