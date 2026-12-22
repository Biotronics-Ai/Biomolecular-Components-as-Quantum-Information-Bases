import math
import unittest
from dna_gated import gated_transfer, apparent_transfer, activated_transfer, mass_factor, MASS

A=(298.15,.1,2800.,909.,6400.,.0017,.0016,.0012)
B=(298.15,.1,6400.,1657.,2800.,.0012,.00105,.0017)
ETA=1.107/.8903
R=10.15

class GatedTests(unittest.TestCase):
    def test_endpoint_factors(self):
        for m in ['quantum_overlap','classical_activated']:
            self.assertAlmostEqual(mass_factor(0,R,m),1)
            self.assertAlmostEqual(mass_factor(1,R,m),R)
        self.assertAlmostEqual(mass_factor(1,R,'classical_mass_only'),math.sqrt(MASS))
    def test_intermediate_mass_is_distinct(self):
        self.assertNotAlmostEqual(mass_factor(.5,R,'quantum_overlap'),mass_factor(.5,R,'classical_activated'))
    def test_calibration_reconstruction_and_positive_times(self):
        for a in (A,B):
            for n in (1,2):
                pred,p,par=gated_transfer(*a,R,n,ETA)
                for key,expected in zip(['calibration_H_rich_rate','calibration_D_rate','target_H_rich_rate'],a[2:5]):
                    self.assertAlmostEqual(par[key],expected,places=6)
                for key in ['local_H_wait_s','local_D_wait_s','calibration_gate_H_wait_s','target_gate_H_wait_s']:
                    self.assertGreater(par[key],0)
                self.assertGreater(pred,0)
                self.assertTrue(0<p<1)
    def test_one_site_equivalence(self):
        for a in (A,B):
            q=gated_transfer(*a,R,1,ETA,'quantum_overlap')
            c=gated_transfer(*a,R,1,ETA,'classical_activated')
            self.assertAlmostEqual(q[0],c[0],places=10)
            self.assertEqual(q[1],c[1])
    def test_mass_only_infeasible(self):
        for a in (A,B):
            with self.assertRaises(ValueError):gated_transfer(*a,R,1,ETA,'classical_mass_only')
    def test_nominal_predictions(self):
        self.assertAlmostEqual(gated_transfer(*A,R,1,ETA)[0],1485.6877480316,places=7)
        self.assertAlmostEqual(gated_transfer(*B,R,1,ETA)[0],1008.6131986202,places=7)
        self.assertAlmostEqual(apparent_transfer(*A,1,ETA)[0],1499.1976977913,places=7)
        self.assertAlmostEqual(activated_transfer(*A,1,ETA)[0],2077.7796204031,places=7)
    def test_target_exclusion(self):
        # Neither pure-D target rate nor pure-D target population accepted.
        ext={'rate':1657.,'p':.00105}
        a=gated_transfer(*A,R,1,ETA)
        ext.update(rate=100000.,p=.2)
        self.assertEqual(a,gated_transfer(*A,R,1,ETA))
        with self.assertRaises(TypeError):gated_transfer(*A,R,1,ETA,target_rate=ext['rate'])
    def test_apparent_transfer_identity(self):
        pred,p,_=apparent_transfer(*A,1,ETA)
        rho=ETA/(1+.1*(ETA-1))
        self.assertAlmostEqual(1/(p*pred)-rho/(A[4]*A[7]),1/(A[3]*A[6])-rho/(A[2]*A[5]))
