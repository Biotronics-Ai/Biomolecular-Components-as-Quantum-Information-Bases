import unittest, math, copy, csv
from unittest.mock import patch
from pathlib import Path
import numpy as np
from physical_v8 import *
import benchmark_v8 as b
from physical_v7 import mixed_population,isotope_occupancy
from scipy.optimize import brentq

class V8Tests(unittest.TestCase):
    def test_dna_sign_gate(self):
        q,lo,hi,flag=dna_partial_identification(.0017,.1,[.095,-.255],298.15)
        self.assertTrue(flag);self.assertEqual(q,.0017);self.assertLess(lo,q);self.assertGreater(hi,q)
    def test_dna_resolved_direction(self):
        for shifts in ([.1,.3],[-.1,-.3]):
            q,lo,hi,flag=dna_partial_identification(.0017,.1,shifts,298.15)
            self.assertFalse(flag);self.assertLessEqual(lo,q);self.assertLessEqual(q,hi)
            self.assertEqual(q<.0017,shifts[0]>0)
    def test_dna_profile_extremes(self):
        shifts=[.095,-.255];p=.0017;T=298.15;x=.1
        q,lo,hi,_=dna_partial_identification(p,x,shifts,T)
        for w in np.linspace(0,1,101):
            h=brentq(lambda z:mixed_population(z,x,shifts,w,T)-p,1e-14,1-1e-14,xtol=1e-15)
            r=isotope_occupancy(h,shifts,w,T)
            self.assertTrue(lo-1e-13<=r<=hi+1e-13)
    def test_dna_no_target_fit(self):
        original=b.read;before=b.dna()
        def altered(name):
            rows=copy.deepcopy(original(name))
            if name=='dna.csv':
                for r in rows:
                    if float(r['d2o_fraction'])==1.:r['p_excited_fraction']='0.02'
            return rows
        with patch.object(b,'read',side_effect=altered):after=b.dna()
        for r,s in zip(before,after):
            for name in ['quantum','classical','interval_lo','interval_hi']:self.assertEqual(r[name],s[name])
    def test_optical_reparametrization(self):
        for Kc in [.001,.1,1.,100.]:
            for bv in [.01,.2,1.,8.]:
                K,a=radiative_parameters(Kc,bv)
                for y in [.05,.15,.8]:
                    for r in [0,.25,1.,2.]:
                        self.assertAlmostEqual(normalized_yield_radiative(y,r,K,a),normalized_yield_nonradiative(y,r,Kc,bv),places=12)
    def test_optical_profile_envelope(self):
        p,lo,hi,B=optical_partial_identification(.15,.93,.25,.16,1.)
        for Kc in np.logspace(-8,8,300):
            bv=B*(Kc+.25)/.25
            z=normalized_yield_nonradiative(.16,1.,Kc,bv)
            self.assertLessEqual(lo,z+1e-12);self.assertGreaterEqual(hi,z-1e-12)
        self.assertAlmostEqual(math.log(p/lo),math.log(hi/p),places=13)
    def test_optical_anchor_reconstruction(self):
        p,lo,hi,_=optical_partial_identification(.15,.93,.25,.15,.25)
        self.assertAlmostEqual(p,.93);self.assertAlmostEqual(lo,hi)
    def test_optical_no_target_fit(self):
        original=b.read;before=b.optical()
        def altered(name):
            rows=copy.deepcopy(original(name))
            if name=='optical_trp_2026_v2.csv':
                for r in rows:
                    if r['wavelength_nm']=='295' and float(r['trp_protein_molar_ratio'])>0:r['raw_yield']=r['bgA_yield']='0.01'
            return rows
        with patch.object(b,'read',side_effect=altered):after=b.optical()
        for r,s in zip(before,after):
            self.assertEqual(r['quantum'],s['quantum']);self.assertEqual(r['classical'],s['classical'])
        # 280 high-dose not used by one-anchor protocols, but is legitimate
        # calibration data for the explicitly separate two-anchor protocol.
        def altered_280(name):
            rows=copy.deepcopy(original(name))
            if name=='optical_trp_2026_v2.csv':
                for r in rows:
                    if r['wavelength_nm']=='280' and float(r['trp_protein_molar_ratio'])==1.:r['raw_yield']='0.095';r['bgA_yield']='0.133'
            return rows
        with patch.object(b,'read',side_effect=altered_280):after=b.optical()
        for r,s in zip(before,after):
            if 'one-anchor' in r['group']:
                self.assertEqual(r['quantum'],s['quantum']);self.assertEqual(r['classical'],s['classical'])
    def test_historical_preserved_and_full_final(self):
        with open(b.ROOT/'v7_results/summary_v7.csv') as f:old=list(csv.DictReader(f))
        self.assertEqual(len(old),15)
        self.assertGreater(float(next(r for r in old if r['group']=='DNA H-only branch population')['q_MAPE']),40)
        with open(b.OUT/'final_summary_v8.csv') as f:final=list(csv.DictReader(f))
        self.assertEqual(len(final),15)
        self.assertEqual(set(r['previous_group'] for r in final),set(r['group'] for r in old))
        self.assertEqual(len(b.dna()+b.optical()),12)
        for r in final:
            self.assertTrue(math.isfinite(float(r['q_MAPE'])))
            self.assertTrue(math.isfinite(float(r['c_MAPE'])))
