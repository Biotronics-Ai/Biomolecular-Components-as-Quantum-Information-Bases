import unittest,math,copy,csv
from unittest.mock import patch
import numpy as np
from physical_v7 import *
import benchmark_v7 as b

class V7Tests(unittest.TestCase):
    def test_parallel_identity(self):
        self.assertAlmostEqual(parallel_isotope_ratio([20,20],[.3,.7]),20)
        self.assertAlmostEqual(parallel_isotope_ratio([10,40],[.5,.5]),16)
    def test_parallel_limiting(self):
        self.assertAlmostEqual(parallel_isotope_ratio([10,40],[1,0]),10)
        with self.assertRaises(ValueError):parallel_isotope_ratio([10,40],[1,1])
    def test_fractionation_endpoints(self):
        for q in [True,False]:
            self.assertAlmostEqual(fractionation_inventory(310.15,0,[3200,3400,3500],[1600,1700,1750],.15,.3,.25,q),1)
            for x in np.linspace(0,1,11):
                self.assertGreater(fractionation_inventory(310.15,x,[3200,3400,3500],[1600,1700,1750],.15,.3,.25,q),0)
    def test_no_effect_occupancy(self):
        self.assertAlmostEqual(isotope_occupancy(.002,[0,0],.8,298),.002)
        self.assertAlmostEqual(mixed_population(.002,.1,[0,0],.8,298),.002)
    def test_dna_shared_offset_equivalence(self):
        a=b.dna()
        for r in a:
            if r['group'].startswith('DNA fractionated'):
                self.assertAlmostEqual(r['quantum']/r['classical'],1,places=9)
    def test_optical_saturation_equivalence(self):
        for r in b.optical():
            if 'occupancy' in r['group']:
                self.assertAlmostEqual(r['quantum'],r['classical'],places=12)
                self.assertAlmostEqual(r['q_kd']/(1-r['q_amplitude']),r['c_kd'],places=11)
                self.assertAlmostEqual(r['q_amplitude']/(1-r['q_amplitude']),r['c_amplitude'],places=11)
    def test_optical_target_not_fitted(self):
        original=b.read
        a=b.optical()
        def changed(name):
            raw=copy.deepcopy(original(name))
            if name=='optical_trp_2026.csv':
                for r in raw:
                    if r['wavelength_nm']=='295' and float(r['trp_mM'])>0:r['raw_yield']=r['bgA_yield']='0.01'
            return raw
        with patch.object(b,'read',side_effect=changed): c=b.optical()
        for r,t in zip(a,c):
            self.assertEqual(r['quantum'],t['quantum']);self.assertEqual(r['classical'],t['classical'])
    def test_slo_target_not_fitted(self):
        original=b.read
        a=b.slo()
        def changed(name):
            raw=copy.deepcopy(original(name))
            if name=='slo_variants_2019.csv':
                for r in raw:
                    if r['variant']=='WT' and r['temp_C']=='40':r['KIE']='1000';r['kH_s_inv']='500'
            return raw
        with patch.object(b,'read',side_effect=changed): c=b.slo()
        for r,t in zip(a,c):
            if r['item']=='WT' and 'conditional' not in r['group']:
                self.assertEqual(r['quantum'],t['quantum']);self.assertEqual(r['classical'],t['classical'])
        # Folds CSV written by slo() contains diagnostic output; restore.
        b.slo()
    def test_dm_target_not_fitted(self):
        orig=b.read;a=b.dm()
        def changed(name):
            raw=copy.deepcopy(orig(name))
            if name=='slo_temperature.csv':
                for r in raw:
                    if r['temperature_C']=='5':r['k_H_s_inv']='1';r['k_D_s_inv']='.5'
            return raw
        with patch.object(b,'read',side_effect=changed):c=b.dm()
        for r,t in zip(a,c):
            if r['item']=='5 C' and 'absolute' in r['group']:
                self.assertEqual(r['quantum'],t['quantum']);self.assertEqual(r['classical'],t['classical'])
    def test_ptc_endpoints_fit(self):
        for r in b.ptc():
            self.assertTrue(0<r['quantum']<1 and 0<r['classical']<1)
    def test_rna_shared_instrument(self):
        for r in b.rna():self.assertEqual(r['quantum'],r['classical'])
