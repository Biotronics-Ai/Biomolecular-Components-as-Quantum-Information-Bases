import unittest
from collections import Counter
from comparison_audit import build_pairs, derived_pairs, summarize, winner, ape, primary

class ComparisonTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):cls.rows=build_pairs()
    def test_gated_grid_coverage(self):
        rows=[r for r in self.rows if r['domain']=='DNA' and r['comparator_type']=='gated activated' and r['observable']=='D exchange rate']
        self.assertEqual(len(rows),48)
        self.assertEqual(Counter(r['winner'] for r in rows),{'tie':20,'classical':20,'infeasible':8})
    def test_slo_primary_counts(self):
        rows=primary(self.rows,'SLO')
        self.assertEqual(len(rows),18)
        for protocol,expected in [('2014_to_2017_conditional',{'quantum':5,'tie':1}),('2014_to_2017_absolute',{'quantum':5,'tie':1}),('2017_leave_one_temperature_out',{'quantum':3,'classical':3})]:
            self.assertEqual(Counter(r['winner'] for r in rows if r['protocol']==protocol),expected)
    def test_ribosome_no_scenarios_omitted(self):
        rows=[r for r in self.rows if r['domain']=='Ribosome']
        self.assertEqual(len(rows),4)
        self.assertTrue(all(r['winner']=='quantum' for r in rows))
        self.assertTrue(any(r['quantum_APE_pct']>99 for r in rows))
    def test_optical_equivalence(self):
        r=next(r for r in self.rows if r['role']=='effective_equivalence')
        self.assertAlmostEqual(r['quantum_prediction'],r['classical_prediction'],places=12)
        self.assertEqual(r['winner'],'tie')
    def test_no_gated_label_outside_DNA(self):
        self.assertTrue(all(r['domain']=='DNA' for r in self.rows if r['comparator_type']=='gated activated'))
    def test_population_same_thermodynamics(self):
        for r in primary(self.rows,'DNA',observable='D excited-state population'):
            self.assertEqual(r['winner'],'tie')
    def test_unclipped_error_and_tie(self):
        self.assertEqual(ape(1,8),700)
        self.assertEqual(winner(1.,1.+1e-10),'tie')

    def test_derived_readouts_are_separate(self):
        r=derived_pairs(self.rows)
        self.assertEqual(len(r),28)
        self.assertEqual(len([a for a in r if a['observable']=='H rate']),6)
        self.assertTrue(all(a['winner']=='tie' for a in r if a['domain']=='DNA' or a['observable']=='H rate'))
