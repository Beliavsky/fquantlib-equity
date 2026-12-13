"""Deterministic aggregation tests and optional native entry-point integration."""
import math
from random import Random
from pathlib import Path
import sys
import unittest

from reinvert_american_smile import Chain, FIELDS, best_coverage, measure, replay

EXE = Path(sys.argv.pop(1)).resolve() if len(sys.argv)>1 and Path(sys.argv[1]).is_file() else None


class ReplayTests(unittest.TestCase):
    def test_forward_preserves_anchor_and_quotes(self):
        c=Chain(100.,1.,.03,.01,105.,96,160,[(.5,5.)],[(100.,2.,3.,4.,5.)])
        self.assertEqual(c.body(0,0,96,160)[2],105.)
        s,r,f,body=c.body(1,100,128,192)
        self.assertAlmostEqual(f,105.+(101.-5*math.exp(-.03/2))*math.exp(.03)-
                               (100.-5*math.exp(-.02/2))*math.exp(.02),13)
        self.assertEqual(body.splitlines()[-1].split(),['100.0','2.0','3.0','4.0','5.0'])
        self.assertEqual((s,r),(101.,.04))

    def test_closed_overlap_and_deterministic_ties(self):
        self.assertEqual(best_coverage([(1,2),(2,3)],2), (2,2,2))
        self.assertEqual(best_coverage([(1,3),(2,4),(5,6),(5,7)],5.2),(2,5,6))
        self.assertEqual(best_coverage([(1,3),(2,4),(5,6),(5,7)],4),(2,2,3))
        self.assertEqual(best_coverage([],1),(0,'',''))

    def test_sweep_matches_brute_force(self):
        rnd=Random(96031)
        for n in range(1,81):
            intervals=[tuple(sorted((rnd.randrange(1,100),rnd.randrange(1,100)))) for _ in range(n)]
            anchor=rnd.uniform(0,100)
            count,lo,hi=best_coverage(intervals,anchor)
            def active(x):
                return sum(a<=x<=b for a,b in intervals)
            self.assertEqual(count,max(active(x) for ends in intervals for x in ends))
            self.assertEqual(active(lo),count)
            self.assertEqual(active(hi),count)
            self.assertEqual(active((lo+hi)/2),count)

    def test_unavailable_baseline_not_counted_as_compatible(self):
        rows=[{'strike':'1','parity_forward_low':'99','parity_forward_high':'100','pair_status':'overlap'},
              {'strike':'2','parity_forward_low':'','parity_forward_high':'','pair_status':'one_side'},
              {'strike':'3','parity_forward_low':'101','parity_forward_high':'103','pair_status':'disjoint'}]
        report=dict(zip(FIELDS,measure('escrowed',{1.,2.},rows,.1,100,100,.03,100,1.,3),strict=True))
        self.assertEqual(report['available_baseline_pairs'],1)
        self.assertEqual(report['missing_baseline_pairs'],1)
        self.assertEqual(report['compatible_baseline_pairs'],1)
        self.assertEqual(report['compatible_all'],1)
        self.assertAlmostEqual(report['worst_all_residual'],math.exp(-.03),14)

    @unittest.skipUnless(EXE,'native CLI executable not supplied')
    def test_native_synthetic_reinversion(self):
        c=Chain.read(Path(__file__).resolve().parents[1]/'fixtures/american_european_smile.txt')
        rows=[dict(zip(FIELDS,row,strict=True)) for row in replay(EXE,c,[(1.,0.),(0.,100.)],128,192,2)]
        self.assertEqual(len(rows),6)
        for j in (0,1):
            base,spot,rate=rows[j::2]
            self.assertEqual(base['baseline_pairs'],4)
            self.assertEqual(base['compatible_baseline_pairs'],3)
            self.assertEqual(spot['compatible_baseline_pairs'],0)
            self.assertGreater(spot['worst_baseline_residual'],base['worst_baseline_residual'])
            self.assertGreater(rate['forward'],base['forward'])


if __name__=='__main__':
    unittest.main()
