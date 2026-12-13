"""Data partition, IV inversion and score-denominator regressions."""
import math
import unittest

from benchmark_noarb_sabr_spxw import black, invert, make_panel, summary


class ReplayTest(unittest.TestCase):
    def test_fits_do_not_read_held_out_quotes(self):
        f,df,t,vol=101.,.98,.4,.24
        quotes={}
        for k in (84,90,96,97,98,99,100,101,102,103,104,106,112,125):
            for side in (-1,1):
                p=black(f,k,df,side,vol*math.sqrt(t))
                quotes[k,side]=(p*.95,p*1.05)
        forward,train,wing,n,span=make_panel(quotes,100.,df,t,.05)
        changed=dict(quotes)
        for side,k,bid,ask in wing:
            changed[k,side]=(bid*1.4,ask*1.4)
        ff,tr,whold,nn,ss=make_panel(changed,100.,df,t,.05)
        self.assertEqual((forward,train,n,span),(ff,tr,nn,ss))
        self.assertNotEqual(wing,whold)
        self.assertAlmostEqual(forward,f,12)
        self.assertEqual(n,len(train))
        for k,v in train:
            self.assertAlmostEqual(v,vol,12)
        self.assertLess(max(k for s,k,b,a in wing if s==-1),train[0][0])
        self.assertGreater(min(k for s,k,b,a in wing if s==1),train[-1][0])
        self.assertIsNone(invert(f,95,df,1,t,0.5))

    def test_failed_prices_never_enter_error_or_coverage_numerator(self):
        rows=[dict(bid=1.,ask=3.,doust=2.,hagan=4.),
              dict(bid=1.,ask=3.,doust=None,hagan=3.),
              dict(bid=1.,ask=3.,doust=0.,hagan=None)]
        s=summary(rows)
        self.assertEqual((s["total"],s["common"]),(3,1))
        self.assertEqual(s["all_rows"]["doust"]["inside"],1)
        self.assertEqual(s["all_rows"]["doust"]["priced"],2)
        self.assertEqual(s["paired"]["hagan"]["inside"],0)
        self.assertEqual(s["paired"]["hagan"]["mean_outside_spread"],1.)


if __name__=="__main__":
    unittest.main()
