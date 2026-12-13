"""Leakage, stratification and coverage regressions for the archive replay."""
from math import sqrt
import os
import unittest

from benchmark_essvi_sabr_archive import choose, run_essvi, sample_dates, summary, thin
from benchmark_noarb_sabr_spxw import black


class ReplayTests(unittest.TestCase):
    def test_date_strata_and_training_cap(self):
        days=[f"2022-{m:02d}-{d:02d}" for m in (7,8) for d in range(1,21)]
        got=sample_dates(days[::-1],4)
        self.assertEqual(got,[f"2022-{m:02d}-{d:02d}" for m in (7,8) for d in (3,8,13,18)])
        train=[(float(k),.2) for k in range(51,151)]
        t=thin(train,100.)
        self.assertEqual(len(t),64)
        self.assertEqual(sorted(t),t)
        self.assertTrue({51.,99.,100.,150.} <= {x[0] for x in t})

    def test_expiry_selection_and_all_training_survive_wing_quote_removal(self):
        f=100.
        books={}
        for d in (9,16,23,30):
            ex=f"2022-09-{d:02d}"
            t=(d+6)/365
            books[ex]={}
            for k in (86,90,*range(96,105),110,116):
                for side in (-1,1):
                    p=black(f,k,1,side,.25*sqrt(t))
                    books[ex][k,side]=(.95*p,1.05*p)
        new={ex:{key:v for key,v in rows.items() if 96<=key[0]<=104}
             for ex,rows in books.items()}
        a=choose(books,"2022-08-25",f,(0,)*7)
        b=choose(new,"2022-08-25",f,(0,)*7)
        self.assertEqual([q[:5]+q[6:] for q in a],[q[:5]+q[6:] for q in b])
        self.assertTrue(any(q[5] for q in a))
        self.assertFalse(any(q[5] for q in b))

    def test_three_way_and_pairwise_not_conflated(self):
        s=summary([dict(bid=0,ask=1,doust=None,hagan=.2,essvi=.5),
                   dict(bid=0,ask=1,doust=.8,hagan=2.,essvi=.6),
                   dict(bid=0,ask=1,doust=.8,hagan=None,essvi=.6)])
        self.assertEqual((s["eligible"],s["essvi_hagan_common"],s["three_way_common"]),(3,2,1))
        self.assertEqual(s["essvi_hagan"]["hagan"]["inside"],1)
        self.assertEqual(s["three_way"]["hagan"]["inside"],0)

    @unittest.skipUnless(os.environ.get("ESSVI_EXE"),"Optional native integration test")
    def test_native_analytic_black_limit(self):
        f=100.
        data=[("2022-09-01",20,f,.99,[(float(k),.25) for k in range(96,105)],
               [(-1,90.,0.,1.),(1,108.,0.,1.)]),
              ("2022-10-01",50,f,.98,[(float(k),.25) for k in range(96,105)],
               [(-1,86.,0.,1.),(1,113.,0.,1.)])]
        info,prices=run_essvi(os.environ["ESSVI_EXE"],data)
        self.assertEqual(info["status"],0)
        ref=[black(f,k,df,s,.25*sqrt(d/365)) for _,d,_,df,_,w in data for s,k,*_ in w]
        self.assertEqual(len(prices),4)
        for a,b in zip(prices,ref,strict=True):
            self.assertAlmostEqual(a,b,5)


if __name__=="__main__":
    unittest.main()
