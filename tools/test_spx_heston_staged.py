import unittest
from datetime import date,timedelta

from benchmark_spx_heston_staged import best_start,panel_text,parse_output
from benchmark_spx_holdout import Pair


class TestWholeExpiry(unittest.TestCase):
    def setUp(self):
        today=date(2022,10,3)
        self.day=today.isoformat()
        self.dates=[(today+timedelta(days=i)).isoformat() for i in (15,30,90,140)]
        a,b,c,d=self.dates
        self.forwards={a:100.,b:101.,d:105.}
        self.rates={e:.99 for e in self.dates}
        self.train=[Pair(e,100.,1.,1.2,1.,1.2) for e in (a,b,d)]
        self.hold=[Pair(c,100.,2.,2.2,2.,2.2)]

    def test_heldout_bid_ask_only_changes_holdout_target(self):
        x,n=panel_text(self.day,100.,self.train,self.hold,self.rates,self.forwards)
        changed=[Pair(self.hold[0].expiry,100.,20.,22.,20.,22.)]
        y,m=panel_text(self.day,100.,self.train,changed,self.rates,self.forwards)
        assert n==m==3
        assert x.splitlines()[:-1]==y.splitlines()[:-1]
        assert x.splitlines()[-1]!=y.splitlines()[-1]
        a=self.hold[0]
        self.assertRaises(ValueError,panel_text,self.day,100.,self.train+[a],self.hold,self.rates,self.forwards)
        self.assertRaises(ValueError,panel_text,self.day,100.,self.train,self.hold,self.rates,
                          self.forwards | {a.expiry:103.})

    def test_start_selection_ignores_heldout(self):
        rows=[dict(start=1,status=0,cos_train_norm_rmse=1.e-4,fourier_heldout_rmse=8),
              dict(start=2,status=6,cos_train_norm_rmse=1.e-6,fourier_heldout_rmse=1),
              dict(start=3,status=0,cos_train_norm_rmse=2.e-4,fourier_heldout_rmse=.1)]
        self.assertEqual(best_start(rows)["start"],1)

    def test_missing_cli_rows_rejected(self):
        self.assertRaises(ValueError,parse_output,"start,method,status\n",25)


if __name__=="__main__":
    unittest.main()
