"""Unit tests of the archive adapter; no licensed input required."""
import csv
import io
import math
import unittest
from collections import Counter

from benchmark_lirs_spxw import read_session


class ArchiveAdapterTests(unittest.TestCase):
    def test_same_day_pairing_single_sides_and_filters(self):
        ref="2022-07-01"
        expiries=(ref,"2022-07-02","2022-07-18")
        buf=io.StringIO()
        w=csv.writer(buf)
        w.writerow("underlying,style,settlement_time,quote_date,expiration,type,strike,bid,ask,underlying_close".split(","))
        def record(expiry,kind,k,b,a,root="SPXW",style="E",settle="PM"):
            w.writerow((root,style,settle,ref,expiry,kind,k,b,a,100))
        record(expiries[0],"call",100,1,2)
        record(expiries[1],"call",100,3,4)
        record(expiries[1],"put",100,1,2)
        record(expiries[1],"call",106,"",.5)
        record(expiries[1],"put",95,2,1)
        record(expiries[1],"put",94,.4,.6)
        record(expiries[1],"put",94,.3,.6)
        record(expiries[2],"put",90,.1,.2)
        record(expiries[2],"put",91,.1,.2,root="SPX")
        record(expiries[2],"put",92,.1,.2,settle="AM")
        record(expiries[2],"put",93,.1,.2,style="A")
        counters=Counter()
        rows=list(read_session(buf.getvalue().encode(),ref,[4]*7,counters))
        self.assertEqual(Counter(x[0] for x in rows), {"0dte":2,"1-7d":5,"8-30d":2})
        self.assertEqual(counters,{"crossed_contracts":1,"duplicate_contract_keys":1,
                                   "parity_forward_expiries":1,"no_parity_forward_expiries":1})
        for bucket,_,(_,s,_,t,r,q,_) in rows:
            f=s*math.exp((r-q)*t)
            if bucket=="0dte":
                self.assertEqual(t,0)
                self.assertEqual(f,s)
            elif bucket=="1-7d":
                self.assertAlmostEqual(f,100+2*math.exp(r*t))
            else:
                self.assertAlmostEqual(q,0)


if __name__=="__main__":
    unittest.main()
