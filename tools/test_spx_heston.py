"""Test quote-box scoring and training-only carry for the paired SPXW runner."""
from dataclasses import replace
from itertools import product
from math import isclose
from pathlib import Path
import argparse
import tempfile

from benchmark_spx_holdout import Pair, PAIR_HEADER, run
from benchmark_spx_heston import (cli_args, comparison, loss_bounds, score_rows, training_payload, winner, write_csv)


def assert_close(actual, expected):
    assert isclose(actual, expected, rel_tol=0, abs_tol=1e-12), (actual, expected)


def scoring():
    pairs = [(1.,1.10,.97,1.11),(2.,1.90,1.90,2.06)]
    rows = [dict(heston_price=a,essvi_price=b,bid=c,ask=d) for a,b,c,d in pairs]
    lo,hi = (sum(v)/2 for v in zip(*(loss_bounds(r) for r in rows)))
    all_corners = [sum((a-q)**2-(b-q)**2 for (a,b,_,_),q in zip(pairs,qs))/2
                   for qs in product(*(p[2:] for p in pairs))]
    assert_close(lo,min(all_corners))
    assert_close(hi,max(all_corners))
    assert_close(lo,-.019)
    assert_close(hi,.011)
    assert winner(dict(common=2,box_mse_difference=[lo,hi]),box=True) == "target_dependent"
    assert winner(dict(common=2,box_mse_difference=[-.03045,-.01470]),box=True) == "heston"
    assert winner(dict(common=2,box_mse_difference=[.01470,.03045]),box=True) == "essvi"
    assert winner(dict(common=2,box_mse_difference=[0.,0.]),box=True) == "tie"
    f = {"2026-03-01":100.}
    h = [Pair("2026-03-01",101,1.,2.,2.,3.),Pair("2026-03-01",102,1.,2.,3.,4.)]
    v = {0:{"heston":(0,(1.5,2.5)),"essvi":(0,(2.5,3.5))},1:{"heston":(6,None),"essvi":(0,(1.5,3.5))}}
    rows = score_rows(h,f,[10,10],v)
    report = comparison(rows)
    assert report["coverage"] == dict(both=1,heston_only=0,essvi_only=1,neither=0)
    assert report["essvi"]["paired"]["rmse"] == 1
    assert report["essvi"]["available"]["priced"] == 2
    assert report["essvi"]["paired"]["mean_distance_outside"] == .5
    assert winner(report) == "heston"


def withholding(parity_exe):
    d = "2026-01-01"
    near, far = "2026-03-01","2026-06-01"
    # At fixed D=.98 and K=90/110 these ranges imply C-P in [4.8,5.0] at K=100.
    held = Pair(near,100.,9.9,10.,5.,5.1)
    tampered = replace(held, cb=10.8, ca=10.9)
    retained = [Pair(e,90.,16.7,16.8,2.,2.1) for e in (near,far)]
    retained += [Pair(e,110.,2.1,2.2,7.,7.1) for e in (near,far)]
    df = {near:.98,far:.98}
    with tempfile.TemporaryDirectory() as directory:
        base = Path(directory)
        p, rates = base/"quotes.csv",base/"rates.csv"
        write_csv(rates,("date","discount"), sorted(df.items()))
        args = cli_args(d,100.)
        def run_variant(h):
            # Each variant is a full proposed panel, then withheld *by pair key*.
            train = [row for row in retained+[h] if (row.expiry,row.strike) != (near,100.)]
            write_csv(p,PAIR_HEADER,(r.csv_row() for r in sorted(train,key=lambda q:(q.expiry,q.strike))))
            repairs = run(parity_exe,p,rates,args,"--repair")
            payload,index,error = training_payload(d,100.,df,repairs,[h])
            assert not error, repairs
            return payload,index
        assert run_variant(held) == run_variant(tampered)
        write_csv(p,PAIR_HEADER,(r.csv_row() for r in sorted(retained+[tampered],key=lambda q:(q.expiry,q.strike))))
        parity = run(parity_exe,p,rates,args)
        assert {r["expiry"]:r["status"] for r in parity}[near] != "ok"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--parity-exe",type=Path,required=True)
    args = parser.parse_args()
    scoring()
    withholding(args.parity_exe.resolve(strict=True))
    print("Paired score, coverage, and withheld perturbation/parity leakage checks passed.")
