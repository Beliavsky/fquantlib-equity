"""Synthetic regression for the four-model market benchmark (no market ZIP needed)."""
import argparse
from csv import DictReader
from dataclasses import replace
from math import isclose
from pathlib import Path
from benchmark_spx_holdout import METHODS,Pair,aggregate,benchmark_panel,split_panel

FIX = Path(__file__).resolve().parents[1]/"fixtures"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe",type=Path,required=True)
    exe = parser.parse_args().exe.resolve(strict=True)
    with (FIX/"example_essvi_quotes.csv").open() as f:
        panel = [Pair(r["expiry"],float(r["strike"]),*(float(r[k]) for k in
                      ("call_bid","call_ask","put_bid","put_ask"))) for r in DictReader(f)]
    with (FIX/"example_essvi_rates.csv").open() as f:
        rates = {r["date"]:float(r["discount"]) for r in DictReader(f)}
    day = "2024-02-28"
    training,holdout = split_panel(panel)
    assert len(training) == 40 and len(holdout) == 12
    assert all(p not in training for p in holdout)
    assert split_panel(panel,2)[1] != holdout
    status,calendar,before = benchmark_panel(exe,day,100,panel,rates,quadratic=True)
    report = aggregate(before)
    assert set(status.values()) == {"ok"} and calendar["ok"] == 6
    assert report["common_priced"] == report["held_out"] == 12,report
    assert report["models"]["essvi"]["common"]["otm_rmse"] < 1e-7,report
    assert report["models"]["ssvi"]["common"]["otm_rmse"] > 1e-3,report

    held_keys = {(p.expiry,p.strike) for p in holdout}
    changed = [replace(p,cb=p.cb+10,ca=p.ca+10,pb=p.pb+10,pa=p.pa+10)
               if (p.expiry,p.strike) in held_keys else p for p in panel]
    status2,calendar2,after = benchmark_panel(exe,day,100,changed,rates,quadratic=True)
    assert status2 == status and calendar2 == calendar
    for m in METHODS+("quadratic",):
        for (s,a),(t,b) in zip(before[m],after[m],strict=True):
            assert s == t and a is not None and b is not None, (m,s,t)
            assert isclose(b[0]-a[0],-10,abs_tol=1e-12), (m,a,b)
    print("Market benchmark: identical training and pricing after changing only withheld quotes.")


if __name__ == "__main__":
    main()
