"""Compare the no-cash daily benchmark cases with an independent CRR tree."""
import argparse
import csv
from datetime import date, timedelta
from math import exp, sqrt

import numpy as np


def tree(row, steps_per_day, american):
    start = date.fromisoformat(row["valuation"])
    end = date.fromisoformat(row["expiry"])
    days = (end-start).days
    closed = row["holiday"]
    decisions = set()
    first = 0 if int(row["include_today"]) else 1
    for j in range(first, days):
        d = start+timedelta(days=j)
        if d.weekday()<5 and d.isoformat()!=closed:
            decisions.add(j*steps_per_day)
    k,s,r,q,vol = (float(row[field]) for field in ("strike","spot","rate","dividend_yield","vol"))
    count = days*steps_per_day
    dt = 1/(365*steps_per_day)
    step = vol*sqrt(dt)
    up = exp(step)
    prob = (exp((r-q)*dt)-1/up)/(up-1/up)
    df = exp(-r*dt)
    side = 1 if row["side"]=="C" else -1
    j = np.arange(count+1)
    value = np.maximum(0,side*(s*np.exp((2*j-count)*step)-k))
    for i in range(count-1,-1,-1):
        value = df*(prob*value[1:] + (1-prob)*value[:-1])
        if american or i in decisions:
            stock = s*np.exp((2*j[:i+1]-i)*step)
            value = np.maximum(value,side*(stock-k))
    return value[0],len(decisions)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("benchmark_output", help="CSV emitted by daily_exercise_benchmark")
    parser.add_argument("--steps-per-day", type=int, default=500)
    args = parser.parse_args()
    with open(args.benchmark_output, newline="") as out:
        computed = {row["id"]:row for row in csv.DictReader(out)}
    errors=[]
    with open("fixtures/daily_exercise_cases.csv", newline="") as source:
        for row in csv.DictReader(source):
            if float(row["cash"]):
                continue
            got=computed[row["id"]]
            for style in ("american","bermudan"):
                price,n=tree(row,args.steps_per_day,style=="american")
                assert int(got["early_dates"]) == n
                errors.append(abs(price-float(got[style])))
    assert len(errors)==14
    worst=max(errors)
    if worst>1e-3:
        raise SystemExit(f"CRR error above tolerance: {worst:.6g}")
    print(f"{len(errors)} prices compared with independent CRR: maximum difference {worst:.6g}.")


if __name__=="__main__":
    main()
