"""Optional European/American Heston FD cross-check against QuantLib 1.41."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import io
import math
from pathlib import Path
import subprocess

import QuantLib as ql

# r, q, v0, kappa, theta, sigma, rho
MODELS = [
    (.04, .00, .04, 1.6, .045, .48, -.65),
    (.025, .10, .04, 1.6, .045, .48, -.65),
    (.045, .015, .035, .8, .07, .78, -.80),
    (-.01, .035, .055, 1.1, .06, .44, .58),
]


def price_case(params, days):
    today = ql.Date(4, ql.December, 2026)
    ql.Settings.instance().evaluationDate = today
    dc = ql.Actual365Fixed()
    expiry = today+days
    r,q,*model = params
    t = dc.yearFraction(today,expiry)
    risk = ql.YieldTermStructureHandle(ql.FlatForward(today,r,dc))
    div = ql.YieldTermStructureHandle(ql.FlatForward(today,q,dc))
    process = ql.HestonProcess(risk,div,ql.QuoteHandle(ql.SimpleQuote(100.)),*model)
    diffusion = ql.HestonModel(process)
    analytic = ql.AnalyticHestonEngine(diffusion,160)
    fine = ql.FdHestonVanillaEngine(diffusion,240,300,120,2)
    coarse = ql.FdHestonVanillaEngine(diffusion,120,180,80,2)
    results = []
    for side in (1,-1):
        for strike in (83.,100.,118.):
            for early in (0,1):
                date = ql.AmericanExercise(today,expiry) if early else ql.EuropeanExercise(expiry)
                option = ql.VanillaOption(ql.PlainVanillaPayoff(side,strike),date)
                option.setPricingEngine(fine if early else analytic)
                ref = option.NPV()
                if early:
                    option.setPricingEngine(coarse)
                    delta = abs(option.NPV()-ref)
                else:
                    delta = 0.
                results.append(((side,early,100.,strike,t,r,q,*model),ref,delta))
    return results


def task(inp):
    return price_case(*inp)


def run(exe, cases, grid):
    cmd = [exe] if exe else ["fpm","run","--profile","release","--target","heston_fd_vanilla"]
    text = "".join(" ".join(map(str,(*row,*grid)))+"\n" for row,_,_ in cases)
    result = subprocess.run(cmd,input=text,text=True,capture_output=True,check=True)
    result = result.stdout[result.stdout.index("price,status,"):]
    rows = list(csv.DictReader(io.StringIO(result)))
    assert len(rows) == len(cases)
    prices = []
    for (case,_,_), row in zip(cases,rows,strict=True):
        assert int(row["status"]) == 0 and math.isfinite(float(row["price"])), (case,row)
        prices.append(float(row["price"]))
    return prices


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--executable")
    p.add_argument("--jobs",type=int,default=1)
    p.add_argument("--write-fixture",type=Path)
    a = p.parse_args()
    inputs = [(m,days) for m in MODELS for days in (45,365)]
    if a.jobs > 1:
        with ProcessPoolExecutor(max_workers=a.jobs) as ex:
            cases = list(x for group in ex.map(task,inputs) for x in group)
    else:
        cases = [x for inp in inputs for x in task(inp)]
    if a.write_fixture:
        with a.write_fixture.open("w",newline="") as f:
            w = csv.writer(f,lineterminator="\n")
            w.writerow("side american spot strike maturity rate yield v0 kappa theta sigma rho price".split())
            w.writerows((*case,ref) for case,ref,_ in cases if case[3] == 100. or (case[1] and case[2] == 100.
                        and case[3] == 83. and case[0] == 1 and case[6] >= .08))

    for grid in [(128,48,120),(256,88,240)]:
        fx = run(a.executable,cases,grid)
        for style in (0,1):
            errors = [abs(v-p) for v,(case,p,d) in zip(fx,cases,strict=True) if case[1] == style]
            depth = max(errors)
            rms = math.sqrt(math.fsum(e*e for e in errors)/len(errors))
            print(f"{grid} {'American' if style else 'European'} n={len(errors)} max={depth:.7f} rmse={rms:.7f}",flush=True)
            if grid[0] == 256:
                assert depth < (.025 if style else .015), (style,depth)
        i = max(range(len(fx)),key=lambda j:abs(fx[j]-cases[j][1]))
        print("Worst case:", cases[i], fx[i], flush=True)
    print(f"QuantLib American fine/coarse max difference {max(d for _,_,d in cases):.6g}",flush=True)


if __name__ == "__main__":
    main()
