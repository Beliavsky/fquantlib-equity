"""Optional European Bates price check against QuantLib-Python 1.41."""
import argparse
import csv
import io
import math
from pathlib import Path
import subprocess

import QuantLib as ql

# spot, rate, yield, and parameters in BatesProcess order.
CASES = [
    (100., .03, .012, (.032, 1.4, .045, .55, -.72, .8, -.14, .23)),
    (95., .03, .05, (.07, .65, .06, .65, -.8, 1.2, .08, .19)),
    (110., -.015, .02, (.055, .6, .11, .55, .83, .35, -.28, .31)),
    (100., .02, 0., (.04, 1.8, .05, .28, -.45, 3., .20, .80)),
    (100., 0., 0., (.025, 4.1, .16, .50, 0., 1.1, -.06, .015)),
    (100., .03, .01, (.08, 2., .045, .3, -.7, .02, .07, .09)),
]
DAYS = (14, 30, 91, 183, 365, 730)
RATIOS = (.70, .82, .91, 1., 1.1, 1.24, 1.42)


def references():
    today = ql.Date(4, ql.December, 2026)
    ql.Settings.instance().evaluationDate = today
    dc = ql.Actual365Fixed()
    all_cases = []
    data = []
    for spot, r, q, params in CASES:
        risk = ql.YieldTermStructureHandle(ql.FlatForward(today, r, dc))
        div = ql.YieldTermStructureHandle(ql.FlatForward(today, q, dc))
        process = ql.BatesProcess(risk, div, ql.QuoteHandle(ql.SimpleQuote(spot)), *params)
        model = ql.BatesModel(process)
        ref = ql.BatesEngine(model, 160)
        alt = ql.BatesEngine(model, 192)
        for days in DAYS:
            t = dc.yearFraction(today,today+days)
            data.append((2*len(RATIOS),spot,t,r,q,*params))
            for ratio in RATIOS:
                k = spot*ratio
                for side in (1,-1):
                    opt = ql.VanillaOption(ql.PlainVanillaPayoff(side,k),ql.EuropeanExercise(today+days))
                    opt.setPricingEngine(ref)
                    a = opt.NPV()
                    opt.setPricingEngine(alt)
                    b = opt.NPV()
                    data.append((side,k))
                    all_cases.append(((side,spot,k,t,r,q,*params),a,b,days,ratio))
    return data,all_cases


def poisson_reference(case):
    # Directly sum ordinary Poisson probabilities times conditional Black
    # prices. Deliberately sum much farther than the numerical tail.
    side,s,k,t,r,q,v0,kappa,theta,_,_,lam,nu,delta = case
    eta = nu+0.5*delta*delta
    mean = lam*t
    w = theta*t+(v0-theta)*(-math.expm1(-kappa*t))/kappa if kappa else v0*t
    f = s*math.exp((r-q)*t)
    d = math.exp(-r*t)
    cdf = lambda x: 0.5*math.erfc(-x/math.sqrt(2))
    values = []
    for n in range(501):
        weight = math.exp(-mean+n*math.log(mean)-math.lgamma(n+1))
        fn = f*math.exp(n*eta-mean*math.expm1(eta))
        sd = math.sqrt(w+n*delta*delta)
        if sd == 0:
            price = max(0.,side*(fn-k))
        else:
            d1 = math.log(fn/k)/sd+sd/2
            d2 = d1-sd
            price = max(0.,side*(fn*cdf(side*d1)-k*cdf(side*d2)))
        values.append(weight*d*price)
    return math.fsum(values)


def deterministic_checks(cmd):
    data, cases = [], []
    for lam,nu,delta in [(0.8,-.14,.23),(3.,.20,.8),(10.,.35,.6),(1.3,-.09,0.),(.03,-.45,.01)]:
        for t in (.10,.5,2.):
            p = (100.,t,.03,.012,.032,1.4,.045,0.,-.72,lam,nu,delta)
            data.append((6,*p))
            for k in (70.,100.,135.):
                for side in (1,-1):
                    data.append((side,k))
                    cases.append((side,p[0],k,*p[1:]))
    run = subprocess.run(cmd,input="".join(" ".join(map(str,row))+"\n" for row in data),
                         text=True,stdout=subprocess.PIPE,check=True)
    rows = list(csv.DictReader(io.StringIO(run.stdout[run.stdout.index("strip,row,"): ])))
    assert len(rows) == len(cases)
    worst = 0.
    for row,case in zip(rows,cases,strict=True):
        price = float(row["price"])
        ref = poisson_reference(case)
        assert row["status"] == "0" and row["strip_cf_evaluations"] == "0", row
        error = abs(price-ref)
        assert error < 5e-9 and error <= float(row["estimated_error"])+5e-12, (case,error,row)
        worst = max(worst,error)
    print(f"Deterministic variance: {len(rows)} independent Poisson/Black checks; max difference {worst:.6g}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable")
    parser.add_argument("--write-fixture", type=Path)
    args = parser.parse_args()
    cmd = [args.executable] if args.executable else ["fpm","run","--profile","release","--target","bates_european"]
    data,cases = references()
    run = subprocess.run(cmd,input="".join(" ".join(map(str,row))+"\n" for row in data),
                         text=True,stdout=subprocess.PIPE,check=True)
    rows = list(csv.DictReader(io.StringIO(run.stdout[run.stdout.index("strip,row,"): ])))
    assert len(rows) == len(cases)
    max_error = maxparity = maxspread = 0.
    for i, (row,(case,a,b,_,_)) in enumerate(zip(rows,cases,strict=True)):
        side,s,k,t,r,q,*params = case
        v = float(row["price"])
        assert int(row["status"]) == 0 and math.isfinite(v), (case,row)
        assert 0 <= v <= max(s*math.exp(-q*t),k*math.exp(-r*t))+1e-10
        scale = max(s,k)
        max_error = max(max_error,abs(v-b))
        maxspread = max(maxspread,abs(a-b))
        assert abs(v-b) < 2e-8*scale, (case,v,a,b)
        if side == -1:
            error = float(rows[i-1]["price"])-v-(s*math.exp(-q*t)-k*math.exp(-r*t))
            maxparity = max(maxparity,abs(error))
            assert abs(error) < 1e-12*scale
    if args.write_fixture:
        with args.write_fixture.open("w",newline="") as stream:
            writer = csv.writer(stream,lineterminator="\n")
            writer.writerow("side spot strike maturity rate yield v0 kappa theta sigma rho lambda nu delta price".split())
            writer.writerows((*case, b) for case, _, b, days, ratio in cases
                             if days in (30,730) and ratio in (.91,1.1))
    deterministic_checks(cmd)
    print(f"QuantLib {ql.__version__}: {len(cases)} prices; max absolute error {max_error:.6g}; "
          f"160/192-order difference {maxspread:.6g}; parity error {maxparity:.6g}")


if __name__ == "__main__":
    main()
