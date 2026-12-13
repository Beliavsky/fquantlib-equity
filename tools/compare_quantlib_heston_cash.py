"""Compare scheduled cash-dividend Heston FD with QuantLib and conditional Black integrals."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import io
import math
from pathlib import Path
import subprocess

import QuantLib as ql
from scipy.integrate import quad
from scipy.optimize import brentq


# Days to maturity, ex-date day offsets, cash amounts; r, q, v0, kappa, theta, sigma, rho.
CASES = [
    (365, (137,), (7.,), (.04, .00, .04, 1.6, .045, .48, -.65)),
    (185, (41,), (4.5,), (.025, .035, .06, 1.4, .05, .26, .45)),
    (365, (77, 168, 284), (2., 2.6, 3.), (.04, .01, .04, 1.6, .045, .48, -.65)),
    (365, (61, 145, 280), (3.5, 2.75, 3.2), (.035, .02, .035, .8, .07, .78, -.8)),
]


def ql_cases(config):
    days, dates, cash, params = config
    today = ql.Date(4, ql.December, 2026)
    ql.Settings.instance().evaluationDate = today
    dc = ql.Actual365Fixed()
    expiry = today+days
    dividends = ql.DividendVector([today+i for i in dates],list(cash))
    t = dc.yearFraction(today,expiry)
    schedule = tuple((dc.yearFraction(today,today+i),d) for i,d in zip(dates,cash))
    r,q,*model = params
    risk = ql.YieldTermStructureHandle(ql.FlatForward(today,r,dc))
    div = ql.YieldTermStructureHandle(ql.FlatForward(today,q,dc))
    process = ql.HestonProcess(risk,div,ql.QuoteHandle(ql.SimpleQuote(100.)),*model)
    diffusion = ql.HestonModel(process)
    fine = ql.FdHestonVanillaEngine(diffusion,dividends,320,400,144,2)
    coarse = ql.FdHestonVanillaEngine(diffusion,dividends,160,224,96,2)
    data = []
    for strike in (88.,100.,115.):
        for side in (1,-1):
            for us in (0,1):
                exercise = ql.AmericanExercise(today,expiry) if us else ql.EuropeanExercise(expiry)
                opt = ql.VanillaOption(ql.PlainVanillaPayoff(side,strike),exercise)
                opt.setPricingEngine(fine)
                price = opt.NPV()
                opt.setPricingEngine(coarse)
                data.append(((side,us,100.,strike,t,*params),schedule,price,abs(opt.NPV()-price)))
    return data


def native(exe, cases, grid):
    cmd = [exe,"--cash"] if exe else ["fpm","run","--profile","release","--target","heston_fd_vanilla","--","--cash"]
    lines = []
    for inputs,schedule,_,_ in cases:
        lines.append((*inputs,*grid,len(schedule)))
        lines.extend(schedule)
    result = subprocess.run(cmd,input="".join(" ".join(map(str,r))+"\n" for r in lines),
                            text=True,capture_output=True,check=True)
    rows = list(csv.DictReader(io.StringIO(result.stdout[result.stdout.index("price,status,"):])))
    assert len(rows) == len(cases)
    values = []
    for (case,schedule,_,_),r in zip(cases,rows,strict=True):
        p = float(r["price"])
        assert int(r["status"]) == 0 and math.isfinite(p), (case,schedule,r)
        values.append(p)
    return values


def integrate_one_cash(side, early, s, k, t, r, q, vol, ex, cash):
    # For q=0 and r>=0, an American call cannot exercise at any
    # strictly interior time other than just before the cash drop.
    assert not early or (side == 1 and r >= 0 and q == 0)
    phi = lambda z: math.exp(-0.5*z*z)/math.sqrt(2*math.pi)
    cdf = lambda z: .5*math.erfc(-z/math.sqrt(2))
    sd = vol*math.sqrt(t-ex)
    def b(s0):
        f = s0*math.exp((r-q)*(t-ex))
        d = math.exp(-r*(t-ex))
        if f == 0:
            return d*k if side == -1 else 0
        a = math.log(f/k)/sd
        return d*side*(f*cdf(side*(a+sd/2))-k*cdf(side*(a-sd/2)))
    def pre(z):
        return s*math.exp((r-q-.5*vol*vol)*ex+vol*math.sqrt(ex)*z)
    def objective(z):
        x = pre(z)
        post = b(max(0.,x-cash))
        return phi(z)*(max(post,x-k) if early else post)
    points = []
    for threshold in (cash,k):
        pos = (math.log(threshold/s)-(r-q-.5*vol*vol)*ex)/(vol*math.sqrt(ex))
        if -12 < pos < 12:
            points.append(pos)
    if early:
        def extrinsic(z):
            x = pre(z)
            return b(max(0.,x-cash))-(x-k)
        if extrinsic(-12)*extrinsic(12) < 0:
            points.append(brentq(extrinsic,-12,12))
    return math.exp(-r*ex)*quad(objective,-12,12,points=sorted(set(points)),epsabs=1e-12,epsrel=1e-12)[0]


def independent_cases():
    data = []
    for s,k,t,ex,d in ((100.,96.,1.,.37,7.),(100.,97.,.5,.193,9.),(100.,100.,1.,.999,11.)):
        for side,early in ((1,0),(-1,0),(1,1)):
            ref = integrate_one_cash(side,early,s,k,t,.04,0.,.2,ex,d)
            data.append(((side,early,s,k,t,.04,0.,.04,1.6,.04,0.,-.65),((ex,d),),ref,0.))
    return data


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--executable")
    p.add_argument("--jobs",type=int,default=1)
    p.add_argument("--write-fixture",type=Path)
    a = p.parse_args()
    if a.jobs > 1:
        with ProcessPoolExecutor(max_workers=a.jobs) as ex:
            cases = [x for sub in ex.map(ql_cases,CASES) for x in sub]
    else:
        cases = [x for conf in CASES for x in ql_cases(conf)]
    independent = independent_cases()
    if a.write_fixture:
        with a.write_fixture.open("w",newline="") as f:
            w = csv.writer(f,lineterminator="\n")
            w.writerow("side american spot strike maturity rate yield v0 kappa theta sigma rho price "
                       "events t1 d1 t2 d2 t3 d3".split())
            w.writerows((*x,ref,len(schedule),*(y for p in schedule for y in p),*([0.,0.]*(3-len(schedule))))
                         for x,schedule,ref,_ in cases+independent if x[3] in (100.,96.,97.))
    for grid in [(128,48,128),(320,100,300)]:
        values = native(a.executable,cases+independent,grid)
        pairs = list(zip(values,cases+independent,strict=True))
        for name,rows in (("QuantLib European",[c for c in pairs[:len(cases)] if c[1][0][1] == 0]),
                          ("QuantLib American",[c for c in pairs[:len(cases)] if c[1][0][1] == 1]),
                          ("conditional Black",pairs[len(cases):])):
            errors = [abs(p-case[2]) for p,case in rows]
            rms = math.sqrt(math.fsum(e*e for e in errors)/len(errors))
            print(f"{grid} {name:18}: n={len(errors):2}, max={max(errors):.8g}, RMS={rms:.8g}",flush=True)
            if grid[0] == 320:
                print("worst",max(rows,key=lambda row:abs(row[0]-row[1][2])),flush=True)
                assert max(errors) < .025, (name,max(errors))
    print(f"QuantLib own mesh spread {max(d for _,_,_,d in cases):.8g}")


if __name__ == "__main__":
    main()
