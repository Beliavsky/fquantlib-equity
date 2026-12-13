"""Validate Bates grid prices against analytic Fourier and QuantLib finite differences."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import io
import math
import subprocess

import QuantLib as ql

# Expiry, r, q, (v0,kappa,theta,sigma,rho,lambda,nu,delta), dated cash amounts.
CONFIGS = (
    (182,.03,0.,(.04,2.,.04,.25,-.5,.2,-.5,.4),()),
    (45,.03,.012,(.032,1.4,.045,.55,-.72,.8,-.14,.23),()),
    (273,.025,.035,(.06,1.4,.05,.26,.45,.55,.05,.28),()),
    (365,.04,0.,(.04,1.6,.045,.48,-.65,.68,-.15,.20),((135,7.),)),
    (365,.04,.01,(.04,1.6,.045,.48,-.65,.45,-.09,.22),((73,2.),(160,2.6),(264,3.))),
)


def make_cases(config):
    days,r,q,params,cash = config
    today = ql.Date(4,ql.December,2026)
    ql.Settings.instance().evaluationDate = today
    dc = ql.Actual365Fixed()
    maturity = today+days
    t = dc.yearFraction(today,maturity)
    risk = ql.YieldTermStructureHandle(ql.FlatForward(today,r,dc))
    div = ql.YieldTermStructureHandle(ql.FlatForward(today,q,dc))
    process = ql.BatesProcess(risk,div,ql.QuoteHandle(ql.SimpleQuote(100.)),*params)
    model = ql.BatesModel(process)
    analytic = ql.BatesEngine(model,192)
    if not cash:
        fine = ql.FdBatesVanillaEngine(model,200,240,80,2)
    else:
        schedule = ql.DividendVector([today+a for a,b in cash],[b for a,b in cash])
        fine = ql.FdBatesVanillaEngine(model,schedule,200,240,80,2)
    data = []
    for side in (1,-1):
        for k in (90.,100.,110.):
            for early in (0,1):
                when = ql.AmericanExercise(today,maturity) if early else ql.EuropeanExercise(maturity)
                option = ql.VanillaOption(ql.PlainVanillaPayoff(side,k),when)
                option.setPricingEngine(fine if early or cash else analytic)
                a = option.NPV()
                data.append(((side,early,100.,k,t,r,q,*params[:5]),params[5:],
                             tuple((a/365,b) for a,b in cash),a))
    return data


def price_grid(exe,cases,grid,order):
    cmd = [exe,"--bates","--cash"] if exe else [
        "fpm","run","--profile","release","--target","heston_fd_vanilla","--","--bates","--cash"]
    inp = []
    for x,j,cash,_ in cases:
        inp.append((*x,*grid,*j,order,len(cash)))
        inp.extend(cash)
    run = subprocess.run(cmd,input="".join(" ".join(map(str,row))+"\n" for row in inp),
                         text=True,capture_output=True,check=True)
    rows = list(csv.DictReader(io.StringIO(run.stdout[run.stdout.index("price,status,"):])))
    assert len(rows) == len(cases), (len(rows),len(cases))
    out = []
    for (case,j,divs,_),row in zip(cases,rows,strict=True):
        px = float(row["price"])
        assert math.isfinite(px) and row["status"] == "0", (case,j,divs,row)
        out.append(px)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--executable")
    p.add_argument("--jobs",type=int,default=1)
    args = p.parse_args()
    if args.jobs > 1:
        with ProcessPoolExecutor(max_workers=args.jobs) as ex:
            cases = [item for c in ex.map(make_cases,CONFIGS) for item in c]
    else:
        cases = [item for conf in CONFIGS for item in make_cases(conf)]
    for grid,order in [((128,48,120),16),((256,72,200),32)]:
        out = price_grid(args.executable,cases,grid,order)
        for name, flags in (("European, no cash",(False,False)),("American, no cash",(True,False)),
                            ("European with cash",(False,True)),("American with cash",(True,True))):
            group = [(v,c) for v,c in zip(out,cases,strict=True) if (bool(c[0][1]),bool(c[2])) == flags]
            v,c = max(group,key=lambda a: abs(a[0]-a[1][3]))
            maxerr = abs(v-c[3])
            rms = math.sqrt(math.fsum((x-a[3])**2 for x,a in group)/len(group))
            print(f"{grid}/{order} {name}: n={len(group)} max={maxerr:.6g}, RMS={rms:.6g}",flush=True)
            if grid[0] == 256:
                print("worst",v,c,flush=True)
                assert maxerr < .04, (name,maxerr)


if __name__ == "__main__":
    main()
