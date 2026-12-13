"""Compare the native fitted quadrature, Fourier, COS and tail with QuantLib 1.44."""
import argparse
import csv
import re
import subprocess
import json
import statistics
from pathlib import Path
from random import Random

import QuantLib as ql

from check_heston_tail import BASE, STEEP, STRONG, independent_strong_calls, max_gap


def prices(days, params, rows, r, div):
    date = ql.Date(15, 1, 2026)
    ql.Settings.instance().evaluationDate = date
    dc = ql.Actual365Fixed()
    rate = ql.YieldTermStructureHandle(ql.FlatForward(date, r, dc))
    yield_ = ql.YieldTermStructureHandle(ql.FlatForward(date, div, dc))
    model = ql.HestonModel(ql.HestonProcess(rate, yield_, ql.QuoteHandle(ql.SimpleQuote(100.)), *params))
    reference = ql.AnalyticHestonEngine(
        model, ql.AnalyticHestonEngine.OptimalCV,
        ql.FourierIntegration.gaussLobatto(1e-11, 1e-13, 200000), 1e-14)
    fitted = ql.ExponentialFittingHestonEngine(model)
    a, b = [], []
    for side, k in rows:
        opt = ql.VanillaOption(ql.PlainVanillaPayoff(side, k), ql.EuropeanExercise(date+days))
        opt.setPricingEngine(reference)
        a.append(opt.NPV())
        opt.setPricingEngine(fitted)
        b.append(opt.NPV())
    return a, b


def native(exe, method, days, p, rows, repeats, r, carry, tol):
    header = [100., days/365, r, carry, *p, tol, len(rows), repeats]
    data = " ".join(map(str,header))+"\n"+"".join(f"{side} {k}\n" for side,k in rows)
    proc = subprocess.run([exe,method],input=data,text=True,capture_output=True,check=True,timeout=250)
    first,*lines=proc.stdout.splitlines()
    m=re.fullmatch(r"# method=\w+,cpu_seconds=\s*(\S+),evaluations=(\d+),fallbacks=(\d+)",first)
    assert m,first
    rec=list(csv.DictReader(lines))
    assert len(rec)==len(rows)
    statuses=[int(x["status"]) for x in rec]
    return [float(x["price"]) if ok==0 else None for x,ok in zip(rec,statuses,strict=True)], float(m[1])/repeats, int(m[2]), int(m[3]), statuses


def stress(exe):
    rng=Random(37011)
    checks=[]
    strong=independent_strong_calls()
    rows=[(1,k) for k in (70,100,130)]
    a,_,_,_,status=native(exe,"efgl",730,STRONG,rows,1,0.,0.,1e-9)
    assert all(s==0 for s in status)
    witness=max_gap(a,strong)
    assert witness<1e-9,witness
    for _ in range(24):
        days=rng.choice([7,23,91,190,365,730])
        p=[rng.uniform(a,b) for a,b in ((.022,.13),(.4,3),(.03,.15),(.25,1.1),(-.85,.75))]
        r,q=[rng.uniform(-.015,.07) for _ in range(2)]
        rows=[(-1 if k<100 else 1,k) for k in [62,78,90,98,105,114,128,142]]
        ref,_=prices(days,p,rows,r,q)
        a,_,_,f,status=native(exe,"efgl",days,p,rows,1,r,q,1e-9)
        assert all(s==0 for s in status)
        err=max_gap(a,ref)
        assert err<3e-7,(days,p,err)
        checks.append(dict(days=days,params=p,rates=[r,q],max_error=err,fallbacks=f))
    return dict(cases=checks,prices=len(checks)*len(rows),fallbacks=sum(x["fallbacks"] for x in checks),
                max_error=max(x["max_error"] for x in checks),independent_scipy_max_error=witness)


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("exe", type=lambda t: str(Path(t).resolve()))
    ap.add_argument("--quick",action="store_true")
    ap.add_argument("--output",type=Path)
    ap.add_argument("--stress",action="store_true",help="also run 24 seeded cases and independent SciPy witness")
    args=ap.parse_args()
    assert ql.__version__=="1.44"
    result=[]
    for name,days,p,strikes,r,q in [
        ("usual_year",365,BASE,range(70,131),.04,.02),
        ("one_week_strip",7,BASE,range(87,114),.04,.02),
        ("one_day_wings",1,STEEP,[55,70,85,95,98,100,102,105,115,135,175],.04,.02),
        ("three_month_wing",91,STEEP,[68],.04,.02),
        ("steep_strip",730,STEEP,range(65,146),.04,.02),
        ("steep_single",730,STEEP,[130],.04,.02),
        ("slow_decay_strip",730,STRONG,[60,70,80,90,100,110,120,130,140,160],0.,0.),
        ("slow_decay_single",730,STRONG,[130],0.,0.),
        ("positive_rho_short",30,(.05,.8,.065,.85,.72),[75,85,90,95,100,105,110,115,125],-.01,.04),
    ]:
        rows=[(side,k) for k in strikes for side in (-1,1)]
        if name.endswith("single") or name=="three_month_wing":
            rows=[(-1 if strikes[0]<100 else 1,strikes[0])]
        ref,ql_fitted=prices(days,p,rows,r,q)
        record=dict(case=name,days=days,heston_parameters=p,rate=r,dividend_yield=q,rows=rows,
                    reference=ref,quantlib_fitted_error=max_gap(ref,ql_fitted),methods={})
        modes=("efgl","cos","fourier","tail")
        timings={m:[] for m in modes}
        for trial in range(1 if args.quick else 3):
            for method in modes[trial:]+modes[:trial]:
                reps=3 if args.quick else (12 if len(rows)>5 else 60)
                if method in ("cos","fourier") and name.startswith("slow_decay"):
                    reps=1
                a,sec,n,f,status=native(args.exe,method,days,p,rows,reps,r,q,1e-9)
                err=max((abs(x-y) for x,y in zip(a,ref,strict=True) if x is not None),default=None)
                if method=="efgl":
                    assert all(s==0 for s in status) and err<3e-7,(name,method,err,status)
                    assert max_gap(a,ql_fitted)<3e-7 or record["quantlib_fitted_error"]>=2e-7
                timings[method].append(sec)
                record["methods"][method]=dict(max_error=err,prices=a,evaluations=n,fallbacks=f,failed=sum(v!=0 for v in status))
        for mode in modes:
            record["methods"][mode]["median_microseconds"]=statistics.median(timings[mode])*1e6
        print(name,[(mode,round(x["median_microseconds"],2),x["fallbacks"],x['failed'],x['max_error'])
                    for mode,x in record["methods"].items()],flush=True)
        result.append(record)
    report=dict(quantlib_version=ql.__version__,records=result)
    if args.stress:
        report["stress"]=stress(args.exe)
        print("Stress check:", {k:v for k,v in report["stress"].items() if k!="cases"})
    if args.output:
        args.output.write_text(json.dumps(report,indent=2)+"\n")


if __name__=="__main__":
    main()
