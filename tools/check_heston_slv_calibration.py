"""Compare the calibrated SLV strip with independent local-volatility prices."""
import csv
import math
from pathlib import Path
import re
import subprocess
import sys
import tempfile

import QuantLib as ql

TIMES=[0.,.5,1.]
SPOTS=[60.,80.,100.,120.,160.]
VOL=[[.255,.229,.205,.186,.175],[.274,.251,.230,.210,.195],[.284,.265,.246,.229,.216]]
QUERIES=[(s,k,t) for t in [.5,1.] for s,k in [('P',87.),('C',103.),('C',117.)]]


def target_prices():
    d=ql.Date(15,1,2026)
    ql.Settings.instance().evaluationDate=d
    dc=ql.Actual365Fixed()
    rf=ql.YieldTermStructureHandle(ql.FlatForward(d,.04,dc))
    div=ql.YieldTermStructureHandle(ql.FlatForward(d,.025,dc))
    s=ql.QuoteHandle(ql.SimpleQuote(100.))
    v=ql.BlackVolTermStructureHandle(ql.BlackConstantVol(d,ql.NullCalendar(),.23,dc))
    mat=ql.Matrix(len(SPOTS),len(TIMES))
    for i,row in enumerate(VOL):
        for j,value in enumerate(row):
            mat[j][i]=value
    ls=ql.FixedLocalVolSurface(d,TIMES,SPOTS,mat,dc)
    proc=ql.GeneralizedBlackScholesProcess(s,div,rf,v,ql.LocalVolTermStructureHandle(ls))
    engine=ql.FdBlackScholesVanillaEngine(proc,1000,1500,2,ql.FdmSchemeDesc.Douglas(),True)
    prices=[]
    for side,k,t in QUERIES:
        # Native verifier uses matching integer expiration days below.
        opt=ql.VanillaOption(ql.PlainVanillaPayoff(ql.Option.Call if side=='C' else ql.Option.Put,k),
                            ql.EuropeanExercise(d+round(365*t)))
        opt.setPricingEngine(engine)
        prices.append(opt.NPV())
    return prices


def native(exe,steps,paths,bins,seed,lag=0):
    knots=[50,56,62,68,74,80,86,90,94,98,100,102,106,110,114,120,126,132,140,150,165]
    def row(vals):
        return " ".join(map(str,vals))
    with tempfile.TemporaryDirectory() as folder:
        f=Path(folder)/"in.txt"
        f.write_text("\n".join([
            row([3,5,len(knots),len(QUERIES),steps,paths,bins,seed,lag,320,112,300]),
            "100 1 .04 .025 .04 1.7 .045 .35 -.6",
            row(TIMES),row(SPOTS),*(row(r) for r in VOL),row(knots),
            *(row([side,k,round(365*t)/365]) for side,k,t in QUERIES)])+"\n",encoding="ascii")
        proc=subprocess.run([exe,str(f)],capture_output=True,text=True,check=True,timeout=180)
    match=re.search(r"projection_status=0,wing_knots=(\d+),max_forward_relative_error=\s*(\S+)",proc.stdout)
    assert match,proc.stdout[:120]
    records=list(csv.DictReader([s for s in proc.stdout.splitlines() if not s.startswith("#")]))
    assert len(records)==len(QUERIES) and all(int(r["status"])==0 for r in records),records
    return [float(r["price"]) for r in records],int(match[1]),float(match[2])


def main():
    exe=str(Path(sys.argv[1]).resolve())
    assert ql.__version__=="1.41",ql.__version__
    target=target_prices()
    runs=[(32,16384,32,71,0),(120,65536,64,71,0),(120,65536,64,111,0),(32,16384,32,71,1)]
    for steps,paths,bins,seed,lag in runs:
        v,wings,forward_err=native(exe,steps,paths,bins,seed,lag)
        err=[native_price-ref for native_price,ref in zip(v,target,strict=True)]
        rms=math.sqrt(sum(e*e for e in err)/len(err))
        print(f"{steps} steps / {paths} paths / seed {seed} / left time {lag}: "
              f"RMSE={rms:.6f}, max={max(map(abs,err)):.6f}, forward rel error={forward_err:.6f}, "
              f"extended knots={wings}",flush=True)
        print("  signed prices minus local-vol target:",*[f"{e:+.6f}" for e in err],flush=True)
        assert max(map(abs,err)) < (.08 if lag else .035)
        assert forward_err<.004


if __name__=="__main__":
    main()
