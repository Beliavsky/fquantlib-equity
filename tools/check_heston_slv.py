"""Compare supplied-leverage finite differences to QuantLib 1.41."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import QuantLib as ql

TIMES = [0.,.5,1.]
SPOTS = [60.,80.,100.,120.,160.]
LEV = [[1.24,1.16,1.04,.96,.90],[1.18,1.10,1.02,.98,.93],[1.10,1.06,1.,.99,.97]]
P = [.04,1.5,.045,.45,-.65]
S,R,Q = 100.,.04,.025
STRIKES = [85.,100.,115.]


def run(exe,days,ex,pars,grid):
    options = [(side,k) for k in STRIKES for side in "CP"]
    with tempfile.TemporaryDirectory() as folder:
        f = Path(folder)/"strip.txt"
        lines = [f"{len(options)} 3 5 {len(ex)} "+" ".join(map(str,grid)),
                 " ".join(map(str,[S,days/365,R,Q,*pars])),
                 " ".join(map(str,TIMES)), " ".join(map(str,SPOTS))]
        lines += [" ".join(map(str,row)) for row in LEV]
        if ex:
            lines.append(" ".join(str(x/365) for x in ex))
        lines += [f"{s} {k}" for s,k in options]
        f.write_text("\n".join(lines)+"\n",encoding="ascii")
        data=list(csv.DictReader(subprocess.check_output([exe,str(f)],text=True).splitlines()))
    assert len(data)==len(options)
    assert all(int(row["status"])==0 for row in data),data
    return [float(r["price"]) for r in data]


def quantlib(days,ex,pars,res):
    calc=ql.Date(15,1,2026)
    ql.Settings.instance().evaluationDate=calc
    dc=ql.Actual365Fixed()
    rf=ql.YieldTermStructureHandle(ql.FlatForward(calc,R,dc))
    div=ql.YieldTermStructureHandle(ql.FlatForward(calc,Q,dc))
    spot=ql.QuoteHandle(ql.SimpleQuote(S))
    matrix=ql.Matrix(len(SPOTS),len(TIMES))
    for i,row in enumerate(LEV):
        for j,val in enumerate(row):
            matrix[j][i]=val
    lev=ql.FixedLocalVolSurface(calc,TIMES,SPOTS,matrix,dc)
    assert abs(lev.localVol(.25,90.)-1.08)<1e-14
    process=ql.HestonProcess(rf,div,spot,*pars)
    model=ql.HestonModel(process)
    engine=ql.FdHestonVanillaEngine(model,*res,0,ql.FdmSchemeDesc.Hundsdorfer(),lev)
    exercise=ql.BermudanExercise([calc+x for x in [*ex,days]]) if ex else ql.EuropeanExercise(calc+days)
    out=[]
    for k in STRIKES:
        for side in [ql.Option.Call,ql.Option.Put]:
            opt=ql.VanillaOption(ql.PlainVanillaPayoff(side,k),exercise)
            opt.setPricingEngine(engine)
            out.append(opt.NPV())
    return out


def main():
    assert ql.__version__=="1.41"
    exe=str(Path(sys.argv[1]).resolve())
    maximum=0.
    for days,ex,pars in [(182,[],P),(365,[],P),(365,[91,273],P),
                         (182,[52,117],[.055,1.8,.055,.35,.55])]:
        observed=run(exe,days,ex,pars,(384,128,360))
        ref=quantlib(days,ex,pars,(400,400,150))
        error=max(abs(a-b) for a,b in zip(observed,ref,strict=True))
        maximum=max(maximum,error)
        print(f"{days} days, {len(ex)} early dates, rho={pars[-1]:g}: max difference {error:.8f}",flush=True)
        assert error<.012, (observed,ref)
        if not ex:
            for i,k in enumerate(STRIKES):
                parity=S*math.exp(-Q*days/365)-k*math.exp(-R*days/365)
                err=abs(observed[2*i]-observed[2*i+1]-parity)
                print(f"parity gap at {k:g}: {err:.8f}",flush=True)
                assert err<.008
    print(f"24 QuantLib comparisons, max difference {maximum:.8f}")


if __name__=="__main__":
    main()
