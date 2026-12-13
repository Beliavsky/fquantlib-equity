"""Compare matched local-volatility and SLV early-exercise premiums."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile

import QuantLib as ql

SPOTS=[60.,80.,100.,120.,160.]
TIMES=[0.,.5,1.]
VOL=[[.255,.229,.205,.186,.175],[.274,.251,.230,.210,.195],[.284,.265,.246,.229,.216]]
KNOTS=[50,56,62,68,74,80,86,90,94,98,100,102,106,110,114,120,126,132,140,150,165]
DATES=[91,182,274]


def run(exe,r,q,contracts,seed,grid,rho=-.6,*,steps=120,paths=65536):
    def row(x):
        return " ".join(map(str,x))
    with tempfile.TemporaryDirectory() as tmp:
        inp=Path(tmp)/"input.txt"
        inp.write_text("\n".join([
            row([3,5,len(KNOTS),len(contracts),len(DATES),steps,paths,64,seed,*grid]),
            row([100,1,r,q,.04,1.7,.045,.35,rho]),row(TIMES),row(SPOTS),*(row(x) for x in VOL),row(KNOTS),
            row([d/365 for d in DATES]),*(row(c) for c in contracts)])+"\n",encoding="ascii")
        p=subprocess.run([exe,str(inp)],capture_output=True,text=True,timeout=180)
    if p.returncode:
        raise RuntimeError(p.stderr + p.stdout[:400])
    assert p.stdout.startswith("# calibration_status=0"),p.stdout[:400]
    data=[{key:float(value) for key,value in x.items()} for x in
          csv.DictReader([y for y in p.stdout.splitlines() if not y.startswith("#")])]
    assert len(data)==len(contracts) and all(x["status"]==0 for x in data),data
    return data


def reference_engine(r,q):
    d=ql.Date(15,1,2026)
    ql.Settings.instance().evaluationDate=d
    dc=ql.Actual365Fixed()
    rates=ql.YieldTermStructureHandle(ql.FlatForward(d,r,dc))
    yields=ql.YieldTermStructureHandle(ql.FlatForward(d,q,dc))
    spot=ql.QuoteHandle(ql.SimpleQuote(100.))
    vol=ql.BlackVolTermStructureHandle(ql.BlackConstantVol(d,ql.NullCalendar(),.24,dc))
    mat=ql.Matrix(len(SPOTS),len(TIMES))
    for i,row in enumerate(VOL):
        for j,v in enumerate(row):
            mat[j][i]=v
    lv=ql.FixedLocalVolSurface(d,TIMES,SPOTS,mat,dc)
    p=ql.GeneralizedBlackScholesProcess(spot,yields,rates,vol,ql.LocalVolTermStructureHandle(lv))
    fd=ql.FdBlackScholesVanillaEngine(p,600,1000,2,ql.FdmSchemeDesc.Douglas(),True)
    return d, fd


def refs(r,q,contracts):
    d, fd = reference_engine(r,q)
    ex=[ql.EuropeanExercise(d+365),ql.BermudanExercise([d+x for x in [*DATES,365]])]
    final=[]
    for side,k in contracts:
        pair=[]
        for e in ex:
            option=ql.VanillaOption(ql.PlainVanillaPayoff(ql.Option.Call if side=='C' else ql.Option.Put,k),e)
            option.setPricingEngine(fd)
            pair.append(option.NPV())
        final.append(pair)
    return final


def main():
    assert ql.__version__=="1.41"
    exe=str(Path(sys.argv[1]).resolve())
    print("case,side,strike,local_euro,slv_euro,euro_gap,local_prem,slv_prem,gap,grid_move,seed_move,ref_lv_premium_error",
          flush=True)
    for name,r,q,contracts in [
            ("put_carry",.08,.02,[("P",93.),("P",100.),("P",107.)]),
            ("call_carry",.02,.08,[("C",93.),("C",100.),("C",107.)])]:
        base=run(exe,r,q,contracts,71,(288,96,400,288))
        fine=run(exe,r,q,contracts,71,(480,144,640,480))
        alternate=run(exe,r,q,contracts,111,(480,144,640,480))
        ref=refs(r,q,contracts)
        for (side,k),a,b,c,(ref_e,ref_b) in zip(contracts,base,fine,alternate,ref,strict=True):
            grid=abs(b["premium_gap"]-a["premium_gap"])
            seed=abs(b["premium_gap"]-c["premium_gap"])
            prem_error=abs(b["local_premium"]-(ref_b-ref_e))
            assert abs(b["local_european"]-ref_e)<.003
            assert abs(b["local_bermudan"]-ref_b)<.004
            assert abs(b["european_gap"])<.045 and abs(c["european_gap"])<.045
            assert grid<.008 and seed<.015, (name,k,grid,seed)
            assert abs(b["european_gap"]+b["premium_gap"]-(b["slv_bermudan"]-b["local_bermudan"]))<1e-12
            print(f"{name},{side},{k:g},"+
                  ",".join(f"{x:.7f}" for x in [b["local_european"],b["slv_european"],b["european_gap"],
                    b["local_premium"],b["slv_premium"],b["premium_gap"],grid,seed,prem_error]),flush=True)


if __name__=="__main__":
    main()
