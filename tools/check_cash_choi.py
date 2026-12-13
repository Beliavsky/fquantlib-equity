"""Compare the native cash-dividend Choi port to QuantLib and signed-stock quadrature."""
import argparse
import csv
from dataclasses import asdict, dataclass
import io
import json
from math import exp, log, pi, sqrt
from pathlib import Path
import subprocess
import tempfile
from time import perf_counter

import QuantLib as ql
from scipy.integrate import quad
from scipy.special import ndtr


@dataclass(frozen=True)
class Case:
    side: int
    s: float
    k: float
    days: int
    r: float
    q: float
    vol: float
    divs: tuple
    escrowed: bool = False


def panel(exe,cases,effort=10,budget=2000,repeat=1):
    lines=[f"{len(cases)*repeat} {effort} {budget}"]
    rows=[]
    for c in cases:
        rows.append(f"{c.side} {int(c.escrowed)} {c.s} {c.k} {c.days/365:.17g} {c.r} {c.q} {c.vol} {len(c.divs)}")
        rows.extend(f"{d/365:.17g} {a}" for d,a in c.divs)
    lines+=rows*repeat
    start=perf_counter()
    r=subprocess.check_output([exe],input="\n".join(lines)+"\n",text=True)
    elapsed=perf_counter()-start
    results=list(csv.DictReader(io.StringIO(r)))
    assert len(results)==repeat*len(cases) and all(int(x["status"])==0 for x in results), r[:1000]
    return [(float(r["price"]),int(r["nodes"])) for r in results],elapsed


def upstream(c):
    day=ql.Date(1,1,2025)
    ql.Settings.instance().evaluationDate=day
    dc=ql.Actual365Fixed()
    s=ql.QuoteHandle(ql.SimpleQuote(c.s))
    r,q=[ql.YieldTermStructureHandle(ql.FlatForward(day,x,dc)) for x in (c.r,c.q)]
    v=ql.BlackVolTermStructureHandle(ql.BlackConstantVol(day,ql.NullCalendar(),c.vol,dc))
    process=ql.BlackScholesMertonProcess(s,q,r,v)
    side=ql.Option.Call if c.side==1 else ql.Option.Put
    instrument=ql.VanillaOption(ql.PlainVanillaPayoff(side,c.k),ql.EuropeanExercise(day+c.days))
    divs=ql.DividendVector([day+d for d,a in c.divs],[a for d,a in c.divs])
    mode=ql.CashDividendEuropeanEngine.Escrowed if c.escrowed else ql.CashDividendEuropeanEngine.Spot
    instrument.setPricingEngine(ql.CashDividendEuropeanEngine(process,divs,mode))
    return instrument.NPV()


def quadrature(c,floor=False):
    """Risk-neutral stock jumps; condition only on the last paid dividend."""
    t=c.days/365
    divs=sorted((d/365,a) for d,a in c.divs if 0<=d<=c.days and a>0)
    def rec(j,time,spot):
        if j==len(divs):
            dt=t-time
            f=spot*exp((c.r-c.q)*dt)
            sd=c.vol*sqrt(dt)
            if f<=0 or c.k==0 or sd==0:
                return exp(-c.r*dt)*max(0.,c.side*(f-c.k))
            d1=log(f/c.k)/sd+sd/2
            return exp(-c.r*dt)*c.side*(f*ndtr(c.side*d1)-c.k*ndtr(c.side*(d1-sd)))
        d,a=divs[j]
        earlier=d-time
        drift=(c.r-c.q-c.vol*c.vol/2)*earlier
        sd=c.vol*sqrt(earlier)
        def continuation(before):
            after=before-a
            return rec(j+1,d,max(after,0) if floor else after)
        if sd==0:
            return exp(-c.r*earlier)*continuation(spot*exp(drift))
        points=[]
        root=(log(a/spot)-drift)/sd if spot>0 else 99.
        if -10<root<10:
            points.append(root)
        f=lambda z: continuation(spot*exp(drift+sd*z))*exp(-z*z/2)/sqrt(2*pi)
        return exp(-c.r*earlier)*quad(f,-10,10,points=points,epsabs=3e-10,limit=180)[0]
    return rec(0,0,c.s)


def fd_run(exe,cases,nx=620,nt=660,repeat=1):
    lines=[f"{len(cases)*repeat} {nx} {nt}"]
    rows=[]
    for c in cases:
        rows.append(f"{c.side} 0 {c.s} {c.k} {c.days/365:.17g} {c.r} {c.q} {c.vol} {len(c.divs)} 0 -1")
        rows.extend(f"{d/365:.17g} {a}" for d,a in c.divs)
    with tempfile.TemporaryDirectory() as d:
        f=Path(d)/"panel.txt"
        f.write_text("\n".join(lines+rows*repeat)+"\n")
        start=perf_counter()
        s=subprocess.check_output([exe,str(f)],text=True,stderr=subprocess.PIPE)
        elapsed=perf_counter()-start
    out=list(csv.DictReader(io.StringIO(s)))
    assert len(out)==len(cases)*repeat and all(x["price_status"]=="ok" for x in out),s[:500]
    return [float(r["spot_jump_price"]) for r in out],elapsed


def run(exe,fd):
    cases=[]
    for n in (0,1,2,4,6):
        divs=((91,3.),(183,4.),(274,3.),(365,5.),(456,4.),(520,4.))[:n]
        for k in (65.,85.,100.,115.,135.):
            for v in (.15,.30,.55):
                for side in (-1,1):
                    cases.append(Case(side,100.,k,548,.035,.012,v,divs))
    for divs in [((0,8.),),((365,8.),),((90,3.),(190,4.))]:
        for k in (80.,100.,120.):
            for side in (-1,1):
                for escrow in (False,True):
                    cases.append(Case(side,100.,k,365,.03,.01,.24,divs,escrow))
    native,_=panel(exe,cases)
    ql_rows=[]
    for c,(p,nodes) in zip(cases,native,strict=True):
        q=upstream(c)
        ql_rows.append(dict(case=asdict(c),native=p,quantlib=q,nodes=nodes))
    max_ql=max(abs(x["native"]-x["quantlib"]) for x in ql_rows)
    assert max_ql<2.e-6, max_ql
    exact_cases=[Case(side,100.,k,365,.03,.01,v,divs)
                 for side in (-1,1) for k in (80.,100.,120.) for v in (.24,.48)
                 for divs in (((182,8.),),((91,4.),(274,7.)))]
    exact,_=panel(exe,exact_cases)
    fine,_=panel(exe,exact_cases,effort=24,budget=12000)
    qr=[]
    for c,(p,nodes),(pf,nf) in zip(exact_cases,exact,fine,strict=True):
        q=quadrature(c)
        qr.append(dict(case=asdict(c),native=p,tight=pf,reference=q,nodes=nodes,tight_nodes=nf))
    assert max(abs(x["native"]-x["reference"]) for x in qr)<.003
    assert max(abs(x["tight"]-x["reference"]) for x in qr)<2.e-6
    stress=[Case(side,65.,60.,365,.03,.01,.40,((180,45.),)) for side in (-1,1)]
    values,_=panel(exe,stress)
    floor=[dict(case=asdict(c),native=p,signed=quadrature(c),floor=quadrature(c,True))
           for c,(p,_) in zip(stress,values,strict=True)]
    assert abs(floor[0]["signed"]-floor[0]["floor"])>.1
    assert abs(floor[1]["signed"]-floor[1]["floor"])<1.e-10
    out=dict(max_ql_error=max_ql,quantlib=ql_rows,quadrature=qr,floor_stress=floor)
    if fd:
        strip=[Case(side,100.,k,548,.035,.012,.24,((91,3.),(183,4.),(274,3.),(365,5.)))
               for k in range(60,141,4) for side in (-1,1)]
        ps,choi_seconds=panel(exe,strip,repeat=10)
        fine,tfd=fd_run(fd,strip)
        coarse,_=fd_run(fd,strip,350,420)
        out["fd_strip"]=dict(choi_seconds=choi_seconds/10,fd_seconds=tfd,
                              cases=[dict(case=asdict(c),choi=v,choi_nodes=n,fd_fine=f,fd_coarse=b)
                                     for c,(v,n),f,b in zip(strip,ps[:len(strip)],fine,coarse,strict=True)])
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("exe",type=Path)
    p.add_argument("--fd",type=Path)
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    if ql.__version__!="1.44":
        raise SystemExit("Requires QuantLib 1.44")
    x=run(str(a.exe.resolve(strict=True)),str(a.fd.resolve(strict=True)) if a.fd else None)
    print(f'QuantLib max gap {x["max_ql_error"]:.7g}; quadrature max default / tight '
          f'{max(abs(r["native"]-r["reference"]) for r in x["quadrature"]):.7g} / '
          f'{max(abs(r["tight"]-r["reference"]) for r in x["quadrature"]):.7g}')
    if a.output:
        a.output.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
