"""QuantLib 1.41 comparisons and an independent absorbed-normal mixture."""
import argparse
import csv
from io import StringIO
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import numpy as np
from scipy.special import ndtr, ndtri
from scipy.stats import qmc
import QuantLib as ql


def references():
    for p in [(2.5,.5,.45,-.40,1e-4),(1.,.7,.35,-.60,1e-5),
              (9.,.2,.30,.25,1e-5),(.39,.9,.50,-.20,1e-5),
              (10.,.3,.60,-.70,1e-5)]:
        for strike in [80.,100.,120.]:
            for side in [-1,1]:
                yield p, (side,100.,strike,365,.04,[])
        for side in [-1,1]:
            yield p,(side,100.,100.,365,.09,[91,182,273])


def quantlib(spec,case):
    a,b,nu,rho,eps=spec
    side,f,k,days,r,dates=case
    today=ql.Date(4,3,2025)
    ql.Settings.instance().evaluationDate=today
    curve=ql.YieldTermStructureHandle(ql.FlatForward(today,r,ql.Actual365Fixed()))
    end=today+days
    ex=ql.BermudanExercise([today+d for d in dates]+[end]) if dates else ql.EuropeanExercise(end)
    opt=ql.VanillaOption(ql.PlainVanillaPayoff(ql.Option.Call if side==1 else ql.Option.Put,k),ex)
    opt.setPricingEngine(ql.FdSabrVanillaEngine(f,a,b,nu,rho,curve,230,540,101,2,1.25,eps))
    return opt.NPV()


def panel(cases,steps):
    lines=[" ".join(map(str,(len(cases),*steps)))]
    for (a,b,nu,rho,_),(side,f,k,days,r,dates) in cases:
        lines.append(" ".join(map(str,(side,f,k,days/365,r,a,b,nu,rho,len(dates)))))
        lines.extend(str(d/365) for d in dates)
    return "\n".join(lines)+"\n"


def compare(exe,cases,steps):
    with TemporaryDirectory() as temp:
        f=Path(temp)/"cases.txt"
        f.write_text(panel(cases,steps),encoding="ascii")
        p=run([exe,f],check=True,capture_output=True,text=True)
    rows=list(csv.DictReader(StringIO(p.stdout)))
    assert len(rows)==len(cases)
    assert all(r["status"]=="ok" for r in rows),rows
    return np.array([float(r["price"]) for r in rows])


def mixture(n_power,steps,seed):
    # At beta=rho=0, conditional on the volatility path, the driftless
    # forward is absorbed Brownian motion with total variance integral A^2.
    # Reflection gives its exact European prices conditional on that clock.
    a,nu,t,f,k,r=.5,.3,1.,1.,1.,.04
    z=ndtri(qmc.Sobol(d=steps,scramble=True,seed=seed).random_base2(n_power))
    times=np.arange(1,steps+1)*t/steps
    clocks=a*a*np.exp(2*nu*np.cumsum(z,axis=1)*np.sqrt(t/steps)-nu*nu*times)
    v=(.5*a*a+clocks[:,:-1].sum(axis=1)+.5*clocks[:,-1])*t/steps
    sd=np.sqrt(v)
    def call(x):
        d=(x-k)/sd
        return (x-k)*ndtr(d)+sd*np.exp(-.5*d*d)/np.sqrt(2*np.pi)
    return np.exp(-r*t)*np.mean(call(f)-call(-f))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("exe",type=lambda x:Path(x).resolve())
    ap.add_argument("--fixture",type=Path)
    args=ap.parse_args()
    cases=list(references())
    if args.fixture:
        args.fixture.write_text(panel(cases[:8],(280,72,190,6)),encoding="ascii")
    got=compare(args.exe,cases,(320,80,220,6))
    ql_prices=np.array([quantlib(*x) for x in cases])
    eps=np.abs(got-ql_prices)
    for label,mask in [
        ("European",np.array([not c[1][-1] for c in cases])),
        ("Bermudan",np.array([bool(c[1][-1]) for c in cases])),
    ]:
        error=eps[mask]
        max_i=np.nonzero(mask)[0][error.argmax()]
        print(f"{label} QuantLib {ql.__version__}: {len(error)} prices, maximum error {max(error):.7g}; "
              f"{cases[max_i]}, native {got[max_i]:.8f}, reference {ql_prices[max_i]:.8f}",flush=True)
        assert max(error)<.05
    target=[((.5,0.,.3,0.,1e-4),(1,1.,1.,365,.04,[]))]
    ours=compare(args.exe,target,(340,84,240,6))[0]
    oracle=np.array([mixture(14,64,320+i) for i in range(6)])
    error=abs(ours-oracle.mean())
    print(f"Absorbing beta=rho=0: native {ours:.8f}; independent clock mixture "
          f"{oracle.mean():.8f}, scrambled SE {oracle.std(ddof=1)/np.sqrt(len(oracle)):.3g}",flush=True)
    assert error<.0015


if __name__=="__main__":
    main()
