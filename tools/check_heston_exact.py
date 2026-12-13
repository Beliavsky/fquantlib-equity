"""Check Broadie-Kaya quantiles and compare terminal simulation to QE-M."""
import argparse
import csv
from dataclasses import dataclass
import io
import json
from math import exp, pi, sqrt
from pathlib import Path
import subprocess
from time import perf_counter

import numpy as np
import QuantLib as ql
from scipy.integrate import quad
from scipy.special import hyp0f1, ndtr, ndtri
from scipy.stats import ncx2, qmc


@dataclass(frozen=True)
class Case:
    v: float
    dt: float
    kappa: float
    theta: float
    sigma: float
    rho: float


def draw(exe,c,u,spot=100.,carry=.02):
    # u rows: uniform for endpoint, uniform for integral, spot Gaussian.
    text="".join(f"{spot} {c.v} {c.dt} {carry} {c.kappa} {c.theta} {c.sigma} "
                 f"{c.rho} {a:.17g} {b:.17g} {z:.17g}\n" for a,b,z in u)
    r=subprocess.run([exe],input=text,capture_output=True,text=True,check=True)
    rows=list(csv.DictReader(io.StringIO(r.stdout)))
    if len(rows)!=len(u):
        raise ValueError("Incorrect native output length")
    failed=[(k,r["status"]) for k,r in enumerate(rows) if int(r["status"])!=0]
    if failed:
        raise RuntimeError(f"Unpriced transitions: {failed[:10]}")
    return np.array([[float(r[x]) for x in ("spot","variance","integrated_variance","terms")] for r in rows])


def variance(c,p):
    scale=c.sigma**2*(-np.expm1(-c.kappa*c.dt))/(4*c.kappa)
    return scale*ncx2.ppf(p,4*c.kappa*c.theta/c.sigma**2,c.v*exp(-c.kappa*c.dt)/scale)


def scipy_cdf(c,v1,x):
    # Independent sine-integral inversion (not the native cosine expansion).
    def kernels(z):
        h=z*c.dt/2
        return h/np.sinh(h),h/np.tanh(h)
    b0,c0=kernels(c.kappa)
    shape=2*c.kappa*c.theta/c.sigma**2
    z0=4*sqrt(c.v*v1)/(c.sigma**2*c.dt)
    denom=hyp0f1(shape,(z0*b0/2)**2)
    def phi(u):
        g=np.sqrt(c.kappa**2-2j*c.sigma**2*u)
        b,ch=kernels(g)
        # Not using native mode-centered weights or its Chernoff cutoff.
        h=g*c.dt/2
        logb=np.log(2*h/(1-np.exp(-2*h)))-h
        return (np.exp(shape*(logb-np.log(b0))+2*(c.v+v1)/(c.sigma**2*c.dt)*(c0-ch))
                *hyp0f1(shape,(z0*b/2)**2)/denom)
    u=10/c.dt
    while abs(phi(u))/u>1.e-13:
        u*=2
        if u>1e7: raise ValueError("Reference cutoff budget")
    g=lambda y: np.sinc(y*x/pi)*phi(y).real*x*(2/pi)
    def run(end):
        return quad(g,0,end,epsabs=1.e-10,epsrel=1.e-10,limit=2500)[0]
    a,b=run(u),run(1.5*u)
    assert abs(a-b)<2e-8
    return b


def ql_transition(c,u,w,normal):
    day=ql.Date(1,1,2025)
    r=ql.YieldTermStructureHandle(ql.FlatForward(day,.02/c.dt,ql.Actual365Fixed()))
    q=ql.YieldTermStructureHandle(ql.FlatForward(day,0.,ql.Actual365Fixed()))
    s=ql.QuoteHandle(ql.SimpleQuote(100.))
    p=ql.HestonProcess(r,q,s,c.v,c.kappa,c.theta,c.sigma,c.rho,ql.HestonProcess.BroadieKayaExactSchemeLobatto)
    return list(p.evolve(0.,ql.Array([100.,c.v]),c.dt,ql.Array([normal,ndtri(u),ndtri(w)])))


def quantile_test(exe):
    cases=[
        Case(.04,1,1.5,.04,.5,-.65), Case(.04,.25,2,.04,.2,-.4),
        Case(.09,.5,1.2,.07,.55,.3), Case(.04,1,.5,.04,.7,-.8),
        Case(0.,.5,2,.04,.35,0.), Case(.025,2,.9,.1,.4,.95)
    ]
    out=[]
    for i,c in enumerate(cases):
        us=[(.06,.12,-.8),(.50,.50,0.),(.94,.91,.9)]
        for (u,w,z), row in zip(us,draw(exe,c,us),strict=True):
            s,v,x,n=row
            ref_v=variance(c,u)
            ref_cdf=scipy_cdf(c,v,x)
            assert abs(v-ref_v)<2e-10, (c,v,ref_v)
            assert abs(ref_cdf-w)<4e-8,(c,w,ref_cdf)
            xi=c.rho/c.sigma*(v-c.v-c.kappa*c.theta*c.dt+c.kappa*x)
            ref_s=100*exp(.02-x/2+xi+sqrt((1-c.rho**2)*x)*z)
            assert abs(s-ref_s)<1e-10
            oracle=None
            if i in (0,1,2,5) and u==.5:
                oracle=ql_transition(c,u,w,z)
                assert abs(v-oracle[1])<2e-9
                assert abs(s-oracle[0])<.025
            out.append(dict(model=c.__dict__,uniforms=[u,w],spot_normal=z,spot=s,variance=v,
                            integrated_variance=x,scipy_cdf=ref_cdf,scipy_variance=ref_v,
                            terms=int(n),quantlib_lobatto=oracle))
    return out


def native_fourier(exe,c,side,k):
    x=f"{side} 100 {k} {c.dt} .03 .01 {c.v} {c.kappa} {c.theta} {c.sigma} {c.rho}\n"
    row=next(csv.DictReader(subprocess.check_output([exe],input=x,text=True).splitlines()))
    assert int(row["status"])==0
    return float(row["price"])


def qe_mc(exe,c,side,k,steps):
    x=["C" if side==1 else "P",100,k,c.dt,.03,.01,c.v,c.kappa,c.theta,c.sigma,c.rho,
       "--steps="+str(steps),"--paths=524288","--seed=42"]
    raw=subprocess.check_output([exe,*map(str,x)],text=True)
    row=next(csv.DictReader(raw.splitlines()))
    return dict(steps=steps,price=float(row["price"]),se=float(row["standard_error"]))


def bias_test(exe,qe,fourier,power=9):
    c=Case(.04,1,.5,.04,.7,-.8)
    strikes=[(1,100),(1,115),(-1,90)]
    timer=perf_counter()
    ns=8
    reps=[]
    ms=[]
    means=[]
    for seed in range(ns):
        u=qmc.Sobol(2,scramble=True,seed=1931+seed).random_base2(power)
        row=draw(exe,c,np.column_stack([u,np.zeros(len(u))]))
        s,v,iv,n=row.T
        # S(Z=0) is the conditional lognormal median; integrate the last
        # Gaussian analytically and report variation across independent scrambles.
        sd=np.sqrt((1-c.rho**2)*iv)
        f=s*np.exp(sd**2/2)
        f0=100*exp(.02*c.dt)
        means.append([np.mean(f)/f0,np.mean(v),np.mean(iv)])
        d=exp(-.03*c.dt)
        prices=[]
        for side,k in strikes:
            d1=np.log(f/k)/sd+sd/2
            prices.append(d*np.mean(side*(f*ndtr(side*d1)-k*ndtr(side*(d1-sd)))))
        reps.append(prices)
        ms.extend(n.tolist())
    reps=np.array(reps)
    clock=perf_counter()-timer
    info=[]
    for (side,k),p in zip(strikes,reps.T,strict=True):
        ref=native_fourier(fourier,c,side,k)
        mean,se=np.mean(p),np.std(p,ddof=1)/sqrt(ns)
        assert abs(mean-ref)<max(6*se,.01), (side,k,mean,se,ref)
        qes=[qe_mc(qe,c,side,k,n) for n in (1,4,16)]
        info.append(dict(side=side,strike=k,analytic=ref,exact_rqmc_price=mean,exact_rqmc_se=se,qe_m=qes))
    a=np.array(means)
    return dict(model=c.__dict__,scrambles=ns,paths_per_scramble=2**power,seconds=clock,
                cos_terms_median=float(np.median(ms)),cos_terms_max=int(max(ms)),
                moment_means=np.mean(a,axis=0).tolist(),moment_se=(np.std(a,axis=0,ddof=1)/sqrt(ns)).tolist(),prices=info)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("exact",type=Path)
    p.add_argument("--qe",type=Path)
    p.add_argument("--fourier",type=Path)
    p.add_argument("--output",type=Path)
    p.add_argument("--power",type=int,default=9)
    a=p.parse_args()
    if ql.__version__!="1.44":
        raise SystemExit("QuantLib 1.44 required")
    exact=str(a.exact.resolve(strict=True))
    x=dict(quantile_checks=quantile_test(exact))
    print("Independent conditional CDF max residual",
          max(abs(r["scipy_cdf"]-r["uniforms"][1]) for r in x["quantile_checks"]),flush=True)
    if a.qe and a.fourier:
        x["bias"]=bias_test(exact,str(a.qe.resolve(strict=True)),str(a.fourier.resolve(strict=True)),a.power)
        print(json.dumps(x["bias"],indent=2))
    if a.output:
        a.output.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
