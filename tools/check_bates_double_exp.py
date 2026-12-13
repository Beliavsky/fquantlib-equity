"""Compare the native strip to QuantLib C++ and exact Poisson thinning mixtures."""
import argparse
import csv
from io import StringIO
import math
from pathlib import Path
import subprocess

import numpy as np
from scipy.special import gamma, ndtr, roots_genlaguerre


def run(exe,text):
    p=subprocess.run([str(Path(exe).resolve())],input=text,text=True,capture_output=True,check=True,timeout=180)
    return list(csv.DictReader(StringIO(p.stdout)))


def encode(cases,options,native):
    lines=[]
    for s,days,r,q,v,kappa,theta,sig,rho,lam,up,down,p in cases:
        t=days/365 if native else days
        f=s*math.exp((r-q)*days/365)
        lines.append([len(options),s,t,r,q,v,kappa,theta,sig,rho,lam,up,down,p])
        lines.extend([side,k*f] for side,k in options)
    return ''.join(' '.join(map(str,row))+'\n' for row in lines)


def black_call(f,k,sd):
    d=np.log(f/k)/sd+sd/2
    return f*ndtr(d)-k*ndtr(d-sd)


def poisson_gamma(mean,avg,nodes,cap=48):
    # No jump size if no events. For a positive count the sum of exponentials
    # is gamma; include the Poisson probability times that gamma's weights.
    mass=math.exp(-mean)
    yield np.array([0.]),np.array([mass])
    for n in range(1,cap+1):
        mass*=mean/n
        if mass<1e-20 and n>mean+10:
            break
        if mass==0:
            continue
        x,w=roots_genlaguerre(nodes,n-1)
        yield avg*x,mass*w/gamma(n)


def mixture(case,side,k,nodes):
    s,days,r,q,v,kappa,theta,sig,rho,lam,up,down,p=case
    assert sig==0
    t=days/365
    w=-math.expm1(-kappa*t)/(kappa*t) if kappa else 1
    sd=math.sqrt(t*(w*v+(1-w)*theta))
    f=s*math.exp((r-q)*t)
    df=math.exp(-r*t)
    comp=p*up/(1-up)-(1-p)*down/(1+down)
    base=f*math.exp(-t*lam*comp)
    mu,md=t*lam*p,t*lam*(1-p)
    value=0.
    means=0.
    down_table=list(poisson_gamma(md,down,nodes))
    for a,wa in poisson_gamma(mu,up,nodes):
        for b,wb in down_table:
            fx=base*np.exp(a[:,None]-b[None,:])
            value+=wa@black_call(fx,k,sd)@wb
            means+=wa@fx@wb
    assert abs(means-f)<5e-10
    return df*(value if side==1 else value-f+k)


def main():
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('native',type=Path)
    cli.add_argument('quantlib_oracle',type=Path)
    cli.add_argument('--write-fixture',type=Path)
    args=cli.parse_args()
    cases=[
        (100.,days,r,q,v,k,tv,sig,rho,lam,up,down,p)
        for v,k,tv,sig,rho,lam,up,down,p,r,q in (
            (.04,1.6,.035,.42,-.55,1.6,.08,.23,.25,.04,.01),
            (.016,.52,.062,.85,-.78,1.1,.14,.12,.57,.025,.012),
            (.07,1.1,.04,.48,.6,.7,.18,.24,.45,-.005,.015),
            (.04,2.4,.05,.27,-.12,.9,.11,.28,0.,.035,0.),
            (.035,1.3,.062,.52,.1,.65,.19,.08,1.,.03,.013),
        )
        for days in (14,90,365,1095)
    ]
    opts=[(side,k) for k in (.65,.85,1.,1.15,1.45) for side in (1,-1)]
    body=encode(cases,opts,True)
    if args.write_fixture:
        args.write_fixture.write_text(encode(cases[:1],opts,True),encoding='ascii')
    a=run(args.native,body)
    b=run(args.quantlib_oracle,encode(cases,opts,False))
    assert len(a)==len(b)==len(cases)*len(opts)
    abs_errors=[]
    for x,y in zip(a,b,strict=True):
        assert x['status']=='0' and (x['strip'],x['row'])==(y['strip'],y['row']),(x,y)
        assert x['strip_scalar_fallbacks']=='0',x
        abs_errors.append(abs(float(x['price'])-float(y['price'])))
    print(f'{len(abs_errors)} QuantLib C++ prices: max absolute error {max(abs_errors):.9g}',flush=True)
    assert max(abs_errors)<3.e-6
    dcases=[
        (100.,d,.035,.01,.04,1.6,.025,0.,-.6,lam,u,v,p)
        for d in (30,180,730)
        for lam,u,v,p in ((1.3,.07,.18,.26),(.8,.12,.3,0.),(1.7,.09,.14,1.))
    ]
    dopts=[(side,k) for k in (.78,1.,1.27) for side in (1,-1)]
    vals=run(args.native,encode(dcases,dopts,True))
    errors=[]
    for i,case in enumerate(dcases):
        f=case[0]*math.exp((case[2]-case[3])*case[1]/365)
        for j,(side,k) in enumerate(dopts):
            row=vals[i*len(dopts)+j]
            ref=mixture(case,side,k*f,80)
            coarse=mixture(case,side,k*f,64)
            assert row['status']=='0',(row,case)
            err=abs(float(row['price'])-ref)
            errors.append(err)
            assert err<3.e-7+2*abs(ref-coarse),(case,side,k,ref,coarse,row)
    print(f'{len(errors)} independent Poisson/gamma prices: max absolute error {max(errors):.9g}')


if __name__=='__main__':
    main()
