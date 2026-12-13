"""Independent one-date Gaussian HW and unsplit two-state CIR references."""
import csv
from io import StringIO
import math
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr, roots_legendre

from check_cir_hw_compare import reference_match
from check_cir_equity import sparse_reference


def hw_reference(t, day, q, sig, p, k, side, order):
    lower, rate_var = reference_match(day,p)
    upper, maturity_var = reference_match(t,p)
    del rate_var
    a,rho = p[1],p[-1]
    def moments(tau):
        kf=lambda u:-math.expm1(-a*u)/a if a else u
        return kf(tau),quad(kf,0,tau)[0],quad(lambda u:kf(u)**2,0,tau)[0]
    b,h1,h2=moments(day)
    bt,_,ht2=moments(t)
    del bt
    bn,n1,n2=moments(t-day)
    eta=math.sqrt(maturity_var/ht2)
    vx=eta**2*(-math.expm1(-2*a*day)/(2*a) if a else day)
    cxI=.5*eta**2*b*b
    cov=cxI+rho*sig*eta*b
    v=day*sig**2+eta**2*h2+2*rho*sig*eta*h1
    v_next=(t-day)*sig**2+eta**2*n2+2*rho*sig*eta*n1
    z,weights=roots_legendre(order)
    z=9*z
    weights=9*weights*np.exp(-z*z/2)/math.sqrt(2*math.pi)
    mean=math.log(100/lower)-q*day-.5*v
    if vx>0:
        tilt=cov/math.sqrt(vx)
        x=-cxI+math.sqrt(vx)*z[:,None]
        share=np.exp(mean+tilt*z[:,None]+math.sqrt(max(0.,v-tilt**2))*z[None,:])
        bnd=upper/lower*np.exp(-.5*eta**2*(ht2-h2-n2)-bn*x)
    else:
        share=np.exp(mean+math.sqrt(v)*z)
        bnd=upper/lower
    f=share*np.exp(-q*(t-day))/bnd
    w=math.sqrt(v_next)
    d1=np.log(f/k)/w+w/2
    continuation=bnd*side*(f*ndtr(side*d1)-k*ndtr(side*(d1-w)))
    gap=np.maximum(0.,np.maximum(0.,side*(share-k))-continuation)
    return lower*(weights@gap@weights if vx>0 else gap@weights)


def run(exe,t,q,vol,p,dates,opts,grid=(448,124,460),train=45000,paths=340000,seed=48149):
    head=[100,t,q,vol,*p,*grid,1,train,paths,seed,len(dates),len(opts)]
    raw=[head,*([dates] if dates else []),*opts]
    body="".join(" ".join(map(str,row))+"\n" for row in raw)
    reply=subprocess.run([exe],input=body,text=True,capture_output=True,check=True,timeout=400)
    header,_,rest=reply.stdout.partition("side,strike_ratio")
    lines=list(csv.DictReader(StringIO("side,strike_ratio"+rest)))
    assert len(lines)==len(opts)
    assert all(int(row["cir_status"])==int(row["hw_status"])==0 for row in lines),reply.stdout
    parsed=[]
    for l in header.splitlines():
        if l.startswith("# exercise_time"):
            left,right=l.split(",")
            date,df=float(left.split("=")[1]),float(right.split("=")[1])
            assert abs(df-reference_match(date,p)[0])<5e-14
            parsed.append(date)
    assert np.allclose(parsed,dates,rtol=0,atol=1e-14)
    return [{k:float(v) for k,v in row.items()} for row in lines]


def main():
    exe=str(Path(sys.argv[1]).resolve())
    t,q,sig=2.,.01,.24
    opts=[(-1,.85),(-1,1.),(-1,1.15)]
    out=csv.writer(sys.stdout,lineterminator="\n")
    out.writerow(["panel","side","ratio","cir_premium","hw_premium","hw_mc_se",
                  "hw_gaussian_premium","cir_unsplit_or_deterministic_premium"])
    for name,p in [("deterministic",(.035,.7,.045,0.,0.)),
                   ("negative",(.035,.7,.045,.14,-.6)),
                   ("positive",(.035,.7,.045,.14,.6))]:
        rows=run(exe,t,q,sig,p,[1.],opts)
        for ix,(o,row) in enumerate(zip(opts,rows,strict=True)):
            side,ratio=o
            k=row["strike"]
            ref=hw_reference(t,1.,q,sig,p,k,side,384)
            alt=hw_reference(t,1.,q,sig,p,k,side,512)
            assert abs(ref-alt)<.002
            if p[3]==0.:
                cref=alt
            elif ix==1:
                v=sparse_reference(t,q,sig,p,side,k,(1.,),n=260,m=90,nt=200)
                e=sparse_reference(t,q,sig,p,side,k,(),n=260,m=90,nt=200)
                cref=v-e
            else:
                cref=None
            out.writerow([name,*o,row["cir_premium"],row["hw_premium"],row["hw_se"],alt,cref])
            sys.stdout.flush()
            assert abs(row["hw_premium"]-alt)<4*row["hw_se"]+.001,(name,row,alt)
            if cref is not None:
                assert abs(row["cir_premium"]-cref)<.004,(name,row,cref)
    p=(.035,.7,.045,.14,-.6)
    zero=run(exe,t,q,sig,p,[],opts,grid=(320,96,360),train=0,paths=2)
    assert all(r["cir_premium"]==r["hw_premium"]==r["hw_se"]==0 for r in zero)
    for r,o in zip(run(exe,t,q,sig,p,[.5,1.,1.5],opts),opts,strict=True):
        out.writerow(["multi_negative",*o,r["cir_premium"],r["hw_premium"],r["hw_se"],"",""])
        assert min(r["cir_premium"],r["hw_premium"])>=0

    p=(.025,.25,.04,.20,0.)
    df,_=reference_match(7.,p)
    nodiv=[(1,k*df/100) for k in (80.,100.,120.,150.)]
    rows=run(exe,7.,0.,.22,p,[3.5],nodiv,grid=(384,120,430),train=0,paths=620000)
    for o,row in zip(nodiv,rows,strict=True):
        ref=hw_reference(7.,3.5,0.,.22,p,row["strike"],1,384)
        alt=hw_reference(7.,3.5,0.,.22,p,row["strike"],1,512)
        out.writerow(["seven_year_no_dividend",*o,row["cir_premium"],row["hw_premium"],row["hw_se"],alt,0.])
        assert abs(alt-ref)<.0002 and alt>.002
        assert row["cir_premium"]==0.
        assert abs(row["hw_premium"]-alt)<4*row["hw_se"]+.00015,(o,row,alt)


if __name__=="__main__":
    main()
