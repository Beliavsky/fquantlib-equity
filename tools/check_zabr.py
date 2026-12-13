#!/usr/bin/env python3
"""Check ZABR short-expansion prices, independent ODE, and synthetic FD holdouts."""
import argparse
import io
import itertools
import json
import math
import subprocess
import tempfile
from pathlib import Path
import numpy as np
import QuantLib as ql
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares

LN=ql.ZabrShortMaturityLognormalSmileSection
NM=ql.ZabrShortMaturityNormalSmileSection
FD=ql.ZabrFullFdSmileSection


def run(exe, rows):
    data=''.join(' '.join(map(str,row))+'\n' for row in rows)
    res=subprocess.run([exe],input=data,capture_output=True,text=True,check=True)
    return np.loadtxt(io.StringIO(res.stdout),delimiter=',',skiprows=1,ndmin=2)


def reference_ln_vol(f,k,a,b,n,r,g):
    ell=math.log(f/k)
    if abs(ell)<1.e-15:
        return a*f**(b-1)
    # Numerically solve the original, unnormalized QuantLib ODE with DOP853.
    y=(ell if b==1 else -f**(1-b)*math.expm1((b-1)*ell)/(1-b))*a**(g-2)
    v=n*a**(1-g)
    def rhs(s,u):
        aa=1+((g-2)*v*s)**2+2*r*(g-2)*v*s
        bb=2*r*(1-g)*v+2*(1-g)*(g-2)*v*v*s
        cc=((1-g)*v)**2
        return (-bb*u+np.sqrt((bb*u)**2-4*aa*(cc*u*u-1)))/(2*aa)
    sol=solve_ivp(rhs,(0,y),[0.],method='DOP853',rtol=2.e-13,atol=1.e-14)
    assert sol.success
    return ell/(sol.y[0,-1]*a**(1-g))


def checks(exe):
    rows,ln,pb,pn,iv_oracle=[],[],[],[],[]
    for f,b,g,d in itertools.product((.03,1.,100.),(.3,.75,1.),(.6,.88,1.,1.35),(7,30,180,540)):
        params=[.23*f**(1-b),b,.6,-.55,g]
        t=d/365
        df=math.exp(-.043*t)
        bl=LN(t,f,params)
        no=NM(t,f,params)
        for k,cp in itertools.product(f*np.array([.7,.82,.95,1.,1.02,1.12,1.3]),(1,-1)):
            side=ql.Option.Call if cp==1 else ql.Option.Put
            rows.append([cp,f,k,t,df,*params])
            ln.append(bl.volatility(k))
            pb.append(bl.optionPrice(k,side,df))
            pn.append(no.optionPrice(k,side,df))
            if d==7 and cp==1:
                iv_oracle.append(reference_ln_vol(f,k,*params))
            else:
                iv_oracle.append(np.nan)
    a=run(exe,rows)
    assert np.all(a[:,:3]==0)
    err=float(max(abs(a[:,3]-ln)))
    be=float(max(abs(a[:,5]-pb)))
    ne=float(max(abs(a[:,6]-pn)))
    oe=float(np.nanmax(abs(a[:,3]-iv_oracle)))
    assert err<2.e-7 and be<1.e-5 and ne<1.e-5 and oe<5.e-11, (err,be,ne,oe)
    return dict(rows=len(rows),max_lognormal_vol_error=err,max_price_error_log=be,max_price_error_normal=ne,
                ode_cases=int(np.sum(np.isfinite(iv_oracle))),max_independent_ode_vol_error=oe)


def fd_compare(exe):
    # Normalize F to 1 for the QuantLib full-FD reference; it hard-caps the
    # alpha grid at 2. Keep K/F moderate and use exactly its specified nodes.
    # These are synthetic model targets, not a real-market or true error bound.
    k=np.array([.78,.84,.89,.92,.95,.98,1,1.02,1.05,1.08,1.11,1.16,1.22])
    interior=(k>=.92)&(k<=1.08)
    cp=np.where(k<1,-1,1)
    result=[]
    for days,g in itertools.product((30,90),(.6,1.,1.4)):
        t=days/365
        params=[.23,.7,.65,-.45,g]
        engine=FD(t,1.,params,k.tolist(),0)
        ref=np.array([engine.optionPrice(x,ql.Option.Call if side==1 else ql.Option.Put,1.) for x,side in zip(k,cp)])
        def prices(a,n,r,g):
            rows=[[c,1.,x,t,1.,a,.7,n,r,g] for c,x in zip(cp,k)]
            out=run(exe,rows)
            assert np.all(out[:,:3]==0)
            return out[:,5]
        p=prices(params[0],params[2],params[3],g)
        methods=[]
        for gamma in (g,1.):
            if methods and gamma==g:
                methods.append(methods[0].copy())
                continue
            fit=least_squares(lambda b:(prices(*b,gamma)[interior]-ref[interior])*100,
                              [.23,.6,-.4],bounds=([.14,.03,-.86],[.40,1.15,.65]),
                              xtol=2.e-8,ftol=2.e-8,gtol=2.e-8,max_nfev=60)
            err=100*(prices(*fit.x,gamma)-ref)
            methods.append(dict(gamma=gamma,success=bool(fit.success),fit=fit.x.tolist(),
                train_rmse=float(np.sqrt(np.mean(err[interior]**2))),
                wing_rmse=float(np.sqrt(np.mean(err[~interior]**2))),
                wing_max=float(max(abs(err[~interior])))))
        result.append(dict(days=days,target_gamma=g,rows=len(k),
            raw_max_per_100=float(100*max(abs(p-ref))),
            raw_atm_signed_per_100=float(100*(p[6]-ref[6])),fit_target_gamma=methods[0],fit_gamma_one=methods[1]))
    return result


def fd_sabr_crosscheck(exe):
    params=[.23,.7,.65,-.45]
    klist=[.84,.95,1.,1.05,1.16]
    cases=[(days/365,k) for days,k in itertools.product((30,90),klist)]
    qlfd=[]
    for t,k in cases:
        engine=FD(t,1.,params+[1.],klist,0)
        qlfd.append(engine.optionPrice(k,ql.Option.Put if k<1 else ql.Option.Call,1.))
    def native(nx,ny,nt):
        with tempfile.TemporaryDirectory() as d:
            fn=Path(d)/'sabr.txt'
            fn.write_text(f'{len(cases)} {nx} {ny} {nt} 6\n'+''.join(
                f'{-1 if k<1 else 1} 1 {k:.17g} {t:.17g} 0 .23 .7 .65 -.45 0\n' for t,k in cases))
            r=subprocess.run([exe,str(fn)],capture_output=True,text=True,check=True)
            return np.loadtxt(io.StringIO(r.stdout),delimiter=',',skiprows=1,usecols=[1])
    coarse=native(300,76,120)
    fine=native(540,124,220)
    return dict(rows=len(cases),quantlib_fd_vs_native_fine_max_per_100=float(100*max(abs(qlfd-fine))),
                native_coarse_fine_max_per_100=float(100*max(abs(fine-coarse))))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('exe')
    p.add_argument('--output',type=Path,default=Path('benchmarks/zabr.json'))
    p.add_argument('--sabr',type=Path,help='optional path to existing native sabr_vanilla CLI')
    a=p.parse_args()
    x=str(Path(a.exe).resolve())
    report=dict(quantlib=ql.__version__,short=checks(x),full_fd_synthetic=fd_compare(x))
    if a.sabr:
        report['gamma_one_full_fd_crosscheck']=fd_sabr_crosscheck(str(a.sabr.resolve()))
    a.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
