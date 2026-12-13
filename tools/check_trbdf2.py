#!/usr/bin/env python3
"""Check TR-BDF2 against exact semidiscrete European evolution and timed American strips."""
import argparse
import io
import itertools
import json
import math
import statistics
import subprocess
from pathlib import Path
import numpy as np
import QuantLib as ql
from scipy.optimize import brentq
from scipy.sparse import bmat, csr_matrix, diags
from scipy.sparse.linalg import expm_multiply


def native(exe,nx,nt,reps,scheme,am,s,t,r,q,vol,cash,ks,side):
    h=[len(ks),nx,nt,reps,scheme,int(am),len(cash),s,t,r,q,vol]
    inp=' '.join(map(str,h))+'\n'
    inp+=''.join(f'{d:.17g} {a:.17g}\n' for d,a in cash)
    inp+=''.join(f'{c} {k:.17g}\n' for c,k in zip(side,ks))
    out=subprocess.run([exe],input=inp,text=True,capture_output=True,check=True).stdout.splitlines()
    data=np.loadtxt(io.StringIO('\n'.join(' '.join(l.split()[:-1]) for l in out[1:])),ndmin=2)
    assert np.all(data[:,0]==0),(nx,nt,scheme,data[:,0])
    return float(out[0].split()[1]),data[:,2:5]


def semidiscrete(nx,s,t,vol,ks,side):
    # For r=q=0 the deterministic boundary at each end is constant.
    # Reconstruct the mesh independently by Brent inversion of its density.
    width=max(abs(np.log(ks/s)))+.5*vol**2*t+8*vol*np.sqrt(t)
    f=.5*np.log(min(ks)*max(ks)/(s*s))/width
    def cdf(x):
        return .55*x+.5*np.arcsinh(x/.1)+.5*np.arcsinh((x-f)/.1)
    mid=nx//2
    goal=np.r_[np.linspace(cdf(-1),cdf(0),mid+1),np.linspace(cdf(0),cdf(1),mid+1)[1:]]
    y=width*np.array([brentq(lambda x:cdf(x)-w,-1,1,xtol=1.e-15) for w in goal])
    y[mid]=0.
    stock=s*np.exp(y)
    hm=np.diff(y)[:-1]; hp=np.diff(y)[1:]
    dm=-np.expm1(-hm); upc=np.expm1(hp)
    denom=hm**2*upc+hp**2*dm
    dl=vol**2*upc/denom; du=vol**2*dm/denom
    mat=diags((dl[1:],-dl-du,du[:-1]),(-1,0,1),format='csr')
    ans=[]
    for k,c in zip(ks,side):
        p=np.maximum(0.,c*(stock-k))
        z=np.zeros((nx-1,1)); z[0,0]=dl[0]*p[0]; z[-1,0]=du[-1]*p[-1]
        aug=bmat([[mat,csr_matrix(z)],[None,csr_matrix((1,1))]],format='csr')
        a=expm_multiply(t*aug,np.r_[p[1:-1],1.])
        l,r=-y[mid-1],y[mid+1]
        a1=(a[mid-1]-a[mid-2])/l; a2=(a[mid]-a[mid-1])/r
        dx=(r*a1+l*a2)/(l+r)
        dxx=2*(a2-a1)/(l+r)
        ans.append([a[mid-1],dx/s,(dxx-dx)/s**2])
    return np.array(ans)


def error(a,b):
    return np.max(abs(a-b),axis=0).tolist()


def exact_check(exe):
    nx=96
    t=30/365
    ks=np.array([97.,97.,100.,100.,104.,104.])
    side=[1,-1,1,-1,1,-1]
    ref=semidiscrete(nx,100.,t,.28,ks,side)
    results=[]
    for nt in (8,16,32,64,128):
        _,x=native(exe,nx,nt,1,1,False,100.,t,0.,0.,.28,[],ks,side)
        results.append(dict(steps=nt,max_abs=error(x,ref)))
    assert results[-1]['max_abs'][0]<2.e-5
    assert results[-1]['max_abs'][2]<5.e-7
    order=np.log2(results[-2]['max_abs'][0]/results[-1]['max_abs'][0])
    assert 1.8<order<2.2,order
    return dict(contracts=len(ks),space_steps=nx,temporal_order_last_two=float(order),sweep=results)


def ql_crosscheck(exe):
    d=ql.Date(8,1,2026)
    ql.Settings.instance().evaluationDate=d
    dc=ql.Actual365Fixed()
    sp=ql.QuoteHandle(ql.SimpleQuote(100))
    r,q,vol=.045,.012,.28
    qr=ql.YieldTermStructureHandle(ql.FlatForward(d,r,dc))
    qq=ql.YieldTermStructureHandle(ql.FlatForward(d,q,dc))
    qv=ql.BlackVolTermStructureHandle(ql.BlackConstantVol(d,ql.NullCalendar(),vol,dc))
    process=ql.BlackScholesMertonProcess(sp,qq,qr,qv)
    refs=[]; nat=[]
    for day,cash_dates in [(7,[(2,1.5)]),(30,[(5,2.),(17,1.)])]:
        divs=ql.DividendSchedule()
        for dd,amt in cash_dates:
            divs.append(ql.FixedDividend(amt,d+dd))
        e=ql.FdBlackScholesVanillaEngine(process,divs,1500,1300,2,ql.FdmSchemeDesc.TrBDF2())
        k=np.repeat([96.,100.,104.],2); side=np.tile([1,-1],3)
        _,a=native(exe,1000,1400,1,1,True,100.,day/365,r,q,vol,[(dd/365,amt) for dd,amt in cash_dates],k,side)
        nat.extend(a)
        for x,c in zip(k,side):
            opt=ql.VanillaOption(ql.PlainVanillaPayoff(ql.Option.Call if c==1 else ql.Option.Put,x),
                                 ql.AmericanExercise(d,d+day))
            opt.setPricingEngine(e)
            refs.append([opt.NPV(),opt.delta(),opt.gamma()])
    err=error(np.array(nat),np.array(refs))
    assert err[0]<.006 and err[2]<.004,err
    return dict(rows=len(refs),max_abs=err,quantlib_version=ql.__version__)


def timed(exe):
    out=[]
    for name,t,vol,cash,width in [
            ('7d_cash_in_2d',7/365,.22,[(2/365,1.5)],10),
            ('30d_two_cash_events',30/365,.29,[(5/365,2.),(17/365,1.)],10),
            ('2d_cash_in_half_day',2/365,.26,[(.5/365,.6)],5)]:
        ks=np.repeat(np.linspace(100-width,100+width,21),2)
        side=np.tile([1,-1],21)
        nx=384
        def solve(nt,scheme,reps=1):
            return native(exe,nx,nt,reps,scheme,True,100.,t,.045,.012,vol,cash,ks,side)
        _,ref=solve(3072,0); _,check=solve(3072,1)
        uncertainty=error(check,ref)
        sweep={}
        for scheme,label in [(0,'cn'),(1,'trbdf2')]:
            sweep[label]=[]
            for nt in (8,16,32,64,128,256,512):
                times=[]
                for _ in range(3):
                    sec,a=solve(nt,scheme)
                    times.append(sec)
                sweep[label].append(dict(steps=nt,sec=statistics.median(times),max_abs=error(a,ref)))
        results={}
        for label,lst in sweep.items():
            stable=[l for i,l in enumerate(lst) if all(
                    row['max_abs'][0]<=.003 and row['max_abs'][2]<=.0005 for row in lst[i:])]
            results[label]=stable[0] if stable else None
        out.append(dict(scenario=name,contracts=len(ks),space_steps=nx,reference_difference=uncertainty,
                        price_tolerance=.003,gamma_tolerance=.0005,tolerance_match=results,sweep=sweep))
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('exe')
    p.add_argument('--output',default='benchmarks/trbdf2.json')
    a=p.parse_args(); x=str(Path(a.exe).resolve())
    result=dict(exact_semidiscrete=exact_check(x),quantlib=ql_crosscheck(x),matched_accuracy=timed(x))
    Path(a.output).write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
