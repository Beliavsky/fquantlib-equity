#!/usr/bin/env python3
"""Compiled QuantLib, independent Poisson reference, Bates strip comparison."""
import argparse
import io
import itertools
import json
import math
import statistics
import subprocess
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr
from scipy.stats import poisson


def run(exe, data):
    return subprocess.run([exe],input=data,text=True,check=True,capture_output=True).stdout


def strip(name, sides, k, days, m, s=100., r=.04, q=.015, reps=1, method=0):
    inp=[len(k),reps,method,s,days/365,r,q,*m]
    text=' '.join(map(str,inp))+'\n'+''.join(f'{c} {x:.17g}\n' for c,x in zip(sides,k))
    a,*lines=run(name,text).splitlines()
    return float(a.split()[1]),np.loadtxt(io.StringIO('\n'.join(lines)),ndmin=2)


def verify_ql(exe,ql_exe,forced=None):
    inp=[]; native=[]
    for days, m in itertools.product((2,7,30,180,365,1095),
            [(.19,.6,-.14,.21),(.3,1.7,.08,.30),(.12,2.2,-.34,.10),(.28,0.,-.12,.24)]):
        for r,q in [(0.,0.),(.04,.015),(-.008,.035)]:
            k=np.repeat([.75,.85,.95,1.,1.05,1.15,1.3],2)*100
            side=np.tile([1,-1],7)
            _,a=strip(exe,side,k,days,m,r=r,q=q)
            assert np.all(a[:,0]==0)
            native.extend(a[:,2:9])
            inp.extend([c,days,100,x,r,q,*m] for c,x in zip(side,k))
    spec=''.join(' '.join(map(str,row))+'\n' for row in inp)
    qref=np.loadtxt(io.StringIO(run(ql_exe,spec)))
    native=np.array(native)
    finite=np.isfinite(qref).all(axis=1)
    assert np.all(finite)
    per_case=np.max(abs(native-qref),axis=1)
    agree=per_case<2.e-9
    errors=np.max(abs(native[agree]-qref[agree]),axis=0)
    oracle=np.array([independent(c,k,d/365,m,s,r,q) for c,d,s,k,r,q,*m in inp])
    independent_error=float(max(abs(native[:,0]-oracle)))
    assert independent_error<1.e-9,independent_error
    # Validate the disputed Greeks by differentiating the separately
    # implemented Poisson expectation; this is not a comparison to ourselves.
    diff_errors=[]
    for row,g in zip(np.array(inp)[~agree],native[~agree]):
        c,d,s,k,r,q,sig,lam,mu,js=row
        t=d/365
        def f(S=s,T=t,R=r,Q=q,V=sig):
            return independent(c,k,T,(V,lam,mu,js),S,R,Q)
        def deriv(fun,x,h):
            return (fun(x-2*h)-8*fun(x-h)+8*fun(x+h)-fun(x+2*h))/(12*h)
        h=.02
        gamma=(-f(S=s+2*h)+16*f(S=s+h)-30*f()+16*f(S=s-h)-f(S=s-2*h))/(12*h*h)
        ref=[deriv(lambda a:f(S=a),s,h),gamma,deriv(lambda a:f(V=a),sig,1.e-4),
            -deriv(lambda a:f(T=a),t,1.e-5),deriv(lambda a:f(R=a),r,1.e-4),deriv(lambda a:f(Q=a),q,1.e-4)]
        diff_errors.append(abs(g[1:]-ref))
    de=np.max(diff_errors,axis=0)
    assert max(de)<2.e-6,de
    bad=int(np.argmax(abs(native[:,0]-qref[:,0])))
    assert int(agree.sum())==960 and abs(qref[bad,0])<1.e-8
    report=dict(rows=len(qref),rows_agree_at_2e_9=int(agree.sum()),ql_early_stop_disagreements=int((~agree).sum()),
                fields=['price','delta','gamma','vega','theta','rho','dividend_rho'],
                max_abs_difference_on_agreement=errors.tolist(), independent_price_max_error=independent_error,
                independent_fd_greek_max_abs_error_on_disagreement=de.tolist(),
                largest_price_gap=dict(inputs=[float(x) for x in inp[bad]],native=float(native[bad,0]),
                                       quantlib=float(qref[bad,0]),oracle=float(oracle[bad])))
    if forced:
        fref=np.loadtxt(io.StringIO(run(forced,spec)))
        ferr=np.max(abs(native-fref),axis=0)
        assert np.all(np.isfinite(ferr)) and max(ferr)<2.e-9,ferr
        report["ql_forced_min_24_max_abs_error"]=ferr.tolist()
    return report


def independent(cp,k,t,m,spot=100.,r=.04,q=.015):
    sig,lam,mu,jsd=m
    eta=mu+.5*jsd*jsd
    n=np.arange(0,int(poisson.ppf(1-1.e-14,max(lam*t,lam*t*math.exp(eta))))+45)
    w0=poisson.pmf(n,lam*t)
    w1=poisson.pmf(n,lam*t*math.exp(eta))
    sd=np.sqrt(sig*sig*t+n*jsd*jsd)
    d2=(np.log(spot/k)+(r-q-lam*math.expm1(eta))*t+n*eta-.5*sd*sd)/sd
    d1=d2+sd
    return cp*np.sum(spot*np.exp(-q*t)*w1*ndtr(cp*d1)-k*np.exp(-r*t)*w0*ndtr(cp*d2))


def check_high(exe):
    rows=0; max_error=0.; max_terms=0
    for m in [(0.21,900.,-.01,.04),(.12,1200.,0.,.04),(.24,320.,0.09,.2)]:
        k=np.repeat([40.,65.,90.,100.,125.,170.,260.],2)
        c=np.tile([1,-1],7)
        _,a=strip(exe,c,k,365,m)
        assert np.all(a[:,0]==0)
        reference=[independent(side,x,1.,m) for side,x in zip(c,k)]
        err=float(max(abs(a[:,2]-reference)))
        assert err<5.e-9,err
        max_error=max(max_error,err)
        max_terms=max(max_terms,int(max(a[:,1])))
        rows+=len(c)
    return dict(rows=rows,max_price_error=max_error,max_terms=max_terms,
                included_ordinary_poisson_mean=1200.0)


def compare(exe):
    metrics=[]
    for days,m in [(7,(.22,1.8,-.10,.25)),(365,(.22,1.8,-.10,.25)),(365,(.20,11.,.08,.22))]:
        for n in (10,42,202):
            k=np.repeat(np.linspace(70.,145.,n//2),2)
            side=np.tile([1,-1],n//2)
            st=[]
            for method in (0,1):
                times=[]
                for _ in range(5):
                    sec,a=strip(exe,side,k,days,m,reps=10,method=method)
                    assert np.all(a[:,0]==0)
                    times.append(sec)
                st.append((statistics.median(times),a))
            err=float(max(abs(st[0][1][:,2]-st[1][1][:,2])))
            assert err<1.e-8,err
            metrics.append(dict(days=days,model=m,contracts=n,merton_ms=st[0][0]*1000,bates_ms=st[1][0]*1000,
                speed_ratio=st[1][0]/st[0][0],max_price_disagreement=err,
                max_poisson_terms=int(max(st[0][1][:,1]))))
    return metrics


def short_example(exe):
    m=(.22,1.8,-.10,.25)
    strikes=[86.,90.,95.,100.,105.,110.,114.]
    c=[-1,-1,-1,1,1,1,1]
    t=7/365
    _,a=strip(exe,c,strikes,7,m)
    def black(cp,k,v):
        z=(math.log(100/k)+.025*t)/(v*math.sqrt(t))
        d1=z+.5*v*math.sqrt(t)
        d2=z-.5*v*math.sqrt(t)
        return cp*(100*math.exp(-.015*t)*ndtr(cp*d1)-k*math.exp(-.04*t)*ndtr(cp*d2))
    vol=brentq(lambda v:black(1,100,v)-a[3,2],.01,2)
    return dict(days=7,black_scholes_matched_atm_vol=vol,strikes=strikes,sides=c,
                merton_prices=a[:,2].tolist(),black_scholes_prices=[black(cp,k,vol) for cp,k in zip(c,strikes)])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('native'); p.add_argument('quantlib')
    p.add_argument('--quantlib-force24',type=Path,help='optional upstream build with minimum 24 terms')
    p.add_argument('--output',type=Path,default=Path('benchmarks/merton.json'))
    a=p.parse_args()
    exe=str(Path(a.native).resolve()); ql=str(Path(a.quantlib).resolve())
    x=dict(quantlib='v1.44 (compiled JumpDiffusionEngine)',comparison=verify_ql(exe,ql,str(a.quantlib_force24.resolve()) if a.quantlib_force24 else None),
           independent_high_lambda=check_high(exe),strip_vs_bates=compare(exe),synthetic_short=short_example(exe))
    a.output.write_text(json.dumps(x,indent=2)+'\n')
    print(json.dumps(x,indent=2))
