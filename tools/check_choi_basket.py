"""Verify the targeted Choi port and benchmark matched-error basket strips."""
import csv
import io
import itertools
import json
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
import QuantLib as ql

from check_european_basket import common_corr, conditional_integral, native as sample


def native(exe,cases):
    lines=[str(len(cases))]
    for f,v,w,c,effort,budget,control,legs in cases:
        lines.append(f'{len(f)} {len(legs)} 1 .97 {effort} {budget} {int(control)}')
        lines.extend(' '.join(map(str,x)) for x in zip(f,v,w))
        lines.extend(' '.join(map(str,row)) for row in c)
        lines.extend(f'{s} {k}' for s,k in legs)
    start=time.monotonic()
    result=subprocess.run([exe],input='\n'.join(lines)+'\n',text=True,capture_output=True,check=True)
    elapsed=time.monotonic()-start
    rows=list(csv.DictReader(io.StringIO(result.stdout)))
    assert len(rows)==sum(len(c[-1]) for c in cases)
    return rows,elapsed


def quantlib(case):
    f,v,w,c,effort,budget,control,legs=case
    today=ql.Date(5,1,2026)
    ql.Settings.instance().evaluationDate=today
    expiry=today+365
    dc=ql.Actual365Fixed()
    r=ql.YieldTermStructureHandle(ql.FlatForward(today,-np.log(.97),dc))
    processes=[ql.BlackScholesMertonProcess(ql.QuoteHandle(ql.SimpleQuote(float(x))),r,r,
               ql.BlackVolTermStructureHandle(ql.BlackConstantVol(today,ql.NullCalendar(),float(s),dc)))
               for x,s in zip(f,v)]
    mat=ql.Matrix(len(f),len(f))
    for i,j in itertools.product(range(len(f)),repeat=2):
        mat[i][j]=float(c[i,j])
    eng=ql.ChoiBasketEngine(processes,mat,float(effort),budget,False,control)
    values=[]
    for s,k in legs:
        o=ql.BasketOption(ql.AverageBasketPayoff(ql.PlainVanillaPayoff(s,k),ql.Array(list(w))),
                          ql.EuropeanExercise(expiry))
        o.setPricingEngine(eng)
        values.append(o.NPV())
    return values


def pv(rows):
    assert all(row['status']=='0' for row in rows),[(row['strike'],row['status']) for row in rows]
    return np.array([float(row['price']) for row in rows])


def model(n,rho):
    return np.linspace(90.,110.,n),np.linspace(.17,.27,n),np.full(n,1/n),common_corr(n,rho)


def check(exe,mc):
    legs=list(itertools.product((1,-1),(80.,95.,100.,110.,130.)))
    cases=[(*model(n,rho),6.,40000,cv,legs) for n,rho,cv in
           itertools.product(range(2,6),(.20,.50,.85),(False,True))]
    cases += [([100.,100.],[.30,.30],[.9,.1],common_corr(2,-.8),6.,40000,cv,legs) for cv in (False,True)]
    rows,_=native(exe,cases)
    expected=np.array([v for c in cases for v in quantlib(c)])
    max_ql=float(max(abs(pv(rows)-expected)))
    assert max_ql<1.e-5,max_ql
    assert rows[-1]['sign_repair']=='T'
    n_exact=0
    exact=0.
    stress=[]
    for rho in (-.9999,-.8,.3,.95,.9999):
        case=(*model(2,rho),15.,200000,True,legs)
        p,_=native(exe,[case])
        f,v,w,c,*_=case
        truths=np.array([conditional_integral(f,v,w,rho,s,k) for s,k in legs])
        # A 64-node cap is not a guarantee near perfect anti-correlation.
        gap=float(max(abs(pv(p)-truths)))
        n_exact+=len(p)
        exact=max(exact,gap)
        stress.append(dict(rho=rho,maximum_error=gap,nodes=int(p[0]['nodes']),
                           order_reduced=p[0]['order_reduced']=='T'))
    singular=([100.,100.],[.30,.30],[.5,.5],common_corr(2,-1.),10.,1000,True,
              [(1,k) for k in (95.,96.,100.,110.,130.)])
    s,_=native(exe,[singular])
    anti=[4.85,3.942399042882,2.081118130622,.545684448456,.0523445659985]
    assert max(abs(pv(s)-anti))<3.e-12

    # Fixed strike set and absolute error target. Each candidate configuration
    # is measured over repeated strips in one executable invocation.
    timing=[]
    atol=.003
    for n in (2,3,5):
        args=model(n,.45)
        ref_case=(*args,24.,200000,True,legs)
        if n==2:
            f,v,w,c=args
            ref=np.array([conditional_integral(f,v,w,.45,s,k) for s,k in legs])
        else:
            ref=np.array(quantlib(ref_case))
        cand=[]
        for effort in (3.,6.,12.):
            case=(*args,effort,120000,True,legs)
            p,elapsed=native(exe,[case]*12)
            err=float(max(abs(pv(p)[:len(legs)]-ref)))
            cand.append(dict(engine='choi',effort=effort,nodes=int(p[0]['nodes']),error=err,seconds=elapsed/12))
        for paths in (2048,8192,32768):
            case=(*args,1,paths,8,5121,legs)
            p,elapsed=sample(mc,[case]*3)
            err=float(max(abs(pv(p)[:len(legs)]-ref)))
            cand.append(dict(engine='sobol',paths=paths*8,error=err,seconds=elapsed/3))
        timing.append(dict(assets=n,threshold=atol,candidates=cand))
    return dict(quantlib_version=ql.__version__,quantlib_matched_cases=len(rows),maximum_ql_difference=max_ql,
                independent_two_asset_cases=n_exact,maximum_difference_including_near_singular=exact,
                exact_anti_correlation_calls=list(pv(s)),two_asset_stress=stress,runtime_error_comparison=timing)


if __name__=='__main__':
    y=json.dumps(check(sys.argv[1],sys.argv[2]),indent=2)+'\n'
    Path(sys.argv[3]).write_text(y)
    print(y)
