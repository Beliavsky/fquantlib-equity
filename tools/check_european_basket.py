"""Validate basket strips, exact 2D quantities, and paired correlation changes."""
import csv
import io
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
import QuantLib as ql
from scipy.integrate import quad
from scipy.special import ndtr


def common_corr(n,r):
    return np.eye(n)*(1-r)+np.ones((n,n))*r


def native(exe,cases):
    lines=[str(len(cases))]
    for f,v,w,c,mode,paths,reps,seed,legs in cases:
        lines.append(f'{len(f)} {len(legs)} 1 .97 {mode} {paths} {reps} {seed}')
        for row in zip(f,v,w):
            lines.append(' '.join(map(str,row)))
        lines.extend(' '.join(map(str,row)) for row in c)
        lines.extend(f'{s} {k}' for s,k in legs)
    a=time.monotonic()
    result=subprocess.run([exe],input='\n'.join(lines)+'\n',text=True,capture_output=True,check=True)
    rows=list(csv.DictReader(io.StringIO(result.stdout)))
    assert len(rows)==sum(len(c[-1]) for c in cases)
    assert all(r['status']=='0' for r in rows)
    return rows,time.monotonic()-a


def black(fs,k,s,w):
    if k<=0 or w==0:
        return max(s*(fs-k),0.)
    x=math.log(fs/k)/w+w/2
    return s*(fs*ndtr(s*x)-k*ndtr(s*(x-w)))


def conditional_integral(f,v,w,rho,s,k):
    # Condition on the first asset's normal shock. The second contribution
    # then has a lognormal conditional mean and an adjusted strike.
    def term(z):
        a=w[0]*f[0]*math.exp(v[0]*z-v[0]**2/2)
        shared=v[1]*rho
        b=w[1]*f[1]*math.exp(shared*z-shared**2/2)
        return black(b,k-a,s,v[1]*math.sqrt(1-rho*rho))*math.exp(-z*z/2)/math.sqrt(2*math.pi)
    return .97*quad(term,-13,13,epsabs=1e-11,limit=250)[0]


def ql_ref(f,v,w,c,legs,method):
    today=ql.Date(5,1,2026)
    expiry=today+365
    ql.Settings.instance().evaluationDate=today
    dc=ql.Actual365Fixed()
    r=ql.YieldTermStructureHandle(ql.FlatForward(today,-math.log(.97),dc))
    processes=[ql.BlackScholesMertonProcess(ql.QuoteHandle(ql.SimpleQuote(float(x))),r,r,
                 ql.BlackVolTermStructureHandle(ql.BlackConstantVol(today,ql.NullCalendar(),float(s),dc)))
               for x,s in zip(f,v)]
    matrix=ql.Matrix(len(f),len(f))
    for i,j in itertools.product(range(len(f)),repeat=2):
        matrix[i][j]=float(c[i,j])
    if method=='choi':
        eng=ql.ChoiBasketEngine(processes,matrix,15.0,200000,False,True)
    else:
        process=ql.StochasticProcessArray(processes,matrix)
        eng=ql.MCEuropeanBasketEngine(process,'pseudorandom',timeSteps=1,requiredSamples=120000,
                                      antitheticVariate=True,seed=19551)
    result=[]
    for s,k in legs:
        payoff=ql.AverageBasketPayoff(ql.PlainVanillaPayoff(s,k),ql.Array(list(w)))
        option=ql.BasketOption(payoff,ql.EuropeanExercise(expiry))
        option.setPricingEngine(eng)
        result.append((option.NPV(),0. if method=='choi' else option.errorEstimate()))
    return result


def check(exe):
    f=[100.,110.]
    v=[.25,.30]
    w=[.6,.4]
    legs=list(itertools.product((1,-1),(85.,100.,104.,115.,130.)))
    rf=[-.5,.0,.35,.80]
    inputs=[(f,v,w,common_corr(2,r),1,16384,12,15731,legs) for r in rf]
    rows,_=native(exe,inputs)
    refs=[conditional_integral(f,v,w,r,s,k) for r in rf for s,k in legs]
    errors=np.abs([float(a['price'])-b for a,b in zip(rows,refs)])
    assert max(errors)<.005, max(errors)
    errors_ql=[]
    for r in (.35,.80):
        ql_legs=[(1,104.),(-1,104.)]
        selected=[rows[rf.index(r)*len(legs)+legs.index(leg)] for leg in ql_legs]
        for a,(q,se) in zip(selected,ql_ref(f,v,w,common_corr(2,r),ql_legs,'mc')):
            errors_ql.append(abs(float(a['price'])-q)/math.hypot(float(a['se']),se))
    assert max(errors_ql)<3.5,errors_ql

    f3=[85.,100.,130.]; v3=[.22,.30,.36]; w3=[.25,.50,.25]
    rows3,_=native(exe,[(f3,v3,w3,common_corr(3,.38),1,32768,12,17731,legs)])
    refs3=ql_ref(f3,v3,w3,common_corr(3,.38),legs,'choi')
    ql_choi=max(abs(float(a['price'])-b[0]) for a,b in zip(rows3,refs3))
    assert ql_choi<.009,ql_choi
    i=legs.index((1,104.))
    a,b=(rows[rf.index(r)*len(legs)+i] for r in (.35,.80))
    ra,rb=(np.fromstring(x['replicate_prices'],sep=';') for x in (a,b))
    paired=float(np.std(rb-ra,ddof=1)/math.sqrt(len(ra)))
    independent=math.hypot(float(a['se']),float(b['se']))

    f50=np.linspace(70.,130.,50)
    v50=np.linspace(.15,.35,50)
    w50=np.full(50,1/50)
    legs50=[(s,k) for k in (85.,100.,115.) for s in (1,-1)]
    stats=[]
    for m in (1,2):
        p,sec=native(exe,[(f50,v50,w50,common_corr(50,.30),m,4096,12,18531,legs50)])
        stats.append(dict(mode=m, elapsed=sec, price=float(p[2]['price']),se=float(p[2]['se']),
                          sampled_forward=float(p[2]['sampled_forward'])))
    assert abs(stats[0]['price']-stats[1]['price']) < 4*math.hypot(stats[0]['se'],stats[1]['se'])
    return dict(quantlib_version=ql.__version__, independent_two_asset_cases=len(rows),
                max_integral_difference=float(max(errors)),quantlib_mc_cases=len(errors_ql),
                max_ql_mc_combined_se=max(errors_ql),quantlib_choi_three_asset_cases=len(rows3),
                max_ql_choi_difference=ql_choi,correlation_example=dict(
                    call_at_rho_035=float(a['price']),call_at_rho_080=float(b['price']),
                    price_change=float(b['price'])-float(a['price']),
                    paired_se=paired, naive_independent_se=independent),fifty_asset_example=stats)


if __name__=='__main__':
    data=json.dumps(check(sys.argv[1]),indent=2)+'\n'
    Path(sys.argv[2]).write_text(data)
    print(data)
