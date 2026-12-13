"""Verify premium-style American futures strips against QuantLib and a CRR lattice."""
import csv
import io
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np
import QuantLib as ql


def cli(exe, cases):
    lines=[str(len(cases))]
    for days,r,v,nx,nt,legs in cases:
        today=ql.Date(1,1,2026)
        expiry=today+days
        lines.append(f'{today.ISO()} {expiry.ISO()} {(expiry+79).ISO()} '
                     f'100 {math.exp(-r*days/365):.17g} 1 {len(legs)} {nx} {nt}')
        lines.extend(f'{s} {k} {v:.17g}' for s,k in legs)
    value=subprocess.run([exe],input='\n'.join(lines)+'\n',capture_output=True,text=True,check=True)
    return list(csv.DictReader(io.StringIO(value.stdout)))


def reference(days,r,v,legs):
    today=ql.Date(1,1,2026)
    expiry=today+days
    ql.Settings.instance().evaluationDate=today
    dc=ql.Actual365Fixed()
    rate=ql.YieldTermStructureHandle(ql.FlatForward(today,r,dc))
    vol=ql.BlackVolTermStructureHandle(ql.BlackConstantVol(today,ql.NullCalendar(),v,dc))
    spot=ql.QuoteHandle(ql.SimpleQuote(100.))
    dynamics=ql.BlackProcess(spot,rate,vol)
    fd=ql.FdBlackScholesVanillaEngine(dynamics,1400,1400,4)
    return [npv(fd,today,expiry,s,k) for s,k in legs]


def npv(engine,today,expiry,s,k):
    o=ql.VanillaOption(ql.PlainVanillaPayoff(s,k),ql.AmericanExercise(today,expiry))
    o.setPricingEngine(engine)
    return o.NPV()


def lattice(days,r,vol,side,k,n):
    # Exact zero futures drift in the transition, independent of the FD solver.
    dt=days/(365*n)
    h=vol*math.sqrt(dt)
    p=1/(1+math.exp(h))
    disc=math.exp(-r*dt)
    stock=100*np.exp(h*(2*np.arange(n+1)-n))
    hold=np.maximum(0.,side*(stock-k))
    u=math.exp(h)
    for _ in range(n,0,-1):
        stock=stock[:-1]*u
        hold=np.maximum(np.maximum(0.,side*(stock-k)),disc*((1-p)*hold[:-1]+p*hold[1:]))
    return float(hold[0])


def run(exe):
    legs=list(itertools.product((1,-1),(75.,90.,100.,110.,130.)))
    grid=list(itertools.product((14,91,365),(.01,.05,.12),(.15,.30,.60)))
    cases=[(t,r,v,1000,900,legs) for t,r,v in grid]
    native=cli(exe,cases)
    assert len(native)==len(grid)*len(legs)
    ql_errors=[]
    min_premium=math.inf
    for j,(t,r,v) in enumerate(grid):
        refs=reference(t,r,v,legs)
        for i,((s,k),ref) in enumerate(zip(legs,refs)):
            row=native[j*len(legs)+i]
            assert int(row['status'])==0
            value=float(row['price'])
            assert value+2e-12>=max(0.,s*(100.-k))
            min_premium=min(min_premium,float(row['early_exercise_premium']))
            ql_errors.append(abs(value-ref))
    assert max(ql_errors)<.002 and min_premium>-.001,(max(ql_errors),min_premium)
    # Test a coarser and finer grid against the same independent CRR lattice.
    selected=[(365,.05,.20),(91,.12,.30),(14,.05,.20)]
    ls=[(1,85.),(-1,100.),(1,100.),(-1,115.)]
    fine=cli(exe,[(t,r,v,1200,1100,ls) for t,r,v in selected])
    coarse=cli(exe,[(t,r,v,160,140,ls) for t,r,v in selected])
    targets=[lattice(t,r,v,s,k,8192) for t,r,v in selected for s,k in ls]
    e1=[abs(float(a['price'])-b) for a,b in zip(coarse,targets)]
    e2=[abs(float(a['price'])-b) for a,b in zip(fine,targets)]
    assert max(e2)<.002 and max(e2)<max(e1),(max(e1),max(e2))
    limits=cli(exe,[(365,r,.20,160,140,ls) for r in (-.05,0)])
    assert all(float(a['early_exercise_premium'])==0. for a in limits)
    demo=cli(exe,[(365,.05,.20,1000,900,ls)])
    return dict(quantlib_version=ql.__version__,quantlib_cases=len(ql_errors),max_difference=max(ql_errors),
                mean_difference=sum(ql_errors)/len(ql_errors),min_reported_premium=min_premium,
                lattice_cases=len(targets),coarse_max_difference=max(e1),fine_max_difference=max(e2),
                nonpositive_rate_cases=len(limits),
                example=[{k:float(row[k]) for k in ('side','strike','price','european_price','early_exercise_premium')}
                         for row in demo])


if __name__=='__main__':
    result=json.dumps(run(sys.argv[1]),indent=2)+'\n'
    Path(sys.argv[2]).write_text(result)
    print(result)
