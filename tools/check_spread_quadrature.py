"""Check conditional Fortran spread integration against SciPy and rank-one exact values."""
import argparse
import csv
import io
import itertools
import json
from datetime import timedelta
from math import exp, log, pi, sqrt
from pathlib import Path
import statistics
import subprocess
import time

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar
from check_futures_spread import TODAY, conditional_value


def integral(side, f1, f2, k, s1, s2, rho):
    """Independent quadrature, with numerical extremum and transition root location."""
    if k < 0:
        return integral(-side,f2,f1,-k,s2,s1,rho)
    a = rho*s1
    w = s1*sqrt((1-rho)*(1+rho))

    def pair(z):
        return f1*exp(a*z-a*a/2), f2*exp(s2*z-s2*s2/2)+k

    def log_gap(z):
        f, strike = pair(z)
        return log(f/strike)

    def weighted(z):
        f, strike = pair(z)
        return exp(-z*z/2)/sqrt(2*pi)*conditional_value(side,f,strike,w)

    limit = 14+max(s1,s2)
    zmax = minimize_scalar(lambda z: -log_gap(z),bounds=(-limit,limit),method='bounded').x
    anchors = [-limit,zmax,limit]
    pts = set(anchors+list(range(-int(limit),int(limit)+1)))
    for l,r in zip(anchors[:-1],anchors[1:]):
        for x in set([-10*w,-3*w,0.,3*w,10*w]):
            if (log_gap(l)-x)*(log_gap(r)-x) < 0:
                pts.add(brentq(lambda z: log_gap(z)-x,l,r,xtol=1e-14))
    ans,_ = quad(weighted,-limit,limit,points=sorted(pts),epsabs=2e-13,epsrel=2e-13,limit=400)
    return ans


def oracle(side, f1, f2, k, s1, s2, rho, df):
    diff = f1-f2-k
    otm = 1 if diff <= 0 else -1
    p = integral(otm,f1,f2,k,s1,s2,rho)
    # A different conditioning direction; not the negative-strike swap
    # which would choose the same direction in the helper above.
    discrepancy = None
    if k == 0.:
        w = sqrt((s1-s2)**2+2*(1-rho)*s1*s2)
        discrepancy = abs(p-conditional_value(otm,f1,f2,w))*df
    return df*(max(0.,side*diff)+p),discrepancy


def run(path, text, tolerance=None):
    cmd = [str(path.resolve())]
    if tolerance is not None:
        cmd.append(str(tolerance))
    start = time.monotonic()
    out = subprocess.run(cmd,input=text,check=True,text=True,capture_output=True).stdout
    return list(csv.DictReader(io.StringIO(out))),time.monotonic()-start


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable',type=Path)
    parser.add_argument('--fast-executable',type=Path)
    parser.add_argument('--json',type=Path)
    args = parser.parse_args()
    cases = []
    for days,f,vol,rho in itertools.product(
        [30,182,365],[(78.,75.),(72.,75.)],[(.36,.32),(.40,.30),(.25,.25)],[-.75,.35,.85,.9999]
    ):
        legs = list(itertools.product([1,-1],sorted({-15.,-5.,0.,f[0]-f[1],10.,25.})))
        cases.append((*f,*vol,rho,days,exp(-.04*days/365),legs))
    for rho in [-1.,-.9999999999,1-1e-10,1.]:
        cases.append((150.,75.,.15,.30,rho,365,.97,list(itertools.product([1,-1],[-150.,-100.,-75.,75.,76.6966]))))
    cases += [(78.,75.,.4,.3,.9999,365,.97,[(1,25.),(-1,25.)]),
              (150.,75.,.15,.30,1-1e-10,365,.97,[(1,75.),(-1,75.)])]
    lines = [str(len(cases))]
    for f1,f2,v1,v2,rho,days,df,legs in cases:
        expiry = TODAY + timedelta(days=days)
        lines.append(f'{TODAY} {expiry} {expiry+timedelta(days=30)} {expiry+timedelta(days=60)} '
                     f'{f1} {f2} {df:.17g} 1 {v1} {v2} {rho} {len(legs)}')
        lines.extend(f'{s} {k:.17g}' for s,k in legs)
    stamp = '\n'.join(lines)+'\n'
    rows,duration = run(args.executable,stamp)
    refined,refined_time = run(args.executable,stamp,2e-13)
    assert len(rows) == len(refined) == sum(len(c[-1]) for c in cases)
    out = []
    j = 0
    max_parity = max_exchange = 0.
    for i,(f1,f2,v1,v2,rho,days,df,legs) in enumerate(cases,1):
        by_leg = {}
        for s,k in legs:
            row, tight = rows[j], refined[j]
            j += 1
            assert (int(row['case']),int(row['side']),float(row['strike']),int(row['status'])) == (i,s,k,0), row
            px = float(row['price'])
            by_leg[(s,k)] = px
            exact,ex = oracle(s,f1,f2,k,v1*sqrt(days/365),v2*sqrt(days/365),rho,df)
            if ex is not None:
                max_exchange = max(max_exchange,ex)
            out.append(dict(case=i,f1=f1,f2=f2,v1=v1,v2=v2,rho=rho,days=days,df=df,
                            side=s,strike=k,native=px,refined=float(tight['price']),refined_status=int(tight['status']),
                            scipy=exact,estimated_error=float(row['quadrature_error']),
                            tail_bound=float(row['omitted_tail_bound']),evaluations=int(row['evaluations'])))
        for (s,k),p in by_leg.items():
            if (s == 1) and (-1,k) in by_leg:
                max_parity = max(max_parity,abs((p-by_leg[(-1,k)])-df*(f1-f2-k)))
    worst = max(out,key=lambda x:abs(x['native']-x['scipy']))
    max_error = abs(worst['native']-worst['scipy'])
    assert max_error < 3e-11, worst
    assert max_parity < 5e-13
    assert max_exchange < 5e-12
    assert max(abs(x['native']-x['refined']) for x in out) < 3e-11
    assert all(x['refined_status'] in (0,6) for x in out)
    info = dict(prices=len(out),maximum_scipy_error=max_error,worst=worst,maximum_parity_error=max_parity,
                maximum_exchange_reference_error=max_exchange,maximum_tolerance_refinement_change=
                max(abs(x['native']-x['refined']) for x in out),
                tighter_status_no_convergence=sum(x['refined_status']==6 for x in out),
                median_integration_evaluations=statistics.median(x['evaluations'] for x in out if x['evaluations']),
                elapsed_csv_seconds=duration,tight_elapsed_csv_seconds=refined_time,near_unit_examples=out[-4:])
    if args.fast_executable:
        rr,elapsed = run(args.fast_executable,stamp)
        info['fast_csv_seconds'] = elapsed
        info['near_unit_fast_example'] = {k:float(rr[-2][k]) for k in ('kirk','bs_price','bs_raw')}
    if args.json:
        args.json.write_text(json.dumps(info | {'rows':out},indent=2)+'\n',encoding='utf-8')
    print(json.dumps(info,indent=2))


if __name__ == '__main__':
    main()
