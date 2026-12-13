"""Verify native Kirk and Bjerksund--Stensland prices against QuantLib and quadrature."""
import argparse
import csv
from datetime import timedelta
import io
import itertools
import json
from math import exp, sqrt
from pathlib import Path
import statistics
import subprocess

import QuantLib as ql
import scipy

from check_futures_spread import TODAY, quantlib_strip, reference


def launch(program, cases=None):
    return subprocess.run([str(program.resolve())], input=cases, check=True, text=True, capture_output=True).stdout


def results(rows):
    got = [abs(r['bs']-r['reference']) for r in rows]
    kirk = [abs(r['kirk']-r['reference']) for r in rows]
    return dict(prices=len(rows), bs_median=statistics.median(got), kirk_median=statistics.median(kirk),
                bs_max=max(got), kirk_max=max(kirk), bs_mean=statistics.mean(got), kirk_mean=statistics.mean(kirk),
                bs_materially_closer=sum(b+1e-8<k for b,k in zip(got,kirk)),
                kirk_materially_closer=sum(k+1e-8<b for b,k in zip(got,kirk)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('compare_executable', type=Path)
    parser.add_argument('--speed-executable', type=Path)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()

    panel = []
    for days, f, vols, rho in itertools.product(
        [30,182,365], [(78.,75.),(72.,75.)], [(.36,.32),(.40,.30),(.25,.25)], [-.75,.35,.85,.9999]
    ):
        strikes = sorted({-15.,-5.,0.,f[0]-f[1],10.,25.})
        panel.append((*f,*vols,rho,days,exp(-.04*days/365),list(itertools.product([1,-1],strikes))))
    cases = panel + [
        (78.,75.,.36,.32,.85,365,.97,[(1,3.),(-1,3.)]),
        (78.,75.,.40,.30,.9999,365,.97,[(1,0.),(-1,0.),(1,25.),(-1,25.)]),
        (150.,75.,.80,.83,.98,365,.97,[(1,-47.),(-1,-47.)]),
    ]
    lines = [str(len(cases))]
    for f1,f2,v1,v2,rho,days,df,legs in cases:
        expiry = TODAY + timedelta(days=days)
        lines.append(f'{TODAY} {expiry} {expiry+timedelta(days=30)} {expiry+timedelta(days=90)} '
                     f'{f1} {f2} {df:.17g} 1 {v1} {v2} {rho} {len(legs)}')
        lines.extend(f'{side} {strike}' for side,strike in legs)
    rows = list(csv.DictReader(io.StringIO(launch(args.compare_executable,'\n'.join(lines)+'\n'))))
    assert len(rows) == sum(len(c[-1]) for c in cases)
    j = 0
    out = []
    for i, (f1,f2,v1,v2,rho,days,df,legs) in enumerate(cases,1):
        qb = quantlib_strip(f1,f2,v1,v2,rho,days,df,legs,ql.BjerksundStenslandSpreadEngine)
        qk = quantlib_strip(f1,f2,v1,v2,rho,days,df,legs)
        w1,w2 = v1*sqrt(days/365),v2*sqrt(days/365)
        for (side,strike), refb, refk in zip(legs,qb,qk):
            row = rows[j]
            j += 1
            assert (int(row['case']),int(row['side']),float(row['strike']),int(row['kirk_status']),
                    int(row['bs_status'])) == (i,side,strike,0,0)
            price,raw,kirk = map(float,[row['bs_price'],row['bs_raw'],row['kirk']])
            lower = df*max(0.0,side*(f1-f2-strike))
            oracle, two_way = reference(side,strike,f1,f2,w1,w2,rho,df)
            assert abs(price-max(lower,raw)) < 2e-11
            assert price <= oracle+4e-10, (row,oracle)
            assert two_way < 4e-10
            out.append(dict(case=i,days=days,f1=f1,f2=f2,v1=v1,v2=v2,rho=rho,df=df,side=side,strike=strike,
                            bs=price,bs_raw=raw,bs_quantlib=refb,bs_floor=bool(int(row['bs_floor'])),
                            kirk=kirk,kirk_quantlib=refk,reference=oracle,two_way_gap=two_way))
    q_error = max(abs(r['bs_raw']-r['bs_quantlib']) for r in out)
    k_error = max(abs(r['kirk']-r['kirk_quantlib']) for r in out)
    assert max(q_error,k_error) < 2e-10, (q_error,k_error)
    assert all(r['bs_floor'] for r in out[-2:])
    assert abs(out[-3]['bs']-out[-3]['kirk']) > .1
    main = [r for r in out if r['case'] <= len(panel)]
    info = dict(quantlib=ql.__version__,scipy=scipy.__version__,prices=len(out),bs_max_vs_quantlib=q_error,
                kirk_max_vs_quantlib=k_error,primary_panel=results(main),
                by_correlation={rho:results([r for r in main if r['rho']==rho]) for rho in sorted({r['rho'] for r in main})},
                bs_worst=max(main,key=lambda r: abs(r['bs']-r['reference'])),examples=out[-8:])
    if args.speed_executable:
        info['speed_trials'] = [list(csv.DictReader(io.StringIO(launch(args.speed_executable)))) for _ in range(3)]
    if args.json:
        args.json.write_text(json.dumps(info | {'rows':out},indent=2)+'\n',encoding='utf-8')
    print(json.dumps(info,indent=2))


if __name__ == '__main__':
    main()
