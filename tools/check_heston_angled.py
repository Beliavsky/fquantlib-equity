"""Compare the native angle/selector, COS and EFGL with QuantLib 1.44."""
import argparse
import csv
import json
import math
import re
import statistics
import subprocess
from pathlib import Path

import QuantLib as ql

from check_heston_cos import BASE, STEEP
from check_heston_tail import independent_strong_calls, STRONG, reference, selector

SPOT = 100.
SWITCH = (.02, 1., .02, 1., -.9)


def run(exe, mode, case, reps):
    name, days, p, r, q, strikes = case
    t = days/365
    pairs = [(side,k) for k in strikes for side in (-1,1)]
    header = [SPOT,t,r,q,*p,1e-9,len(pairs),reps]
    data = ' '.join(map(str,header))+'\n'+''.join(f'{s} {k}\n' for s,k in pairs)
    p1 = subprocess.run([exe, mode], input=data, capture_output=True, text=True, check=True, timeout=120)
    head,*lines = p1.stdout.splitlines()
    m = re.fullmatch(r'# method=\w+,cpu_seconds=\s*(\S+),evaluations=(\d+),fallbacks=(\d+)',head)
    assert m, head
    rows = list(csv.DictReader(lines))
    assert len(rows)==len(pairs), (name,mode,rows)
    return rows,1e6*float(m[1])/reps,int(m[2]),int(m[3])


def create_check(exe, quick):
    panels = [
        ('tilt_branch_witness',37,(.04,1.2,.04,.55,-.65),0.,0.,[100*math.exp(-x) for x in [-.10,-.03,0,.03]]),
        ('auto_before_switch',54,SWITCH,0.,0.,[80,90,100,110,120]),
        ('auto_after_switch',55,SWITCH,0.,0.,[80,90,100,110,120]),
        ('typical_1y',365,BASE,.04,.02,list(range(70,131,2))),
        ('steep_2y',730,STEEP,.04,.02,list(range(65,146))),
        ('one_day_wings',1,STEEP,.04,.02,[50,65,80,90,95,98,100,102,105,110,120,140,180]),
        ('one_week_wings',7,STEEP,.04,.02,list(range(70,131,2))),
        ('positive_correlation',365,(.045,1.1,.05,.65,.65),.03,.02,list(range(70,131,2))),
        ('slow_decay',730,STRONG,0.,0.,[70,100,130]),
    ]
    methods = ('angled','optimal','cos','efgl')
    report = []
    for case in panels:
        name, days, p, r, q, strikes = case
        t = days/365
        f = SPOT*math.exp((r-q)*t)
        d = math.exp(-r*t)
        pairs = [(s,k) for k in strikes for s in (-1,1)]
        refs, qeval = reference(days,p,pairs,r,q,['AngledContour','OptimalCV'])
        branch = selector(days,p)
        v0,kappa,theta,sigma,rho = p
        freq = [math.log(f/k) for _,k in pairs]
        directions = [int(math.copysign(1,x)) if (rho*(v0+kappa*theta*t)-sigma*x)*x<0 else 0 for x in freq]
        out = dict(panel=name, days=days,contracts=len(pairs),parameters=p,strikes=strikes,rate=r,yield_rate=q,
                   quantlib_angled_evaluations=qeval['AngledContour'],quantlib_auto_evaluations=qeval['OptimalCV'],
                   auto_branch=branch,tilted_rows=sum(bool(j) for j in directions),methods={})
        reps = 1 if quick or name=='slow_decay' else 7
        results = {mode:[] for mode in methods}
        for i in range(1 if quick else 3):
            for mode in methods if i%2==0 else methods[::-1]:
                results[mode].append(run(exe,mode,case,reps))
        for mode,rr in results.items():
            data,_,ev,fall = rr[0]
            assert all((o[2],o[3])==(ev,fall) for o in rr)
            other = refs['AngledContour' if mode=='angled' else 'OptimalCV']
            valid=[int(row['status'])==0 for row in data]
            if not all(valid):
                assert name=='slow_decay' and mode in ('cos','efgl'), (name,mode,data)
            errors = [abs(float(row['price'])-ref) if ok else None
                      for row,ref,ok in zip(data,other,valid,strict=True)]
            for i,(_,k) in enumerate(pairs):
                if not valid[i]:
                    continue
                assert errors[i] <= 1e-9*d*max(f,k)+1e-9,(name,mode,k,errors[i])
                assert float(data[i]['price'])>=0
                if i%2 and valid[i-1]:
                    p0,p1 = (float(data[j]['price']) for j in (i-1,i))
                    assert abs(p1-p0-d*(f-k))<1e-10
            if mode in ('angled','optimal'):
                assert [int(row['tilt']) for row in data]==directions
                a = mode=='optimal' and branch=='AsymptoticChF'
                assert all((row['asymptotic']=='T')==a for row in data)
                if name=='tilt_branch_witness':
                    assert directions==[-1,-1,0,0,0,0,1,1] and fall==0
            out['methods'][mode] = dict(max_abs_error=max((err for err in errors if err is not None),default=None),
                                        unresolved=valid.count(False),fallbacks=fall,evaluations=ev,
                                        median_us=statistics.median(o[1] for o in rr))
            if mode in ('angled','optimal'):
                accepted=[row['contour_accepted']=='T' for row in data]
                assert sum(accepted)+fall==len(data)
                out['methods'][mode]['accepted_tilted']=sum(a and bool(j) for a,j in zip(accepted,directions,strict=True))
            if name=='slow_decay' and all(valid):
                independent=independent_strong_calls()
                gap=max(abs(float(b['price'])-a) for a,b in zip(independent,data[1::2],strict=True))
                assert gap<2e-8
                out['methods'][mode]['independent_gap']=gap
        report.append(out)
    return report


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('exe',type=Path)
    ap.add_argument('--quick',action='store_true')
    ap.add_argument('--output',type=Path)
    args=ap.parse_args()
    if ql.__version__!='1.44':
        ap.error('Use QuantLib 1.44.')
    result=create_check(str(args.exe.resolve()),args.quick)
    report=json.dumps(result,indent=2)+'\n'
    if args.output:
        args.output.write_text(report,encoding='utf-8')
    print(report,end='')
