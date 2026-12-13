"""Compare the shared scheduled FD strip with QuantLib and one-date quadrature."""
import csv
import io
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys
from datetime import date, timedelta

import QuantLib as ql
from scipy.integrate import quad
from scipy.special import ndtr

START = date(2026, 1, 5)


def qdate(d):
    return ql.Date(d.day, d.month, d.year)


def run_cli(exe, cases, continuous=False):
    lines = [str(len(cases))]
    for n, r, vol, days, legs in cases:
        expiry = START + timedelta(days=n)
        header = f'{START} {expiry} {expiry+timedelta(days=80)} 100 {math.exp(-r*n/365):.17g} 1 {len(legs)} 1000 1000'
        if not continuous:
            header += f' {len(days)}'
        lines.append(header)
        if not continuous:
            lines.extend(str(START+timedelta(days=d)) for d in days)
        lines.extend(f'{s} {k} {vol:.17g}' for s,k in legs)
    result = subprocess.run([exe], input='\n'.join(lines)+'\n', text=True, capture_output=True, check=True)
    rows = list(csv.DictReader(io.StringIO(result.stdout)))
    assert len(rows)==sum(len(case[-1]) for case in cases)
    assert all(x['status']=='0' for x in rows)
    return rows


def reference(n,r,v,days,legs):
    val = qdate(START)
    dc = ql.Actual365Fixed()
    ql.Settings.instance().evaluationDate=val
    f=ql.QuoteHandle(ql.SimpleQuote(100.))
    rates=ql.YieldTermStructureHandle(ql.FlatForward(val,r,dc))
    vol=ql.BlackVolTermStructureHandle(ql.BlackConstantVol(val,ql.NullCalendar(),v,dc))
    process=ql.BlackProcess(f,rates,vol)
    fd=ql.FdBlackScholesVanillaEngine(process,1300,1300,4)
    dates=[val+d for d in sorted(set(days)|{n})]
    prices=[]
    for side,k in legs:
        opt=ql.VanillaOption(ql.PlainVanillaPayoff(side,k),ql.BermudanExercise(dates))
        opt.setPricingEngine(fd)
        prices.append(opt.NPV())
    return prices


def quadrature(n,r,vol,d,side,k):
    end, first = (n-d)/365,d/365
    w=vol*math.sqrt(end)
    wd=vol*math.sqrt(first)
    def fn(z):
        f=100.*math.exp(-wd*wd/2+wd*z)
        d1=math.log(f/k)/w+w/2
        eu=math.exp(-r*end)*side*(f*ndtr(side*d1)-k*ndtr(side*(d1-w)))
        return max(side*(f-k), eu)*math.exp(-z*z/2)/math.sqrt(2*math.pi)
    return math.exp(-r*first)*quad(fn,-13,13,epsabs=1e-11,limit=300)[0]


def main(berm, american):
    legs = list(itertools.product((1,-1),(85.,100.,115.)))
    cases=[]
    for n,r,v in itertools.product((30,91,365),(.05,.12),(.20,.45)):
        for ds in ([n//2],[0,n//3,2*n//3,n],list(range(0,n,7))):
            cases.append((n,r,v,ds,legs))
    rows = run_cli(berm,cases)
    p = iter(rows)
    ql_errors=[]
    q_errors=[]
    for n,r,v,ds,legs in cases:
        for (s,k),ref in zip(legs,reference(n,r,v,ds,legs)):
            native=float(next(p)['price'])
            ql_errors.append(abs(ref-native))
            if len(ds)==1:
                q_errors.append(abs(quadrature(n,r,v,ds[0],s,k)-native))
    assert max(ql_errors)<.0011 and max(q_errors)<.00035,(max(ql_errors),max(q_errors))

    # Identical horizon, rates and variance evolution. Monday-to-Friday
    # schedules are illustrative; not a particular exchange holiday calendar.
    report=[]
    for n,r,v in ((30,.12,.20),(365,.05,.20)):
        schedules=dict(european=[], weekly=list(range(0,n,7)),
                       weekdays=[d for d in range(n) if (START+timedelta(days=d)).weekday()<5])
        data={}
        for tag,ds in schedules.items():
            data[tag]=[float(x['price']) for x in run_cli(berm,[(n,r,v,ds,legs)])]
        data['american']=[float(x['price']) for x in run_cli(american,[(n,r,v,[],legs)],True)]
        for i,(s,k) in enumerate(legs):
            e,w,d,a=(data[tag][i] for tag in ('european','weekly','weekdays','american'))
            assert min(w-e,d-w,a-d)>-4e-5
            report.append(dict(days=n,rate=r,vol=v,side=s,strike=k,european=e,weekly=w,weekdays=d,
                               american=a,american_minus_weekdays=a-d,weekdays_minus_weekly=d-w))
    return dict(quantlib=ql.__version__,cases=len(ql_errors),maximum_difference=max(ql_errors),
                independent_cases=len(q_errors),quadrature_max_difference=max(q_errors),examples=report)


if __name__=='__main__':
    ber,amer,output=sys.argv[1:]
    result=json.dumps(main(ber,amer),indent=2)+'\n'
    Path(output).write_text(result)
    print(result)
