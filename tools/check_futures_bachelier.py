"""Compare the dated normal futures CLI with QuantLib and independent integrals."""
from datetime import date, timedelta
import itertools
import json
import math
from pathlib import Path
import sys

import QuantLib as ql
from scipy.integrate import quad

from check_futures_black76 import run


def density(z):
    return math.exp(-z*z/2)/math.sqrt(2*math.pi)


def independent_premium(side, f, k, df, sd):
    x = abs(f-k)/sd
    # Positive integrand. Rescale integration variable by max(1,x) so
    # the very small normal density is not measured by absolute quadrature tolerance.
    scale = max(1.,x)
    v, _ = quad(lambda z: z*math.exp(-x*z/scale-0.5*(z/scale)**2),
                0., math.inf, epsabs=1e-13, epsrel=1e-13)
    return df*(max(0.,side*(f-k)) + sd*density(x)*v/scale**2)


def check(exe):
    today=date(2026,1,1)
    rows_in=[]
    strikes=(-85.,-20.,-5.,0.,7.,20.,150.)
    for days,f,rate,style in itertools.product((1,91,365),strikes,(-.025,.0,.06),(1,2)):
        expiry=today+timedelta(days=days)
        items=list(itertools.product((1,-1),strikes,(2.,10.,30.)))
        rows_in.append((today,expiry,expiry+timedelta(days=79),f,math.exp(-rate*days/365),style,items))
    rows=iter(run(exe,rows_in))
    mx=dict.fromkeys(('price','delta','gamma','vega'),0.)
    n=0
    for a,b,c,f,d,mode,items in rows_in:
        rt=math.sqrt((b-a).days/365)
        df=d if mode==1 else 1.
        for s,k,v in items:
            sd=v*rt
            z=(f-k)/sd
            expected=(ql.bachelierBlackFormula(s,k,f,sd,df),
                      s*df*.5*math.erfc(-s*z/math.sqrt(2)),
                      df*density(z)/sd,df*density(z)*rt)
            row=next(rows)
            assert int(row['status'])==0
            for key,e in zip(mx,expected):
                mx[key]=max(mx[key],abs(float(row[key])-e))
            n+=1
    assert next(rows,None) is None and max(mx.values())<2e-12,mx

    expiry=today+timedelta(days=91)
    rt=math.sqrt((expiry-today).days/365)
    deliveries=expiry+timedelta(days=79)
    inputs=[]
    expected=[]
    for f, k, s, mode in itertools.product((-20.,0.,20.),(-15.,0.,5.,25.),(1,-1),(1,2)):
        inputs.append((today,expiry,deliveries,f,.99,mode,[(s,k,5/rt)]))
        expected.append(independent_premium(s,f,k,.99 if mode==1 else 1.,5.))
    app=run(exe,inputs)
    distances=[abs(float(row['price'])-v) for row,v in zip(app,expected)]
    assert len(distances)==48 and max(distances)<2e-13
    tails=[]
    for x in (12,25,35):
        data=run(exe,[(today,expiry,deliveries,-20.,.99,1,[(1,-20+5*x,5/rt)])])[0]
        pr=float(data['price'])
        ref=independent_premium(1,-20.,-20+5*x,.99,5.)
        err=abs(pr/ref-1.)
        assert pr>0 and err<1e-10
        tails.append(dict(standard_deviations=x,premium=pr,independent=ref,relative_error=err))

    a,b=run(exe,[(today,expiry,deliveries,-20.,.99,mode,[(1,-15.,5/rt)]) for mode in (1,2)])
    return dict(quantlib_version=ql.__version__,cases=n,max_price_difference_vs_quantlib=mx.pop('price'),
                max_greek_difference_vs_closed_form=mx, independent_price_cases=len(distances),
                max_independent_price_difference=max(distances), deep_tail=tails,
                example=dict(premium=float(a['price']),daily_margined_quote=float(b['price'])))


if __name__=='__main__':
    result=json.dumps(check(sys.argv[1]),indent=2)+'\n'
    Path(sys.argv[2]).write_text(result)
    print(result)
