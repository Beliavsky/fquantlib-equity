"""Check signed-normal Bermudan premiums with independent integration and a lattice."""
import csv
from datetime import date,timedelta
import io
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr

START=date(2026,1,5)


def normal_option(s,f,k,w):
    z=s*(f-k)/w
    return s*(f-k)*ndtr(z)+w*math.exp(-z*z/2)/math.sqrt(2*math.pi)


def witness(s,f,k,n,y,vol,r):
    t=y/365
    rem=(n-y)/365
    def value(z):
        mid=f+vol*math.sqrt(t)*z
        ev=math.exp(-r*rem)*normal_option(s,mid,k,vol*math.sqrt(rem))
        return max(ev,s*(mid-k))*math.exp(-z*z/2)/math.sqrt(2*math.pi)
    return math.exp(-r*t)*quad(value,-13.,13.,epsabs=2e-12,epsrel=2e-12,limit=250)[0]


def additive_tree(s,f,k,n,dates,vol,r,substeps):
    # Arithmetic Brownian lattice, with each exercise date on a timestep.
    steps=n*substeps
    h=vol*math.sqrt(1/(365*substeps))
    d=math.exp(-r/(365*substeps))
    points=f+h*(2*np.arange(steps+1)-steps)
    prices=np.maximum(0.,s*(points-k))
    date_steps={day*substeps for day in dates}
    for j in range(steps-1,-1,-1):
        prices=(d/2)*(prices[:-1]+prices[1:])
        points=points[:-1]+h
        if j in date_steps:
            prices=np.maximum(prices,s*(points-k))
    return float(prices[0])


def run(exe,cases,grid):
    lines=[str(len(cases))]
    for n,r,v,dates,legs in cases:
        expiry=START+timedelta(days=n)
        f=legs[0][2]
        assert all(f==j[2] for j in legs)
        lines.append(f'{START} {expiry} {expiry+timedelta(days=80)} {f} {math.exp(-r*n/365):.17g} '
                     f'1 {len(legs)} {grid} {len(dates)}')
        lines.extend(str(START+timedelta(days=d)) for d in dates)
        lines.extend(f'{s} {k} {v}' for s,k,_ in legs)
    output=subprocess.run([exe],input='\n'.join(lines)+'\n',text=True,capture_output=True,check=True).stdout
    result=list(csv.DictReader(io.StringIO(output)))
    assert len(result)==sum(len(k[-1]) for k in cases)
    assert all(x['status']=='0' for x in result)
    return result


def check(exe):
    data=[]
    targets=[]
    for n,r,v,f in itertools.product((30,91,365),(.03,.12),(8.,20.),(-20.,0.,30.)):
        w=v*math.sqrt(n/365)
        legs=[(s,f+a*w,f) for s,a in itertools.product((1,-1),(-1.5,0.,1.5))]
        dates=[n//2]
        targets.extend(witness(s,f,k,n,dates[0],v,r) for s,k,f in legs)
        data.append((n,r,v,dates,legs))
    coarse=run(exe,data,240)
    fine=run(exe,data,960)
    ec=[abs(float(a['price'])-b) for a,b in zip(coarse,targets)]
    ef=[abs(float(a['price'])-b) for a,b in zip(fine,targets)]
    assert max(ef)<0.00025 and max(ef)<max(ec)/4,(max(ec),max(ef))
    ds=[(14,[0,3,9]),(30,[0,7,14,21,28]),(91,[0,10,29,50,75])]
    legs=[(1,-25.,-20.),(-1,-15.,-20.),(1,-20.,-20.),(-1,-20.,-20.)]
    inputs=[(n,.12,15.,dates,legs) for n,dates in ds]
    native=run(exe,inputs,1200)
    ref=[additive_tree(s,f,k,n,dates,v,r,96) for n,r,v,dates,legs in inputs for s,k,f in legs]
    multi=max(abs(float(a['price'])-b) for a,b in zip(native,ref))
    assert multi<.0015,multi

    f,n,r,v=-20.,91,.12,12.
    legs=[(1,-25.,f),(-1,-15.,f),(1,-20.,f),(-1,-20.,f)]
    sets=[[],[n//2],list(range(0,n,7)),[d for d in range(n) if (START+timedelta(days=d)).weekday()<5]]
    table=[]
    for ds in sets:
        p=run(exe,[(n,r,v,ds,legs)],960)
        table.append([float(a['price']) for a in p])
    # Chosen weekly dates do not include day 45. Weekday set includes
    # both alternatives; compare both against it, not against each other.
    assert all(w>=max(a,b,c)-1e-7 for a,b,c,w in zip(*table))
    examples=[dict(side=s,strike=k,european=e,one_date=m,weekly=w,weekdays=d)
              for (s,k,_),e,m,w,d in zip(legs,*table)]
    return dict(one_date_cases=len(targets),coarse_max_error=max(ec),fine_max_error=max(ef),
                multiple_date_cases=len(ref),independent_additive_lattice_max_difference=multi,
                signed_examples=examples)


if __name__=='__main__':
    res=json.dumps(check(sys.argv[1]),indent=2)+'\n'
    Path(sys.argv[2]).write_text(res)
    print(res)
