"""Pinned QuantLib map checks and independent European integration."""
import argparse
import json
import math
import subprocess
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.interpolate import BarycentricInterpolator
from scipy.optimize import brentq
from scipy.special import ndtr, ndtri
from numpy.polynomial.hermite_e import hermegauss


def run(exe,data):
    return subprocess.run([exe],input=data,text=True,capture_output=True,check=True,timeout=180).stdout


def vol(k, f, atm, rho, phi):
    x=phi*np.log(k/f)
    return atm*np.sqrt(.5*(1+rho*x+np.sqrt((x+rho)**2+(1-rho)*(1+rho))))


def black(side,f,k,s,d):
    d1=math.log(f/k)/s+s/2
    d2=d1-s
    return d*side*(f*ndtr(side*d1)-k*ndtr(side*d2))


def gaussian_pdf(z):
    return math.exp(-z*z/2)/math.sqrt(2*math.pi)


def cdf(k,f,t,atm,rho,phi):
    s=vol(k,f,atm,rho,phi)*math.sqrt(t)
    d2=math.log(f/k)/s-s/2
    b=math.sqrt(t)*(vol(1.001*k,f,atm,rho,phi)-vol(.999*k,f,atm,rho,phi))/.002
    return ndtr(-d2)+gaussian_pdf(d2)*b


def sliced_polynomial(order,times,t,s,r,q,atm,rho,phi,p):
    x,_=hermegauss(order)
    if p:
        x*=ndtri(p)/x[-1]
    values=[]
    for date in times:
        f=s*math.exp((r-q)*date)
        values.append([brentq(lambda k: cdf(k,f,date,atm,rho,phi)-prob,f*.0001,f*10000,xtol=3e-12)
                       for prob in ndtr(x)])
    y=[np.interp(t,times,qs) for qs in np.array(values).T]
    return BarycentricInterpolator(x,y)


def payoff_polynomial(poly,side,k,discount):
    grid=np.linspace(-12,12,1001)
    py=poly(grid)-k
    zeros=[brentq(lambda z: poly(z)-k,l,r) for l,r,a,b in zip(grid[:-1],grid[1:],py[:-1],py[1:],strict=True)
           if a*b<0]
    edge=[-12,*zeros,12]
    return discount*sum(quad(lambda z: side*(poly(z)-k)*gaussian_pdf(z),a,b,epsabs=1e-11)[0]
                        for a,b in zip(edge[:-1],edge[1:],strict=True) if side*(poly((a+b)/2)-k)>0)


def main(exe,ql):
    z=[-3.,-2.,-.5,0.,.7,1.5,2.,3.]
    r,q,spot=.03,.01,100.
    maturities=[182,365,730]
    rows=[]
    for name,order,day,atm,rho,phi,p in [
            ('flat_control',9,365,.25,0,0,0),
            ('flat_folding_stress',3,365,1.3,0,0,0),
            ('skew_order_5',5,365,.20,-.55,2.,0),
            ('skew_order_9',9,365,.20,-.55,2.,0),
            ('skew_order_13',13,365,.20,-.55,2.,0),
            ('skew_tail_999',9,365,.20,-.55,2.,.999),
            ('skew_between_pillars',9,270,.20,-.55,2.,.999),
            ('two_year_wings',9,730,.20,-.55,2.,0)]:
        t=day/365
        f=spot*math.exp((r-q)*t)
        df=math.exp(-r*t)
        head=f'{order} {len(maturities)} {spot} {r} {q} {atm} {rho} {phi} {p}\n'
        head+=' '.join(map(str,maturities))+'\n'
        state=''.join(f'{x}\n' for x in z)
        pairs=[(-1 if x<1 else 1,f*x) for x in [.65,.70,.75,.80,.85,.90,.95,.98,1.02,1.05,1.10,1.15,1.25,1.35,1.45]]
        values=run(exe,head+f'{day} {len(z)} {len(pairs)}\n'+state+''.join(f'{s} {k}\n' for s,k in pairs))
        lines=[line.split() for line in values.splitlines()]
        diag=np.array([float(x) for x in lines[0][1:]])
        maps=np.array([float(x[2]) for x in lines[1:1+len(z)]])
        records=lines[1+len(z):]
        assert len(records)==len(pairs) and all(int(x[1])==0 for x in records)
        pv=np.array([float(x[3]) for x in records])
        qt=np.fromstring(run(ql,head+f'{day} {len(z)}\n'+state),sep=' ')
        assert len(qt)==len(maps)
        native_ql=float(np.max(abs(maps-qt)))
        assert native_ql<1e-5,(name,native_ql)
        poly=sliced_polynomial(order,np.array(maturities)/365,t,spot,r,q,atm,rho,phi,p)
        polys=poly(z)
        assert max(abs(maps-polys))<1e-7,(name,max(abs(maps-polys)))
        external=np.array([payoff_polynomial(poly,s,k,df) for s,k in pairs])
        max_quad=float(max(abs(external-pv)))
        assert max_quad<2e-7,(name,max_quad)
        target=np.array([black(s,f,k,float(vol(k,f,atm,rho,phi))*math.sqrt(t),df) for s,k in pairs])
        delta=pv-target
        rows.append(dict(case=name,days=day,order=order,tail_probability=p,forward=f,
                     implied_forward=diag[0],forward_gap=diag[1],negative_probability=diag[2],fold_probability=diag[3],
                     maximum_ql_map_gap=native_ql,maximum_quadrature_price_gap=max_quad,
                     maximum_target_price_gap=float(max(abs(delta))),
                     rms_target_price_gap=float(np.sqrt(np.mean(delta**2))),
                     strikes=[k for _,k in pairs],native_prices=pv.tolist(),target_prices=target.tolist()))
    return rows


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('native',type=Path)
    p.add_argument('quantlib',type=Path)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    result=main(str(a.native.resolve()),str(a.quantlib.resolve()))
    report=json.dumps(result,indent=2)+'\n'
    if a.output:
        a.output.write_text(report,encoding='utf-8')
    print(report,end='')
