"""Independent beta=.5 cash-event oracle, with explicit zero-probability mass."""
from math import exp, expm1
from pathlib import Path
from functools import lru_cache
import csv
import itertools

import numpy as np
from scipy.special import ive, roots_legendre
from scipy.stats import ncx2

def scale_for(alpha, b, h):
    return alpha**2 / 2 * (h if b == 0 else expm1(b*h)/b)

def european(s, k, h, alpha, b, r, side):
    scale = scale_for(alpha,b,h)
    f = np.asarray(s)*exp(b*h)
    mu = f/scale
    y = k/scale
    if side == 1:
        value = f*ncx2.sf(2*y,4,2*mu)-k*ncx2.cdf(2*mu,2,2*y)
    else:
        value = k*ncx2.sf(2*mu,2,2*y)-f*ncx2.cdf(2*y,4,2*mu)
    return exp(-r*h)*value

@lru_cache
def mesh(order, edges):
    x, w = roots_legendre(order)
    return (np.concatenate([lo+(hi-lo)*(x+1)/2 for lo,hi in zip(edges,edges[1:])]),
            np.concatenate([w*(hi-lo)/2 for lo,hi in zip(edges,edges[1:])]))

def expect(s, h, alpha, b, values, edges, order):
    points, weights = mesh(order,tuple(sorted(set(edges))))
    scale = scale_for(alpha,b,h)
    u = np.asarray(s)[..., None] * exp(b*h) / scale
    y = points/scale
    density = (np.exp(-(np.sqrt(u)-np.sqrt(y))**2)*np.sqrt(u/y)
               *ive(1,2*np.sqrt(u*y))/scale)
    return np.exp(-u[...,0])*values(0.) + np.sum(density*weights*values(points),axis=-1)

def row(case, side, k, style, order):
    if case == 1:
        s,alpha,r,q,t,d1,j1 = 100.,1.8,.05,.01,.75,.375,12.
        limit = 450.
    else:
        s,alpha,r,q,t,d1,j1 = .07,.4,.15,0.,2.,.5,.035
        limit = 4.8
    b = r-q
    if style==3:
        # Two scheduled drops, with no exercise before expiry.
        d2,j2=t*.8,j1*.5
        def value(pre):
            post=np.maximum(0.,pre-j1)
            return exp(-r*(d2-d1))*expect(post,d2-d1,alpha,b,
                lambda z:european(np.maximum(0.,z-j2),k,t-d2,alpha,b,r,side),
                [0.,j2,k+j2,limit],order)
    else:
        def value(pre):
            post=np.maximum(0.,pre-j1)
            cont=european(post,k,t-d1,alpha,b,r,side)
            if style==0: return cont
            return np.maximum(cont,side*((pre if style==1 else post)-k))
    edges=[0.,j1,k,k+j1,limit]
    # Add knots at the independently solved exercise threshold(s) to
    # avoid asking fixed quadrature to resolve a kink by chance.
    if style in (1,2):
        from scipy.optimize import brentq
        def gap(pre):
            post=max(0.,pre-j1)
            return side*((pre if style==1 else post)-k)-european(post,k,t-d1,alpha,b,r,side)
        probe=np.linspace(0.,limit,81)
        for lo,hi in zip(probe,probe[1:]):
            if gap(lo)*gap(hi)<0:
                edges.append(brentq(gap,lo,hi,xtol=1e-14))
    return exp(-r*d1)*expect(s,d1,alpha,b,value,edges,order)

def main():
    path=Path(__file__).resolve().parents[1]/"fixtures"/"cev_cash_quadrature.csv"
    with path.open("w",newline="") as f:
        out=csv.writer(f,lineterminator="\n")
        out.writerow("fixture side strike exercise price".split())
        for case,side,style in itertools.product((1,2),(-1,1),range(4)):
            for k in ([85.,100.,115.] if case==1 else [.03,.07,.12]):
                x=row(case,side,k,style,128)
                y=row(case,side,k,style,256)
                assert abs(x-y)<3e-9, (case,side,k,style,x,y)
                out.writerow([case,side,k,style,format(y,".17g")])

if __name__=="__main__":
    main()
