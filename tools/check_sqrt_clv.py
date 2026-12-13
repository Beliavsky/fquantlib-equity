"""QuantLib mapping parity, independent SciPy integration, and Normal CLV comparison."""
import argparse
import json
import math
import subprocess
from pathlib import Path

import numpy as np
from numpy.polynomial import Polynomial
from scipy.integrate import quad
from scipy.special import ndtr
from scipy.stats import ncx2


def run(exe,data):
    return subprocess.run([exe],input=data,text=True,capture_output=True,check=True,timeout=180).stdout.splitlines()


def smile(k,f,atm,rho,phi):
    z=phi*math.log(k/f)
    return atm*math.sqrt(.5*(1+rho*z+math.sqrt((z+rho)**2+1-rho*rho)))


def black(side,f,k,s,df):
    d1=math.log(f/k)/s+s/2
    return df*side*(f*ndtr(side*d1)-k*ndtr(side*(d1-s)))


def read_native(exe,head,date,npairs,points,pairs):
    n=len(points)
    payload=head+f'{date} {n} {npairs}\n' + ''.join(f'{x}\n' for x in points)
    payload+=''.join(f'{s} {k}\n' for s,k in pairs)
    rows=[r.split() for r in run(exe,payload)]
    assert len(rows)==1+n+npairs
    d=list(map(float,rows[0][1:]))
    maps=[float(r[2]) for r in rows[1:1+n]]
    assert all(int(r[1])==0 for r in rows[1+n:])
    prices=[float(r[3]) for r in rows[1+n:]]
    return d,np.array(maps),np.array(prices)


def unique_edges(poly,cut):
    roots=[float(x.real) for x in poly.roots() if abs(x.imag)<1e-8 and 0<x.real<cut]
    return [0.,*sorted(roots),cut]


def expectations(poly,dist,pairs,discount):
    cutoff=dist.ppf(1-2e-15)
    px=[]
    for side,k in pairs:
        arb=side*(poly-k)
        edge=unique_edges(arb,cutoff)
        px.append(discount*sum(quad(lambda x: arb(x)*dist.pdf(x),a,b,epsabs=5e-11)[0]
                               for a,b in zip(edge[:-1],edge[1:]) if arb((a+b)/2)>0))
    marks=[]
    for arb in (poly,poly.deriv()):
        edge=unique_edges(arb,cutoff)
        marks.append(sum(dist.cdf(b)-dist.cdf(a) for a,b in zip(edge[:-1],edge[1:]) if arb((a+b)/2)<0))
    mean=quad(lambda x: poly(x)*dist.pdf(x),0,cutoff,epsabs=5e-10)[0]
    return np.array(px),mean,marks


def checks(exe,ql,normal):
    ks=[.65,.70,.75,.80,.85,.90,.95,.98,1.02,1.05,1.10,1.15,1.25,1.35,1.45]
    mats=[182,365,730]
    f0,r,q=100.,.03,.01
    kappa,theta,sig,x0=1.,.04,.25,.04
    rows=[]
    for label,order,date,atm,rho,phi in [
            ('flat_control',7,365,.25,0,0),('flat_stress',3,365,1.3,0,0),
            ('skew_order_5',5,365,.2,-.55,2.),('skew_order_7',7,365,.2,-.55,2.),
            ('skew_order_9',9,365,.2,-.55,2.),('skew_between_pillars',7,270,.2,-.55,2.),
            ('two_year_wings',7,730,.2,-.55,2.)]:
        t=date/365
        f=f0*math.exp((r-q)*t)
        df=math.exp(-r*t)
        pairs=[(-1 if x<1 else 1,f*x) for x in ks]
        base=f'{order} {len(mats)} {f0} {r} {q} {atm} {rho} {phi}'
        dates=' '.join(map(str,mats))+'\n'
        head=base+f' {kappa} {theta} {sig} {x0} 0 0\n'+dates
        nhead=base+' 0\n'+dates
        points=[.1,.5,1,2,4,6,10,18,25,32]
        d,m,px=read_native(exe,head,date,len(pairs),points,pairs)
        dn,_,pn=read_native(normal,nhead,date,len(pairs),[],pairs)
        qr=run(ql,head+f'{date} {len(points)}\n'+''.join(f'{x}\n' for x in points))
        oracle_nodes=np.array([list(map(float,row.split())) for row in qr[:order*len(mats)]])
        refs=np.array([float(x) for x in qr[order*len(mats):]])
        assert len(m)==len(refs)
        err=max(abs(m-refs))
        assert err<2e-6,(label,err)
        fit=[]
        for j in range(len(mats)):
            nodes=oracle_nodes[order*j:order*(j+1)]
            fit.append(Polynomial.fit(nodes[:,0],nodes[:,1],order-1).convert())
        j=max(0,min(np.searchsorted(mats,date)-1,len(mats)-2))
        w=(date-mats[j])/(mats[j+1]-mats[j])
        poly=(1-w)*fit[j]+w*fit[j+1]
        dist=ncx2(4*kappa*theta/(sig*sig),4*kappa*math.exp(-kappa*t)*x0/(sig*sig*(-math.expm1(-kappa*t))))
        ext,mean,flaws=expectations(poly,dist,pairs,df)
        maxpx=max(abs(px-ext))
        assert maxpx<3e-6 and abs(d[0]-mean)<3e-6 and max(abs(np.array(d[2:4])-flaws))<1e-7, (label,maxpx,d,mean,flaws)
        truth=np.array([black(s,f,k,smile(k,f,atm,rho,phi)*math.sqrt(t),df) for s,k in pairs])
        rows.append(dict(case=label,days=date,order=order,max_quantlib_map_gap=float(err),
                         max_scipy_payoff_gap=float(maxpx),sqrt_forward_gap=d[1],normal_forward_gap=dn[1],
                         sqrt_negative=d[2],normal_negative=dn[2],sqrt_fold=d[3],normal_fold=dn[3],
                         sqrt_max_price_gap=float(max(abs(px-truth))),normal_max_price_gap=float(max(abs(pn-truth)))))
    return rows


def clipped_case(ql):
    data='5 1 100 .03 .01 .20 -.55 2 1 .04 .25 .04 .2 .9\n365\n365 0\n'
    rows=np.array([list(map(float,r.split())) for r in run(ql,data)])
    dist=ncx2(4*.04/.25**2,4*.04*math.exp(-1)/(.25**2*(-math.expm1(-1))))
    actual=dist.cdf(rows[[0,-1],0])
    assert abs(actual[0]-.2)>.01 and abs(actual[1]-.9)>.01
    return dict(requested=[.2,.9],compiled_upstream_endpoints=actual.tolist(),
                correctly_translated_raw_endpoints=dist.ppf([.2,.9]).tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('native',type=Path)
    p.add_argument('quantlib',type=Path)
    p.add_argument('normal',type=Path)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    n,q,norm=[str(x.resolve()) for x in (a.native,a.quantlib,a.normal)]
    out=json.dumps(dict(panels=checks(n,q,norm),clipped_upstream=clipped_case(q)),indent=2)+'\n'
    if a.output:
        a.output.write_text(out,encoding='utf-8')
    print(out,end='')
