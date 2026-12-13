"""Compare one-factor ZABR with QuantLib, the full PDE, and the short formula."""
import argparse
import csv
import json
import math
import statistics
import subprocess
from pathlib import Path

import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply

from check_zabr_fd import mesh


def command(exe,data):
    return subprocess.run([exe],input=data,text=True,capture_output=True,check=True,timeout=180).stdout


def price_lv(exe,head,pairs,n,nt,raw,sd=6,reps=1):
    data=' '.join(map(str,(*head,n,nt,raw,sd,len(pairs),reps)))+'\n'
    data+=''.join(f'{side} {k}\n' for side,k in pairs)
    first,*rest=command(exe,data).splitlines()
    seconds=float(first.split()[1])
    vals=list(csv.DictReader(rest))
    assert len(vals)==len(pairs)
    assert all(int(x['status'])==0 for x in vals), (head,pairs,vals)
    return np.array([float(x['price']) for x in vals]),np.array([float(x['normal_local_vol']) for x in vals]),seconds


def reference_check(exe,ql):
    max_price=max_vol=0
    count=0
    for t in (.12,1,4):
        for g in (.75,1,1.25):
            header=(.03,t,.97,.08,.7,.2,-.3,g)
            pairs=[(-1 if k<.03 else 1,k) for k in (.017,.021,.027,.03,.033,.042,.057)]
            data=' '.join(map(str,(*header,len(pairs))))+'\n'+''.join(f'{s} {k}\n' for s,k in pairs)
            ref=np.fromstring(command(ql,data),sep=' ').reshape(len(pairs),2)
            values,vol,_=price_lv(exe,header,pairs,500,math.ceil(24*t),1)
            max_price=max(max_price,float(max(abs(values-ref[:,0])))*100/header[0])
            max_vol=max(max_vol,float(max(abs(vol-ref[:,1])))*100/header[0])
            count+=len(pairs)
    assert max_price<1e-5 and max_vol<1e-5,(max_price,max_vol)
    return dict(rows=count,max_price_gap_per_100=max_price,max_local_diffusion_gap_per_100=max_vol)


def same_grid(exe):
    f=100.
    t=.5
    beta=.87
    atm=.18
    nu=.32
    rho=-.58
    n=101
    upper=max(1.6,math.exp(6*atm*math.sqrt(t)*math.exp(.6*nu*math.sqrt(t))))
    x=mesh(0,upper,1,n)
    j=np.argmin(abs(x-1))
    h1=x[1:-1]-x[:-2]
    h2=x[2:]-x[1:-1]
    z=nu*np.expm1((1-beta)*np.log(x[1:-1]))/((beta-1)*atm)
    a2=(atm*x[1:-1]**beta)**2*((z-rho)**2+1-rho*rho)
    down=a2/(h1*(h1+h2))
    up=a2/(h2*(h1+h2))
    mat=diags([np.r_[down,0],np.r_[0,-(down+up),0],np.r_[0,up]],[-1,0,1],format='csr')
    target=f*expm_multiply(t*mat,np.maximum(1-x,0))[j]
    steps=[]
    head=(f,t,1,atm*f**(1-beta),beta,nu,rho,1)
    for nt in (20,40,80,160,320):
        price,*_=price_lv(exe,head,[(1,f)],n,nt,0)
        steps.append(dict(nt=nt,abs_error=float(abs(price[0]-target))))
    assert steps[-1]['abs_error']<steps[0]['abs_error']/40
    return dict(target_price=float(target),steps=steps)


def price_full(exe,head,pairs,grid):
    f,t,df,*params=head
    data=''.join(' '.join(map(str,(side,f,k,t,df,*params,*grid,0,6)))+'\n' for side,k in pairs)
    rows=list(csv.DictReader(command(exe,data).splitlines()))
    assert all(int(x['status'])==0 for x in rows)
    return sum(float(x['cpu_seconds']) for x in rows)


def compare(exe,full,panel_json):
    out=[]
    for panel in json.loads(panel_json.read_text())['panels']:
        name,t,g=panel['panel'],panel['years'],panel['gamma']
        f=100.
        head=(f,t,1,.18*f**.12,.88,.27,-.5,g)
        pairs=[(-1 if k<100 else 1,k) for k in panel['strikes']]
        low,_,tlo=price_lv(exe,head,pairs,801,max(120,math.ceil(120*t)),0,reps=7)
        reps=[price_lv(exe,head,pairs,1601,max(200,math.ceil(240*t)),0,reps=7) for _ in range(3)]
        hi=reps[0][0]
        thi=statistics.median(r[2] for r in reps)
        highwide,*_=price_lv(exe,head,pairs,2401,max(200,math.ceil(240*t)),0,sd=7.5)
        fd=np.array(panel['grids'][2]['fd'])
        short=np.array(panel['grids'][2]['short'])
        g0=panel['grids'][0]
        fullseconds=statistics.median(price_full(full,head,pairs,[g0['nx'],g0['ny'],g0['nt']]) for _ in range(3))
        out.append(dict(panel=name,years=t,gamma=g,strikes=panel['strikes'],full_reference=fd.tolist(),
                        short_prices=short.tolist(),lv_prices=hi.tolist(),lv_default=low.tolist(),
                        max_short_vs_full=float(max(abs(short-fd))),max_lv_vs_full=float(max(abs(hi-fd))),
                        max_lv_grid_change=float(max(abs(hi-low))),max_lv_wider_grid_change=float(max(abs(hi-highwide))),
                        lv_default_seconds=tlo,lv_refined_seconds=thi,full_default_seconds=fullseconds))
    return out


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('native',type=Path)
    p.add_argument('quantlib',type=Path)
    p.add_argument('full',type=Path)
    p.add_argument('--output',type=Path)
    p.add_argument('--panels',type=Path,default=Path(__file__).resolve().parent.parent/'benchmarks/zabr_fd.json')
    a=p.parse_args()
    n,q,f=[str(v.resolve()) for v in (a.native,a.quantlib,a.full)]
    res=dict(quantlib=reference_check(n,q),independent=same_grid(n),panels=compare(n,f,a.panels))
    report=json.dumps(res,indent=2)+'\n'
    if a.output:
        a.output.write_text(report,encoding='utf-8')
    print(report,end='')
