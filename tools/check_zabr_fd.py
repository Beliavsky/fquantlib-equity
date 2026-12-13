"""QuantLib 1.44 compatibility, independent time oracle, and smile comparison."""
import argparse
import csv
import json
import math
import subprocess
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply


def pipe(exe, rows):
    data=''.join(' '.join(map(str,r))+'\n' for r in rows)
    return subprocess.run([exe],input=data,text=True,capture_output=True,check=True,timeout=180).stdout


def native(exe, rows, grid, raw=0, sd=6, configure_time=False):
    nx,ny,nt=grid
    data=[(*r,nx,ny,int(24*r[3]+1) if configure_time else nt,raw,sd) for r in rows]
    return list(csv.DictReader(pipe(exe,data).splitlines()))


def quantlib_check(exe, ql):
    rows=[]
    for t in (.12,1.,4.):
        for gamma in (.75,1.,1.25):
            for k in (.023,.025,.03,.037,.043):
                side=1 if k>=.03 else -1
                rows.append((side,.03,k,t,.97,.08,.7,.2,-.3,gamma))
    # Reference also on the unnormalized equity price scale where the
    # historical bounds do contain the forward and volatility.
    for t in (.25,1.):
        for k in (80.,100.,115.):
            rows.append((1,100,k,t,.97,.18*100**.12,.88,.22,-.55,1.))
    ref=np.array([float(s) for s in pipe(ql,rows).splitlines()])
    vals=native(exe,rows,(100,100,1),raw=1,configure_time=True)
    assert len(ref)==len(rows)
    assert np.all(np.isfinite(ref))
    assert all(int(v['status'])==0 for v in vals), vals
    price=np.array([float(v['fd']) for v in vals])
    err=abs(price-ref)
    normalized=err/np.array([r[1]/100 for r in rows])
    assert max(normalized)<1e-6, (rows[int(np.argmax(normalized))],max(normalized))
    return dict(prices=len(rows),max_absolute_price_gap=float(max(err)),
                max_gap_per_100_forward=float(max(normalized)))


def mesh(lo,hi,at,n):
    w=.1*(hi-lo)
    left,right=np.arcsinh((np.array([lo,hi])-at)/w)
    u=np.arange(n,dtype=float)/(n-1)
    if lo<at<hi:
        z=-left/(right-left)
        j=max(1,min(n-2,math.floor(z*(n-1)+.5)))
        u=np.interp(u,[0,j/(n-1),1],[0,z,1])
    result=at+w*np.sinh(left+(right-left)*u)
    result[[0,-1]]=[lo,hi]
    return result


def independent_time_check(exe):
    # Freeze exactly the spatial operator and use a sparse matrix exponential,
    # without an ADI step, Thomas factorization, or implicit damping.
    nx,ny=41,25
    t=.5
    f=k=100.
    m=(.16*100**.1,.9,.28,-.45,.8)
    a,b,nu,rho,g=m
    sx=a*f**(b-1)
    ymax=max(1.25,math.exp(6*nu*math.sqrt(t)))
    xmax=max(1.6,math.exp(6*sx*math.sqrt(t)*math.exp(.6*nu*math.sqrt(t))))
    split=max(4,min(nx-3,math.ceil(nx/xmax)))
    x=np.r_[mesh(0,1,1,split),mesh(1,xmax,1,nx-split+1)[1:]]
    y=mesh(0,ymax,1,ny)
    ic,jc=np.argmin(abs(x-1)),np.argmin(abs(y-1))

    def weights(z,i,d):
        ids=np.arange(i-1,i+2)
        dx=z[ids]-z[i]
        return ids,np.linalg.solve(dx**np.arange(3)[:,None]/np.array([1,1,2])[:,None],np.eye(3)[:,d])

    rows,cols,data=[],[],[]
    for j,Y in enumerate(y):
        for i,X in enumerate(x):
            at=i+nx*j
            def add(ii,jj,w):
                rows.append(at)
                cols.append(ii+nx*jj)
                data.append(w)
            bx,by=sx*Y*X**b,nu*Y**g
            if 0<i<nx-1:
                ids,coeff=weights(x,i,2)
                for ii,d in zip(ids,coeff,strict=True):
                    add(ii,j,bx*bx*d/2)
            if 0<j<ny-1:
                ids,coeff=weights(y,j,2)
                for jj,d in zip(ids,coeff,strict=True):
                    add(i,jj,by*by*d/2)
                if 0<i<nx-1:
                    idx,wx=weights(x,i,1)
                    idy,wy=weights(y,j,1)
                    for ii,wx1 in zip(idx,wx,strict=True):
                        for jj,wy1 in zip(idy,wy,strict=True):
                            add(ii,jj,rho*bx*by*wx1*wy1)
            elif j==ny-1:
                h=y[j]-y[j-1]
                add(i,j-1,by**2/h**2)
                add(i,j,-by**2/h**2)
    op=coo_matrix((data,(rows,cols)),shape=(nx*ny,nx*ny)).tocsr()
    exact=f*expm_multiply(t*op,np.tile(np.maximum(x-1,0),ny))[ic+nx*jc]
    times=[]
    for nt in (20,40,80,160,320):
        got=native(exe,[(1,f,k,t,1.,*m)],(nx,ny,nt))[0]
        assert int(got['status'])==0
        times.append(dict(time_steps=nt,error=abs(float(got['fd'])-exact)))
    assert times[-1]['error']<3e-5 and times[-1]['error']<times[0]['error']/20
    return dict(exact_same_grid_price=float(exact),refinements=times)


def panels(exe):
    result=[]
    for name,t,nu,rho,g in [('one_week',7/365,.27,-.5,1.),
                            ('one_month',1/12,.27,-.5,1.),
                            ('one_year',1.,.27,-.5,1.),
                            ('three_years',3.,.27,-.5,1.),
                            ('three_years_gamma_075',3.,.27,-.5,.75),
                            ('three_years_gamma_125',3.,.27,-.5,1.25)]:
        ks=[65.,80.,90.,100.,110.,120.,140.]
        rows=[(-1 if k<100 else 1,100.,k,t,1.,.18*100**.12,.88,nu,rho,g) for k in ks]
        counts=(max(80,math.ceil(96*t)),max(120,math.ceil(140*t)),max(180,math.ceil(200*t)))
        grids=[(161,81,counts[0],6.),(241,121,counts[1],6.),(321,161,counts[2],6.),(321,161,counts[2],7.5)]
        case=dict(panel=name,years=t,gamma=g,strikes=ks,grids=[])
        for nx,ny,nt,sd in grids:
            block=native(exe,rows,(nx,ny,nt),sd=sd)
            assert all(int(r['status'])==0 and int(r['short_status'])==0 for r in block), (name,grids,block)
            case['grids'].append(dict(nx=nx,ny=ny,nt=nt,domain=sd,total_cpu_seconds=sum(float(r['cpu_seconds']) for r in block),
                                      fd=[float(r['fd']) for r in block],short=[float(r['short']) for r in block]))
        case['worst_short_vs_fine']=max(abs(f-s) for f,s in zip(case['grids'][2]['fd'],case['grids'][2]['short'],strict=True))
        case['worst_fine_domain_change']=max(abs(f-s) for f,s in zip(case['grids'][2]['fd'],case['grids'][3]['fd'],strict=True))
        case['worst_fine_refinement_change']=max(abs(f-s) for f,s in zip(case['grids'][1]['fd'],case['grids'][2]['fd'],strict=True))
        result.append(case)
    return result


def long_dated_witness(exe):
    # Recheck the largest observed approximation gap at higher resolution.
    quote=(-1,100.,80.,3.,1.,.18*100**.12,.88,.27,-.5,1.25)
    checked=[]
    for nx,ny,nt,sd in ((481,201,720,6.),(641,241,900,6.),(641,241,900,7.5)):
        row=native(exe,[quote],(nx,ny,nt),sd=sd)[0]
        assert int(row['status'])==0 and int(row['short_status'])==0
        checked.append(dict(nx=nx,ny=ny,nt=nt,domain=sd,fd=float(row['fd']),short=float(row['short'])))
    assert min(v['short']-v['fd'] for v in checked)>.12
    assert max(v['fd'] for v in checked)-min(v['fd'] for v in checked)<.008
    return dict(quote=quote,checked=checked)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('native',type=Path)
    p.add_argument('quantlib',type=Path)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    ex,q=str(a.native.resolve()),str(a.quantlib.resolve())
    out=dict(quantlib=quantlib_check(ex,q),independent=independent_time_check(ex),panels=panels(ex),long_dated_witness=long_dated_witness(ex))
    report=json.dumps(out,indent=2)+'\n'
    if a.output:
        a.output.write_text(report,encoding='utf-8')
    print(report,end='')
