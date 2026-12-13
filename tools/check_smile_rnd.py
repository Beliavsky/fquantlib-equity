"""Pinned QuantLib/SciPy checks and the two Kahale wing choices."""
import argparse
import json
import math
import subprocess
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import ndtr


def run(exe,payload):
    p=subprocess.run([exe],input=payload,text=True,capture_output=True,check=True,timeout=90)
    return [r.split() for r in p.stdout.splitlines()]


def native(exe,mode,spec,lo,hi,k,probs,anchors=()):
    f,sd,rho,phi,n,nstd=spec
    hdr=[mode,f,sd,rho,phi,lo,hi,n,nstd,len(anchors),len(k),len(probs)]
    base=' '.join(map(str,hdr))+'\n'
    if anchors:
        base+=' '.join(map(str,anchors))+'\n'
    base+=''.join(f'{v}\n' for v in k)+''.join(f'{s} {v}\n' for s,v in probs)
    rows=run(exe,base)
    assert rows[0][0]=='FIT' and rows[0][1]=='0',rows
    laws=np.array([list(map(float,r[1:])) for r in rows[1:1+len(k)]])
    quant=np.array([list(map(float,r[1:])) for r in rows[1+len(k):]])
    return np.array(list(map(float,rows[0][2:]))),laws,quant


def exact_tail(k,side,f,sd,rho,phi,*_):
    z=phi*math.log(k/f)
    s=math.sqrt((z+rho)**2+1-rho*rho)
    v=sd*math.sqrt(.5*(1+rho*z+s))
    deriv=.25*sd*sd*phi*(rho+(z+rho)/s)/v
    d2=math.log(f/k)/v-.5*v
    return ndtr(side*d2)-side*math.exp(-.5*d2*d2)/math.sqrt(2*math.pi)*deriv


def comparisons(exe,ql):
    result=[]
    for name,spec in [('flat',(100.,.2,0.,0.,200,7.)),('skew',(100.,.2,-.55,2.,200,7.)),
                      ('wide_wings',(100.,.38,-.30,1.8,400,7.))]:
        ks=np.geomspace(65,165,24)
        probs=[(s,p) for s in (-1,1) for p in (1e-8,1e-5,.001,.005,.01,.05,.1,.25,.5)]
        bounds,laws,q=native(exe,0,spec,1e-5,1e8,ks,probs)
        assert np.all(laws[:,0]==0) and np.all(laws[:,3]==0) and np.all(q[:,0]==0)
        qr=run(ql,' '.join(map(str,(*spec,len(ks),len(probs))))+'\n'+
               ''.join(f'{k}\n' for k in ks)+''.join(f'{s} {p}\n' for s,p in probs))
        oracle_laws=np.array([[float(v) for v in r] for r in qr[:len(ks)]])
        oracle_q=np.array([float(r[0]) for r in qr[len(ks):]])
        independent=np.array([brentq(lambda k: exact_tail(k,s,*spec)-p,1e-5,1e8,xtol=5e-12)
                              for s,p in probs])
        exact_cdf=np.array([exact_tail(k,-1,*spec) for k in ks])
        cdf_err=max(abs(laws[:,1]-exact_cdf))
        qerr=max(abs(q[:,1]-oracle_q))
        indep=max(abs(q[:,1]-independent))
        pdferr=max(abs(laws[:,4]-oracle_laws[:,1]))
        ordinary=[i for i,(_,p) in enumerate(probs) if p>=.001]
        qerr_ordinary=max(abs(q[ordinary,1]-oracle_q[ordinary]))
        assert cdf_err<5e-8 and qerr_ordinary<5e-5 and indep<.001 and pdferr<3e-5, (
            name,cdf_err,qerr_ordinary,qerr,indep,pdferr)
        result.append(dict(model=name,laws=len(ks),quantiles=len(probs),max_cdf_analytic=float(cdf_err),
                           max_quantile_ql=float(qerr),max_quantile_ql_at_p_ge_001=float(qerr_ordinary),max_quantile_analytic=float(indep),max_density_ql=float(pdferr)))
    return result


def wing_comparison(exe):
    spec=(100.,.2,-.55,2.,400,6.)
    anchors=[90,96,104,114,125,140]
    strikes=[70.,80.,90.,100.,125.,140.,160.,180.]
    probs=[(-1,.01),(-1,.05),(-1,.25),(1,.25),(1,.05),(1,.01),(1,.001)]
    rows={}
    for mode in range(3):
        b,j,k=native(exe,mode,spec,2,1500,strikes,probs,anchors if mode else ())
        assert np.all(j[:,0]==0) and np.all(k[:,0]==0)
        rows[['input_synthetic','kahale_black','kahale_exponential'][mode]]=dict(
            fit_range=b.tolist(), cdf=j[:,1].tolist(),survival=j[:,2].tolist(),quantiles=k[:,1].tolist())
    b,_,q=native(exe,1,spec,min(anchors),max(anchors),[],probs,anchors)
    assert q[0,0]!=0 and q[1,0]!=0 and q[-1,0]!=0 and q[2,0]==0
    return dict(training=anchors,strikes=strikes,queries=probs,wing_assumptions=rows,
                anchored_only_range=b.tolist(),anchored_only_status=q[:,0].astype(int).tolist())


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('native',type=Path)
    p.add_argument('quantlib',type=Path)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    n,q=str(a.native.resolve()),str(a.quantlib.resolve())
    r=dict(reference=comparisons(n,q),wing_comparison=wing_comparison(n))
    out=json.dumps(r,indent=2)+'\n'
    if a.output:
        a.output.write_text(out,encoding='utf-8')
    print(out,end='')
