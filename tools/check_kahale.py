"""QuantLib 1.44 fidelity and fixed held-out bid/ask repair comparison."""
import argparse
import json
import math
import subprocess
from pathlib import Path

import numpy as np
from scipy.special import ndtr


def black(s,f,k,v):
    a=math.log(f/k)/v+.5*v
    return s*(f*ndtr(s*a)-k*ndtr(s*(a-v)))


def solve(exe,f,h,anchors,queries,exp=0,lf=0,rf=0):
    payload=f'{f} {h} 1 1 {len(anchors)} {len(queries)} {exp} {lf} {rf}\n'
    payload+=''.join(' '.join(map(str,row))+'\n' for row in anchors)
    payload+=''.join(f'{s} {k}\n' for s,k in queries)
    lines=subprocess.run([exe],input=payload,text=True,capture_output=True,check=True).stdout.splitlines()
    return [int(v) for v in lines[0].split()[1:4]],[list(map(float,r.split()[1:])) for r in lines[1:]],lines[0]


def check(native,upstream):
    rows=[]
    for name,h,f,base,skew,iexp in [
            ('black',0,100,.2,0,0),('skew',0,100,.26,-.13,0),
            ('exponential',0,100,.21,-.08,1),('shifted',.003,.02,.2,0,0)]:
        fs=f+h
        anchors=[]
        for x in [.60,.70,.80,.90,1,1.12,1.25,1.45,1.65]:
            v=base+skew*math.log(x)+.03*(name!='black' and name!='shifted')*math.log(x)**2
            c=black(1,fs,fs*x,v)
            anchors.append((fs*x-h,c,c,c))
        query=[(-1 if x<1 else 1,fs*x-h) for x in np.linspace(.34,2.75,121)]
        ns,values,_=solve(native,f,h,anchors,query,exp=iexp)
        qs,refs,_=solve(upstream,f,h,anchors,query,exp=iexp)
        assert ns==qs and ns[0]==0,(name,ns,qs)
        assert all(r[0]==0 for r in values),(name,values)
        nval=np.array(values)
        qval=np.array(refs)
        err=max(abs(nval[:,1]-qval[:,0]))
        assert err<(fs*5e-8),(name,err)
        dig=nval[:,2]
        assert min(dig)>=-1e-10 and max(dig)<=1+1e-10 and max(np.diff(dig))<=1e-9
        ivzero=0
        for (s,k),r,q in zip(query,nval,qval,strict=True):
            if r[4]==0 and r[1]>1e-10*fs:
                assert abs(black(s,fs,k+h,r[3])-r[1])<5e-9*fs
                ivzero+=int(q[1]==0)
        rows.append(dict(case=name,rows=len(query),core=ns[1:],max_abs_price_gap=float(err),
                         quantitative_native_iv_with_zero_upstream=ivzero))
    # Signed forward control: the normalized unshifted QuantLib map
    # provides the price oracle when the original shifted setup is rejected.
    fs=.02
    raw=[(fs*x,c,c,c) for x,c in [(x,black(1,fs,fs*x,.2)) for x in [.60,.70,.80,.90,1,1.12,1.25,1.45,1.65]]]
    shifted=[(x-.03,*r) for x,*r in raw]
    quote=[(-1,-.015)]
    ns,values,_=solve(native,-.01,.03,shifted,quote)
    qs,refs,_=solve(upstream,fs,0,raw,[(-1,.015)])
    shifted_status,_,_=solve(upstream,-.01,.03,shifted,quote)
    assert ns==qs and abs(values[0][1]-refs[0][0])<1e-12
    assert values[0][4]==0 and abs(black(-1,fs,.015,values[0][3])-values[0][1])<1e-11
    return dict(panels=rows,negative_forward=dict(native_otm_put=values[0][1],native_iv=values[0][3],
                   direct_quantlib_status=shifted_status[0],equivalent_unshifted_price=refs[0][0]))


def replay(native,upstream):
    f=100.
    def oracle(k):
        y=math.log(k/f)
        return black(1,f,k,.21-.10*y+.05*y*y)
    strata=[]
    for name,train in [('sparse_even',[70,82,95,105,120,140]),
                       ('missing_left_wing',[90,96,104,114,125,140]),
                       ('missing_right_wing',[65,77,88,96,104,112])]:
        held=[k for k in range(60,151,2) if k not in train]
        anchors=[(k,oracle(k)-.015,oracle(k)+.015,oracle(k)) for k in train]
        fit,vals,_=solve(native,f,0,anchors,[(1,k) for k in held])
        assert fit[0]==0
        common=[(k,v) for k,v in zip(held,vals,strict=True) if v[5]==1 and v[0]==0]
        def stat(z,idx):
            e=[abs(v[idx]-oracle(k)) for k,v in z]
            return len(e),float(np.sqrt(np.mean(np.square(e)))),float(max(e)),int(sum(x<=.015 for x in e))
        printables=[(k,v) for k,v in zip(held,vals,strict=True) if v[0]==0]
        strata.append(dict(case=name,anchors=train,retained=fit[2]-fit[1]+1,total_heldout=len(held),
                            kahale_common=stat(common,1),convex_common=stat(common,6),
                            kahale_all=stat(printables,1),convex_missing=len(held)-len(common)))
    # Width-aware convex fit retains the full chain after moving the ATM mid.
    k=[80,90,100,110,120]
    c=[21,13,9,4,1.5]
    anchors=[(x,y if x!=100 else 7.5,y if x!=100 else 10.5,y) for x,y in zip(k,c,strict=True)]
    status,vs,fitline=solve(native,f,0,anchors,[(1,x) for x in k])
    assert fitline.split()[4]=='0'
    assert len(vs)==5
    witness=dict(raw_kahale_core=status,convex_fitted=[v[6] for v in vs])
    # With a forced interior last knot the native wing uses rebuilt slopes.
    bk=[70,80,90,100,110,120,130,145]
    anchor=[(x,c,c,c) for x,c in [(x,black(1,100,x,.2)) for x in bk]]
    bump=1e-4
    points=[(1,110-bump),(1,110),(1,110+bump)]
    fit,vs,_=solve(native,f,0,anchor,points,rf=5)
    qfit,qvs,_=solve(upstream,f,0,anchor,points,rf=5)
    assert fit[0]==0 and qfit[0]==0 and fit[2]==qfit[2]==5
    nv=(vs[2][1]+vs[0][1]-2*vs[1][1])/bump
    qv=(qvs[2][0]+qvs[0][0]-2*qvs[1][0])/bump
    assert abs(nv)<1e-4 and qv>.05,(nv,qv)
    return dict(holdout=strata,convex_mid_witness=witness,
                forced_wing_slope_jump=dict(native=nv,quantlib=qv,strike=110))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('native',type=Path)
    p.add_argument('quantlib',type=Path)
    p.add_argument('--output',type=Path)
    a=p.parse_args()
    n,q=str(a.native.resolve()),str(a.quantlib.resolve())
    b=dict(reference=check(n,q),replay=replay(n,q))
    out=json.dumps(b,indent=2)+'\n'
    if a.output:
        a.output.write_text(out,encoding='utf-8')
    print(out,end='')
