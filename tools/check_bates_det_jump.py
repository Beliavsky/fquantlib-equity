"""QuantLib 1.41 and independent Poisson-mixture checks for both jump laws."""
import argparse
import csv
from io import StringIO
import math
from pathlib import Path
import subprocess

import numpy as np
from scipy.integrate import quad

from check_bates_double_exp import black_call, mixture

FRONT=(4.,4.,.3)
BACK=(.2,4.,1.5359212946980743)
H_STOCH=(.04,1.3,.045,.45,-.65)
H_DET=(.04,1.3,.04,0.,-.65)


def normal_mix(s,t,r,q,h,count,mean,sd,side,k):
    v,kappa,theta,*_=h
    w=-math.expm1(-kappa*t)/(kappa*t) if kappa else 1.
    variance=t*(w*v+(1-w)*theta)
    f=s*math.exp((r-q)*t)
    eta=mean+.5*sd**2
    compensated=f*math.exp(-count*math.expm1(eta))
    price=0.
    n=0
    mass=math.exp(-count)
    while n<80:
        if n>count+10 and mass<1.e-20:
            break
        price+=mass*black_call(compensated*math.exp(n*eta),k,math.sqrt(variance+n*sd**2))
        n+=1
        mass*=count/n
    return math.exp(-r*t)*(price if side==1 else price-f+k)


def mass(t,profile):
    l0,a,lr=profile
    return quad(lambda u:l0*math.exp(-a*u)-lr*math.expm1(-a*u),0,t,epsabs=1.e-25,epsrel=1.e-12)[0]


def encode(cases,native):
    lines=[]
    for kind,s,days,r,q,h,p,jumps,opts in cases:
        t=days/365 if native else days
        lines.append([kind,len(opts),s,t,r,q,*h,*p,*jumps])
        lines.extend(opts)
    return ''.join(' '.join(map(str,row))+'\n' for row in lines)


def run(exe,text):
    p=subprocess.run([str(exe.resolve())],input=text,text=True,capture_output=True,check=True,timeout=180)
    return list(csv.DictReader(StringIO(p.stdout)))


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('native',type=Path)
    ap.add_argument('quantlib_oracle',type=Path)
    ap.add_argument('--write-fixture',type=Path)
    ap.add_argument('--write-holdout',type=Path)
    a=ap.parse_args()
    cases=[]
    for kind,j in ((0,(-.12,.18,0.)),(1,(.08,.23,.25))):
        for d in (14,90,182,365,1095):
            for profile,h in ((FRONT,H_STOCH),(BACK,(.024,.6,.055,.77,.45)),((1.4,.25,2.3),H_STOCH)):
                f=100*math.exp(.03*d/365)
                opts=[(side,f*k) for k in (.65,.85,1.,1.15,1.45) for side in (1,-1)]
                cases.append((kind,100.,d,.04,.01,h,profile,j,opts))
    native=run(a.native,encode(cases,True))
    oracle=run(a.quantlib_oracle,encode(cases,False))
    assert len(native)==len(oracle)==300
    err=[]
    for x,y in zip(native,oracle,strict=True):
        i=int(x['strip'])-1
        _,_,days,_,_,_,profile,_,_=cases[i]
        assert x['status']=='0' and x['strip_scalar_fallbacks']=='0',x
        assert (x['strip'],x['row'])==(y['strip'],y['row']),(x,y)
        assert abs(float(x['cumulative_intensity'])-mass(days/365,profile))<2.e-12
        err.append(abs(float(x['price'])-float(y['price'])))
    assert max(err)<2.e-6,max(err)
    print(f'{len(err)} QuantLib C++ prices (both laws): max absolute error {max(err):.10g}',flush=True)

    # Half-year fixture uses exactly 0.5 years (182.5 days), only for
    # the native/independent comparison, not for the date-based C++ CLI.
    probes=[]
    fixture=[]
    for kind,j in ((0,(-.12,.18,0.)),(1,(.08,.23,.25))):
        for h in (H_DET,H_STOCH):
            for d in (182.5,365.):
                for prof in (FRONT,BACK):
                    opts=[(side,k) for k in (75.,100.,125.) for side in (1,-1)]
                    case=(kind,100.,d,.06,.06,h,prof,j,opts)
                    fixture.append(case)
                    if h==H_DET:
                        probes.append(case)
    for kind,j in ((0,(-.12,.18,0.)),(1,(.07,.18,.26))):
        for d,prof in ((1.,(0.,1.e-8,2.)),(182.5,(0.,4.,2.)),(365.,(1.,4.,0.)),(365.,(1.5,0.,9.))):
            probes.append((kind,100.,d,.06,.06,H_DET,prof,j,[(1,100.),(-1,85.),(1,125.)]))
    if a.write_fixture:
        a.write_fixture.write_text(encode(fixture,True),encoding='ascii')
    prices=run(a.native,encode(probes,True))
    errs=[]
    for row in prices:
        ix,jx=int(row['strip'])-1,int(row['row'])-1
        kind,s,d,r,q,h,prof,j,opts=probes[ix]
        t=d/365
        count=mass(t,prof)
        side,k=opts[jx]
        assert row['status']=='0',row
        assert abs(float(row['cumulative_intensity'])-count)<=max(abs(count)*1e-12,1.e-27)
        if kind==0:
            ref=normal_mix(s,t,r,q,h,count,*j[:2],side,k)
            tol=2.e-7
        else:
            fixed_case=(s,d,r,q,*h,count/t,*j)
            ref=mixture(fixed_case,side,k,90)
            tol=3.e-7+2*abs(ref-mixture(fixed_case,side,k,72))
        e=abs(float(row['price'])-ref)
        errs.append(e)
        assert e<tol,(row,probes[ix],ref,tol)
    print(f'{len(errs)} independent mixture prices (incl. exact and tiny decay): max absolute error {max(errs):.10g}')

    rows=run(a.native,encode(fixture,True))
    out=[]
    for i in range(0,len(fixture),2):
        l,r=fixture[i:i+2]
        n=len(l[-1])
        f=np.array([float(x['price']) for x in rows[i*n:(i+1)*n]])
        b=np.array([float(x['price']) for x in rows[(i+1)*n:(i+2)*n]])
        assert np.all(np.isfinite(f)) and np.all(np.isfinite(b))
        if l[2]==365.:
            assert max(abs(f-b))<2.e-9
        else:
            assert f[2]-b[2]>.75
        for ix,(side,k) in enumerate(l[-1]):
            out.append((l[0],l[5][3],l[2]/365,side,k,mass(l[2]/365,l[6]),mass(r[2]/365,r[6]),f[ix],b[ix],f[ix]-b[ix]))
    if a.write_holdout:
        with a.write_holdout.open('w',encoding='ascii',newline='') as f:
            w=csv.writer(f,lineterminator='\n')
            w.writerow(['law','vol_of_vol','years','side','strike','front_count','back_count','front_price','back_price','difference'])
            w.writerows(out)
    print('Both laws, stochastic and deterministic variance: matched 1Y strips and separated 6M prices.')


if __name__=='__main__':
    main()
