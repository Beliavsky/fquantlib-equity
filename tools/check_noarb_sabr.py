"""Check the native NoArbSabrSmileSection against QuantLib, SciPy and the SABR PDE."""
import argparse
import csv
import json
from math import asinh, atan, atanh, exp, log, sqrt
from pathlib import Path
import subprocess
import warnings

import numpy as np
import QuantLib as ql
from scipy.integrate import quad
from scipy.special import ive

from check_sabr_smile import fd_prices

KS=[.1,.15,.2,.35,.55,.7,.85,.95,1.,1.05,1.2,1.45,1.8,2.4]
WING=(7.981049259875519,.35,.8,-.6)


def native(exe,table,f,t,df,p,rows):
    data=" ".join(map(str,[f,t,df,*p,len(rows)]))+"\n"+"".join(f"{s} {k}\n" for s,k in rows)
    r=subprocess.run([exe,table],input=data,text=True,capture_output=True,check=True,timeout=30)
    header,*body=r.stdout.splitlines()
    d={k:float(v) for k,v in (a.split("=") for a in header[2:].split(","))}
    z=list(csv.DictReader(body))
    assert len(z)==len(rows) and all(int(x["status"])==0 for x in z)
    return d,{key:np.array([float(x[key]) for x in z]) for key in z[0]}


def independent(t,p,d,f,rows,df):
    alpha,beta,nu,rho=p
    atom=d["absorption"]
    center=d["internal_forward"]/f
    scale=1/(alpha*f**(beta-1)*(1-beta))
    z0=scale*center**(1-beta)
    nu2=nu*nu
    sr=sqrt(1-rho*rho)
    alpha_n=alpha*f**(beta-1)
    g=1/(2*(1-beta))
    k1=nu2*(2-3*rho*rho)/8-rho*nu*(beta/((1-beta)*z0))/4

    def vals(y):
        u=exp(y)
        zf=scale*u**(1-beta)
        z=z0-zf
        jz=sqrt(1-2*rho*nu*z+nu2*z*z)
        j1=1+2*rho*nu*zf+nu2*zf*zf
        x=(asinh((nu*z-rho)/sr)+atanh(rho))/nu
        h=beta*rho/(2*(1-beta)*j1)*(nu*zf*log(zf*jz/z0)+
                                 (1+rho*nu*zf)*(atan((nu*z-rho)/sr)+atan(rho/sr))/sr)
        b=ive(g,zf*z0/t)
        if b<=0 or not np.isfinite(b):
            return 0.
        return exp(log(b)-1.5*log(jz)+(1-beta)*y-log(alpha_n*t)+log(zf)+g*log(z0/zf)
                   -.5*x*x/t+h+k1*t)

    def integrate(fn,lo,hi):
        if hi<=lo: return 0.
        bounds=[lo,*(z for z in [-20,-10,-5,-2,-1,-.5,-.25,-.1,log(center),.1,.25,.5,1,2,5,10,20]
                     if lo<z<hi),hi]
        bounds=sorted(set(bounds))
        return sum(quad(fn,a,b,epsabs=2e-11,epsrel=2e-11,limit=400)[0]
                   for a,b in zip(bounds[:-1],bounds[1:],strict=True))

    # Retain narrow- and moderate-expiry test cases where SciPy ive is resolved.
    lo,hi=log(d["lower_support_ratio"]),log(d["upper_support_ratio"])
    norm=integrate(vals,lo,hi)
    mean=(1-atom)*integrate(lambda y:exp(y)*vals(y),lo,hi)/norm
    assert abs(mean-1)<5e-9,mean
    exact=[]
    for side,k in rows:
        y=log(k/f)
        pv=(df*f)*(1-atom)/norm*integrate(lambda z:(exp(z)-k/f)*vals(z),max(y,lo),hi)
        digital=df*(1-atom)/norm*integrate(vals,max(y,lo),hi)
        density=df/f*(1-atom)/norm*vals(y)/exp(y) if lo<=y<=hi else 0.
        exact.append((pv-(df*(f-k) if side<0 else 0),digital if side>0 else df-digital,density))
    return np.array(exact)


def run(exe,table,fd):
    report=[]
    for label,f,t,df,p in [
        ("typical",100.,1.,.97,(2.4,.5,.65,-.45)),
        ("stress",100.,2.,1.,WING),
        ("subquarter",100.,.08,1.,(.21*100**.6,.4,.45,-.3)),
        ("positive_rho",100.,2.75,.93,(.21*100**.24,.76,.42,.45)),
        ("large_order",100.,4.,.88,(.33*100**.035,.965,.49,-.4)),
        ("low_beta_longer",100.,4.5,.9,(.27*100**.87,.13,.4,-.22)),
        ("normalized",1.,2.,.98,(.24,.5,.75,-.65)),
        ("important_zero_atom",100.,2.,.97,(2.4,.5,.75,-.65)),
    ]:
        rows=[(side,k*f) for k in KS for side in (-1,1)]
        d,z=native(exe,table,f,t,df,p,rows)
        q=ql.NoArbSabrSmileSection(t,f,list(p))
        ref=np.array([[q.optionPrice(k,s,df),q.digitalOptionPrice(k,s,df),q.density(k,df)] for s,k in rows])
        native_vals=np.stack([z["price"],z["digital"],z["density"]],axis=1)
        errs=np.max(abs(ref-native_vals),axis=0)
        calls=z["price"][1::2]
        puts=z["price"][0::2]
        slopes=np.diff(calls)/np.diff(np.array(KS)*f)
        parity=np.max(abs(calls-puts-df*f*(1-np.array(KS))))
        assert abs(d["numerical_forward"]/f-1)<1e-10 and parity<2e-12
        assert np.max(slopes)<1e-9 and np.min(np.diff(slopes))> -1e-9 and np.min(z["density"])>=0
        assert np.max(abs(z["digital"][0::2]+z["digital"][1::2]-df))<1e-12
        assert errs[0]<.003 and errs[1]<5e-5 and errs[2]<.0001,(label,errs)
        rec=dict(case=label,time=t,forward=f,discount=df,params=p,quotes=len(rows),diagnostics=d,
                 strikes=KS,max_errors=errs.tolist(),prices=z["price"].tolist(),density=z["density"].tolist(),
                 digital=z["digital"].tolist(),quantlib_forward=q.optionPrice(0.,ql.Option.Call))
        if label in ("typical","stress","important_zero_atom"):
            test_rows=[(-1,.2*f),(1,f),(1,1.6*f)]
            _,a=native(exe,table,f,t,df,p,test_rows)
            independent_values=independent(t,p,d,f,test_rows,df)
            gap=np.max(abs(independent_values-np.stack([a["price"],a["digital"],a["density"]],axis=1)),axis=0)
            assert max(gap)<2e-8,gap
            rec["independent_errors"]=gap.tolist()
        print(label,errs,d,flush=True)
        report.append(rec)
    wing={}
    strikes=[10.,15.,20.]
    p=[ql.blackFormula(1,k,100.,sqrt(2)*ql.sabrVolatility(k,100.,2.,*WING)) for k in strikes]
    _,a=native(exe,table,100.,2.,1.,WING,[(1,k) for k in strikes])
    weights=np.array([1.,-2.,1.])
    wing.update(hagan=float(p@weights),noarb=float(a["price"]@weights))
    assert wing["hagan"] < -.04 and wing["noarb"]>.01
    if fd:
        spec=(*WING,1e-4)
        cases=[(spec,(1,100.,k,730,0.,[])) for k in strikes]
        coarse=fd_prices(fd,cases,(540,120,340,6))
        fine=fd_prices(fd,cases,(760,160,470,7))
        wing.update(fd=float(coarse@weights),fd_refined=float(fine@weights))
        assert min(wing["fd"],wing["fd_refined"])>0
    print("Wing",wing,flush=True)
    return dict(quantlib_version=ql.__version__,cases=report,wing_butterfly=wing)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe",type=lambda x:str(Path(x).resolve()))
    parser.add_argument("table",type=lambda x:str(Path(x).resolve()))
    parser.add_argument("--fd",type=lambda x:str(Path(x).resolve()))
    parser.add_argument("--output",type=Path)
    args=parser.parse_args()
    assert ql.__version__ == "1.44"
    result=run(args.exe,args.table,args.fd)
    if args.output:
        args.output.write_text(json.dumps(result,indent=2)+"\n")
