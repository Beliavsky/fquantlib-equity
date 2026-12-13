"""Check Vasicek bonds and European options against SciPy and compiled QuantLib."""
import argparse
import csv
import io
import json
import math
from pathlib import Path
import subprocess

from scipy.integrate import quad
from scipy.special import ndtr

OPTIONS = [(s,float(k)) for k in (50,80,100,110,140,200) for s in (-1,1)]
DAYS = [1,14,91,365,1095,2555,5475]


def gaussian(spot,t,q,p,rows):
    r0,a,b,sr,ss,rho,lamb = p

    def g(u):
        return -math.expm1(-a*u)/a if a else u

    interval=dict(epsabs=1e-13,epsrel=1e-13)
    # Direct quadrature of the risk-neutral expected short rate, and of
    # the variance of its integral. The integrands are independent of the
    # Fortran closed-form moment evaluator.
    mu=quad(lambda u:r0+(a*(b-r0)+lamb*sr)*g(u),0,t,**interval)[0]
    varr=quad(lambda u:(sr*g(u))**2,0,t,**interval)[0]
    w=quad(lambda u:(ss+rho*sr*g(u))**2+(1-rho*rho)*(sr*g(u))**2,0,t,**interval)[0]
    disc=math.exp(-mu+varr/2)
    prepaid=spot*math.exp(-q*t)
    fwd=prepaid/disc
    result=[]
    for side,k in rows:
        if w>0:
            root=math.sqrt(w)
            d1=math.log(fwd/k)/root+root/2
            d2=d1-root
            v=side*(prepaid*ndtr(side*d1)-disc*k*ndtr(side*d2))
        else:
            v=max(0.,side*(prepaid-disc*k))
        result.append(v)
    return result,disc,w


def invoke(exe,spot,duration,q,p,rows):
    text=" ".join(map(str,[spot,duration,q,*p,len(rows)]))+"\n"+"".join(f"{side} {k}\n" for side,k in rows)
    return subprocess.run([exe],input=text,text=True,capture_output=True,check=True,timeout=15).stdout


def compare(fortran,ql,record,days,q,p,rows,with_ql=True):
    spot=100.
    v=invoke(fortran,spot,days/365,q,p,rows)
    f=list(csv.DictReader(io.StringIO(v)))
    assert len(f)==len(rows) and all(int(row["status"])==0 for row in f),v
    a,d,w=gaussian(spot,days/365,q,p,rows)
    prices=[float(x["price"]) for x in f]
    bonds=[float(x["discount"]) for x in f]
    variances=[float(x["total_variance"]) for x in f]
    e=max(abs(x-y) for x,y in zip(a,prices,strict=True))
    de=max(abs(x-d) for x in bonds)
    we=max(abs(x-w) for x in variances)
    assert e<3e-11 and de<3e-13 and we<3e-13,(record,days,e,de,we)
    result=dict(case=record,days=days,dividend_yield=q,params=p,prices=prices,
                bond=bonds[0],variance=variances[0],scipy_errors=[e,de,we])
    if with_ql and ql:
        v=invoke(ql,spot,days,q,p,rows)
        ql_p,ql_d=zip(*(tuple(map(float,line.split(","))) for line in v.splitlines()),strict=True)
        qe=max(abs(x-y) for x,y in zip(ql_p,prices,strict=True))
        qde=max(abs(x-y) for x,y in zip(ql_d,bonds,strict=True))
        assert qe<1e-3 and qde<3e-12,(record,days,qe,qde)
        result["quantlib_errors"]=[qe,qde]
    return result


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("fortran",type=lambda s:str(Path(s).resolve()))
    ap.add_argument("--quantlib",type=lambda s:str(Path(s).resolve()),help="compiled v1.44 oracle")
    ap.add_argument("--output",type=Path)
    args=ap.parse_args()
    runs=[]
    for name,q,p in [
        ("negative_correlation",.02,[.04,.18,.045,.018,.22,-.60,.10]),
        ("positive_correlation",.02,[.04,.18,.045,.018,.22,.60,.10]),
        ("negative_rates",0.,[-.035,.65,-.012,.01,.28,-.50,-.15]),
        ("zero_correlation",.035,[.02,1.9,.052,.04,.24,0.,-.20]),
        ("negative_yield",-.016,[.07,.06,.04,.026,.35,.9,.32]),
        ("rate_dominated",.01,[.02,.70,.042,.055,.03,-.8,.17]),
    ]:
        for d in DAYS:
            runs.append(compare(args.fortran,args.quantlib,name,d,q,p,OPTIONS))
    for name,p in [
        ("drifted_brownian",[.04,0.,.045,.018,.22,-1.,.10]),
        ("almost_brownian",[.04,1e-12,.045,.018,.22,1.,.10]),
        ("deterministic_rates",[-.03,.18,.04,0.,.2,0.,.5]),
        ("deterministic_option",[.04,.18,.045,0.,0.,0.,.10]),
    ]:
        for d in [1,365,2555]:
            runs.append(compare(args.fortran,args.quantlib,name,d,0.,p,OPTIONS,False))
    ql_cases=[x for x in runs if "quantlib_errors" in x]
    summary=dict(quantlib_price_count=len(ql_cases)*len(OPTIONS),
                 scipy_price_count=len(runs)*len(OPTIONS),
                 max_scipy_errors=[max(v) for v in zip(*(c["scipy_errors"] for c in runs),strict=True)],
                 max_quantlib_errors=[max(v) for v in zip(*(c["quantlib_errors"] for c in ql_cases),strict=True)])
    print(json.dumps(summary))
    if args.output:
        args.output.write_text(json.dumps(dict(summary=summary,options=OPTIONS,cases=runs),indent=2)+"\n")


if __name__=="__main__":
    main()
