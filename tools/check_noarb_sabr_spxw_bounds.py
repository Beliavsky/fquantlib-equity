"""Independent Hagan control: same quotes with and without the Doust bounds."""
import argparse
import json
from datetime import date
from hashlib import sha256
from math import log, sqrt
from pathlib import Path
from statistics import median
from zipfile import ZipFile

import numpy as np
import QuantLib as ql
from scipy.optimize import least_squares

from benchmark_cboe_density import DAY, RATES, SHA256
from benchmark_noarb_sabr_spxw import BETA, CENTRAL, black, make_panel, read_quotes, score
from benchmark_spx_holdout import discount_from_curve


def estimate(f,t,train,beta,mode):
    strikes,ivs=np.array(train).T
    logm=np.log(f/strikes)
    sd=ivs*sqrt(t)
    logw=-.5*(logm/sd+sd/2)**2
    w=np.exp(logw-max(logw))
    w=np.sqrt(w/sum(w))

    def vols(p,ks):
        a,nu,rho=p
        return np.array([ql.sabrVolatility(float(k),f,t,a*f**(1-beta),beta,nu,rho) for k in ks])

    lo,hi=([1e-5,0,-.995],[5,5,.995])
    if mode=="doust_bounds":
        lo,hi=([.05,.01,-.99],[1,.8,.99])
    elif mode=="nu_cap_only":
        hi[1]=.8
    clip=lambda x: np.clip(x,lo,hi)
    atm=ivs[np.argmin(abs(logm))]
    starts=[clip([atm,n,r]) for n,r in ((.4,0),(.8,-.6),(.8,.6),(1.5,-.6),(2.5,-.5))]
    fits=[least_squares(lambda p: w*(vols(p,strikes)-ivs),x,bounds=(lo,hi),
                        ftol=1e-11,xtol=1e-11,gtol=1e-11,max_nfev=150)
          for x in starts]
    fit=min((x for x in fits if x.success),key=lambda x:x.cost)
    n=len(strikes)
    return fit.x, sqrt(2*fit.cost*n/(n-1)), lambda k: vols(fit.x,k)


def run(archive,snap):
    spot,book=read_quotes(archive,snap)
    results={}
    for mode in ("wide_bounds","nu_cap_only","doust_bounds"):
        rows,nu,train_rms=[],[],[]
        for exp,quotes in sorted(book.items()):
            t=(date.fromisoformat(exp)-date.fromisoformat(DAY)).days/365
            df=discount_from_curve(DAY,exp,RATES)
            f,train,wing,*_=make_panel(quotes,spot,df,t,CENTRAL)
            if f is None or not wing or not 7<=len(train)<=256 or min(
                    sum(k<f for k,_ in train),sum(k>f for k,_ in train))<2:
                continue
            p,rms,vol=estimate(f,t,train,BETA,mode)
            ks=[k for _,k,_,_ in wing]
            nu.append(float(p[1]))
            train_rms.append(rms)
            rows.extend(dict(bid=b,ask=a,hagan=black(f,k,df,side,v*sqrt(t)))
                        for (side,k,b,a),v in zip(wing,vol(ks),strict=True))
        results[mode]=dict(
                    score=score(rows,"hagan"),expiry_count=len(nu),nu_min=min(nu),nu_median=median(nu),
                    nu_max=max(nu),nu_near_cap=sum(abs(x-.8)<1e-6 for x in nu),
                    median_quote_weighted_iv_rms=median(train_rms))
    return results


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    if ql.__version__!="1.44" or sha256(a.archive.read_bytes()).hexdigest()!=SHA256:
        raise ValueError("Requires QuantLib 1.44 and the pinned Cboe sample ZIP")
    with ZipFile(a.archive) as z:
        x={snap:run(z,snap) for snap in ("1545","eod")}
    report=dict(beta=BETA,training_log_width=CENTRAL,snapshots=x)
    a.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")
    print(json.dumps(x,indent=2))


if __name__=="__main__":
    main()
