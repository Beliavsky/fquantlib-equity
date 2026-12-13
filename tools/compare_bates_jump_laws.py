"""Compare strikes after matching ATM price and log-jump size moments."""
import argparse
import csv
from io import StringIO
import math
from pathlib import Path
import subprocess
import sys

from scipy.optimize import brentq


def strip(exe,s,t,r,q,h,j,options):
    head=[len(options),s,t,r,q,*h,*j]
    inp=''.join(' '.join(map(str,a))+'\n' for a in [head,*options])
    reply=subprocess.run([str(exe.resolve())],input=inp,text=True,check=True,capture_output=True)
    rows=list(csv.DictReader(StringIO(reply.stdout)))
    if len(rows)!=len(options) or any(row['status']!='0' for row in rows):
        raise ValueError(reply.stdout)
    return [float(x['price']) for x in rows]


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('double_exponential',type=Path)
    ap.add_argument('normal',type=Path)
    a=ap.parse_args()
    s,r,q=100.,.04,.01
    h=(.04,1.6,.035,.42,-.55)
    lam,up,down,p=1.6,.08,.23,.25
    mean=p*up-(1-p)*down
    std=math.sqrt(2*(p*up**2+(1-p)*down**2)-mean**2)
    w=csv.writer(sys.stdout,lineterminator='\n')
    w.writerow(['days','side','strike_forward','double_exp_price','normal_price','difference','normal_intensity','matched_atm_call'])
    for days in [14,30,90,365]:
        t=days/365
        f=s*math.exp((r-q)*t)
        ratios=[.65,.75,.85,1.,1.15,1.25,1.40]
        sides=[-1,-1,-1,1,1,1,1]
        opts=[(sign,k*f) for sign,k in zip(sides,ratios,strict=True)]
        de=strip(a.double_exponential,s,t,r,q,h,(lam,up,down,p),opts)
        target=de[3]
        def residual(intensity):
            return strip(a.normal,s,t,r,q,h,(intensity,mean,std),[(1,f)])[0]-target
        normal_lambda=brentq(residual,0.,10.,xtol=1e-10)
        normal=strip(a.normal,s,t,r,q,h,(normal_lambda,mean,std),opts)
        assert abs(target-normal[3])<1e-8
        for side,m,vn,vd in zip(sides,ratios,normal,de,strict=True):
            w.writerow([days,side,m,vd,vn,vd-vn,normal_lambda,target])


if __name__=='__main__':
    main()
