"""Generate an independent single-cash-jump reference without a PDE."""
import argparse
import csv
from math import exp, log, pi, sqrt
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ndtr

SPOT, RATE, EX_TIME, EXPIRY, CASH = 100., .05, .25, .5, 5.
CONTRACTS = [(85.,.24),(90.,.8),(100.,.1),(110.,.32),(115.,.4)]


def call(s,k,interval,vol):
    if s<=0:
        return 0.
    sd=vol*sqrt(interval)
    d1=(log(s/k)+RATE*interval)/sd + sd/2
    return s*ndtr(d1)-k*exp(-RATE*interval)*ndtr(d1-sd)


def reference(k,vol):
    horizon=EXPIRY-EX_TIME
    sd=vol*sqrt(EX_TIME)
    drift=(RATE-vol**2/2)*EX_TIME
    density=lambda z: exp(-z*z/2)/sqrt(2*pi)
    continuation=lambda pre: call(max(0.,pre-CASH),k,horizon,vol)
    root=brentq(lambda pre: continuation(pre)-(pre-k), k, k*100)
    # With no proportional yield and positive rates there is no other useful
    # early exercise opportunity for a call. See text for cash-jump convention.
    z_boundary=(log(root/SPOT)-drift)/sd
    def integrand(z,american):
        pre=SPOT*exp(drift+sd*z)
        wait=continuation(pre)
        return density(z)*(max(wait,pre-k) if american else wait)
    vals=[]
    for american in (True,False):
        value,error=quad(integrand,-12,12,args=(american,),points=[z_boundary],epsabs=2e-10,epsrel=1e-12,limit=200)
        assert error<1e-8
        vals.append(exp(-RATE*EX_TIME)*value)
    return [k,vol,root,*vals,continuation(103.)]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    args=p.parse_args()
    with args.output.open("w",newline="") as stream:
        writer=csv.writer(stream,lineterminator="\n")
        writer.writerow(["strike","vol","exercise_spot","american","european","continuation_at_103"])
        for k,vol in CONTRACTS:
            writer.writerow(reference(k,vol))


if __name__=="__main__":
    main()
