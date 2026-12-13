"""Independent one-date Bermudan oracle via discounted Gaussian integration."""
from functools import lru_cache
from math import exp, expm1, log, sqrt
from pathlib import Path
import csv
import itertools
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ndtr

S, T, D, R, Q = 100., 5., 2., .04, .01
ETA, ALPHA, SIGMA = .23, .12, .035

def b(t):
    return -expm1(-ALPHA*t)/ALPHA

@lru_cache
def kernel(t):
    def integrate(g): return quad(g,0.,t,epsabs=1e-13)[0]
    return tuple(integrate(g) for g in (
        lambda u:b(u)**2,lambda u:b(u),lambda u:exp(-2*ALPHA*u),
        lambda u:exp(-ALPHA*u)*b(u),lambda u:exp(-ALPHA*u)))

def black(side, f, k, dr, w):
    d1=log(f/k)/w+w/2
    return dr*side*(f*ndtr(side*d1)-k*ndtr(side*(d1-w)))

def continuation(side,s,k,x,now,rho):
    rem=T-now
    i,ib,*_=kernel(rem)
    dr=exp(-R*rem-b(rem)*x-.5*SIGMA**2*(kernel(T)[0]-kernel(now)[0]-i))
    var=ETA**2*rem+SIGMA**2*i+2*rho*ETA*SIGMA*ib
    return black(side,s*exp(-Q*rem)/dr,k,dr,sqrt(var))

def integrand_ref(side,k,rho):
    i,ib,ix,ixb,bx=kernel(D)
    vj=SIGMA**2*i
    cj=SIGMA*ETA*rho*ib
    vx=SIGMA**2*ix
    vs=vj+2*cj+ETA**2*D
    cov=SIGMA**2*ixb+SIGMA*ETA*rho*bx
    mux=-SIGMA**2*ixb
    mus=log(S)+(R-Q-.5*ETA**2)*D+.5*vj-vj-cj
    sd=sqrt(vs-cov*cov/vx)
    gauss=lambda u:exp(-.5*u*u)/sqrt(2*3.141592653589793)

    def by_rate(zr):
        x=mux+sqrt(vx)*zr
        s_mean=mus+cov/vx*(x-mux)
        def gap(zs):
            s=exp(s_mean+sd*zs)
            return side*(s-k)-continuation(side,s,k,x,D,rho)
        bounds=[-9.,9.]
        if gap(*bounds[:1])*gap(bounds[1])<0:
            bounds.append(brentq(gap,-9.,9.))
        return gauss(zr)*quad(lambda u:gauss(u)*max(0.,gap(u)),-9.,9.,
                              points=bounds[2:],epsabs=3.e-10)[0]
    premium=exp(-R*D)*quad(by_rate,-9.,9.,epsabs=5.e-9,limit=200)[0]
    euro=continuation(side,S,k,0.,0.,rho)
    return euro,premium,euro+premium

if __name__=="__main__":
    path=Path(__file__).resolve().parents[1]/"fixtures"/"bsm_hw_bermudan_quadrature.csv"
    with path.open("w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow("side strike rho european premium bermudan".split())
        for side,k,rho in itertools.product((-1,1),(95.,110.),(-.6,.45)):
            euro,premium,value=integrand_ref(side,k,rho)
            w.writerow([format(x,".17g") for x in (side,k,rho,euro,premium,value)])
    for rate in (.00,.10):
        x=rate-R-.5*(SIGMA*b(D))**2
        print("Put at spot 85 and short rate",rate,"has continuation",continuation(-1,85,110,x,D,.45))
