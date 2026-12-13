"""Independent one-ex-date reference: correlated Black-Scholes/Hull-White."""
import csv
from math import exp, expm1, log, pi, sqrt
from pathlib import Path

from scipy.integrate import quad
from scipy.special import ndtr, roots_hermitenorm


def reference(s0, k, t1, t2, r0, q, vol, a, eta, rho, dividend, side, before, order=64):
    def b(t):
        return t if a == 0 else -expm1(-a*t)/a

    def var_rate(t):
        return eta**2 * quad(lambda u: b(u)**2, 0, t, epsabs=1e-14)[0]

    def var_stock(t):
        return vol**2*t + var_rate(t) + 2*vol*eta*rho*quad(b, 0, t, epsabs=1e-14)[0]

    gap = t2-t1
    total, remain = var_stock(t1), var_stock(gap)
    cov = eta*vol*rho*b(t1) + .5*eta**2*b(t1)**2
    sd_r = eta*sqrt(b(2*t1)/2)
    sd_s = sqrt(total-(cov/sd_r)**2)
    bond_convexity = .5*(var_rate(t2)-var_rate(t1)-var_rate(gap))
    stock_mu = log(s0)+(r0-q)*t1-.5*total
    nodes, weights = roots_hermitenorm(order)
    values = [0., 0.]
    for z, w in zip(nodes, weights / sqrt(2*pi)):
        rate = r0 + sd_r*z
        df = exp(-r0*gap-b(gap)*(rate-r0-.5*eta**2*b(t1)**2)-bond_convexity)
        mu = stock_mu + cov/sd_r*z
        def pay(x, exercise):
            pre = exp(mu+sd_s*x)
            post = max(pre-dividend, 0)
            if post == 0:
                future = df*k if side < 0 else 0.
            else:
                f = post*exp(-q*gap)/df
                d1 = (log(f/k)+.5*remain)/sqrt(remain)
                d2 = d1-sqrt(remain)
                future = df*side*(f*ndtr(side*d1)-k*ndtr(side*d2))
            if exercise:
                future = max(future,side*((pre if before else post)-k))
            return exp(-.5*x*x)/sqrt(2*pi)*future
        cuts = [x for s in (dividend,k,k+dividend) if -10 < (x := (log(s)-mu)/sd_s) < 10]
        for i in range(2):
            values[i] += w * quad(pay,-10,10,args=(bool(i),),points=cuts,epsabs=2e-10,limit=150)[0]
    return tuple(exp(-r0*t1)*x for x in values)


if __name__ == "__main__":
    path = Path(__file__).resolve().parents[1] / "fixtures" / "hybrid_hw_cash_quadrature.csv"
    with path.open("w", newline="") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow("spot,strike,ex_date,expiry,r,q,vol,a,eta,rho,dividend,side,before,european,bermudan".split(","))
        for side in (1,-1):
            for before in (False,True):
                inputs = (100.,95. if side==1 else 105.,.5,1.25,.04,.01,.2,.15,.025,.35,12.,side,before)
                x = reference(*inputs,160)
                y = reference(*inputs,256)
                assert max(abs(a-b) for a,b in zip(x,y))<1e-5
                w.writerow((*inputs[:-1],int(before),*y))
