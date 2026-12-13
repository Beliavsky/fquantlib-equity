"""Generate independent one-exercise VG reference prices (SciPy required).

Integrates the log-return density, not a normal-mixture Black integral
or a continuation grid. For zero diffusion use the one-sided gamma
density directly. The fixtures use moderate exponential tails.
"""
from functools import lru_cache
from math import exp, log, log1p, pi, sqrt
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import gammaln, kve


def log_density(dt, sigma, nu, theta):
    if nu == 0:
        v = sigma*sigma*dt
        return lambda x: -.5*(log(2*pi*v)+x*x/v)

    a = dt/nu
    if sigma == 0:
        scale = abs(theta)*nu
        offset = -gammaln(a)-a*log(scale)

        def gamma(x):
            if x*theta <= 0:
                return -float("inf")
            return offset+(a-1)*log(abs(x))-abs(x)/scale

        return gamma

    sig2 = sigma*sigma
    b = 1/nu+theta*theta/(2*sig2)
    center = log(2)-log(sigma)-.5*log(2*pi)-a*log(nu)-gammaln(a)
    order = a-.5

    def bessel(x):
        aa = x*x/(2*sig2)
        z = 2*sqrt(aa*b)
        # Scaled K avoids underflow when x is far into a tail.
        scaled_k = kve(order,z)
        return center+theta*x/sig2+.5*order*log(aa/b)+log(scaled_k)-z

    return bessel


def integral(f, lo, hi, breaks=()):
    if not lo < hi:
        return 0.
    edges = [lo, *sorted(set(x for x in (0.,*breaks) if lo < x < hi)), hi]
    value = 0.
    for left, right in zip(edges,edges[1:]):
        value += quad(f,left,right,epsabs=2e-10,epsrel=3e-10,limit=170)[0]
    return value


def one_date(side, spot, strike, u, t, r, q, sigma, nu, theta):
    return one_date_factors(side,spot,strike,u,t,exp(-r*u),exp(-r*t),exp(-q*u),exp(-q*t),sigma,nu,theta)


def one_date_factors(side, spot, strike, u, t, rf_u, rf_t, yf_u, yf_t, sigma, nu, theta):
    omega = log1p(-nu*(theta+.5*sigma*sigma))/nu if nu else -.5*sigma*sigma
    first_shift = log(yf_u/rf_u)+omega*u

    @lru_cache(maxsize=None)
    def european(s, dt, rf, yf):
        density = log_density(dt,sigma,nu,theta)
        shift = log(yf/rf)+omega*dt
        cutoff = log(strike/s)-shift
        lo,hi = (max(-40.,cutoff),40.) if side==1 else (-40.,min(cutoff,40.))
        f = lambda x: exp(density(x))*max(0.,side*(s*exp(shift+x)-strike))
        return rf*integral(f,lo,hi)

    expiry = european(spot,t,rf_t,yf_t)
    density_u = log_density(u,sigma,nu,theta)

    def advantage(s):
        return max(0.,side*(s-strike))-european(s,t-u,rf_t/rf_u,yf_t/yf_u)

    # The fixture's outstanding yield factor is <=1, so in-the-money
    # exercise advantage is monotone in spot.
    bound_lo,bound_hi = (strike,strike*512) if side==1 else (strike/512,strike)
    if advantage(bound_lo)*advantage(bound_hi)>=0:
        raise ValueError("fixture does not bracket the exercise boundary")
    boundary = brentq(advantage,bound_lo,bound_hi,xtol=3e-10)
    split = log(boundary/spot)-first_shift
    lo,hi = (split,40.) if side==1 else (-40.,split)
    value = integral(lambda x: exp(density_u(x))*max(0.,advantage(spot*exp(x+first_shift))),lo,hi,
                     (log(strike/spot)-first_shift,))
    return expiry,expiry+rf_u*value,boundary


if __name__ == "__main__":
    cases = [
        (-1,100,85,.5,1,.06,.035,.22,.21,-.28),
        (-1,100,100,.5,1,.06,.035,.22,.21,-.28),
        (-1,100,120,.5,1,.06,.035,.22,.21,-.28),
        (1,100,85,.5,1,.06,.035,.22,.21,-.28),
        (1,100,90,.65,1.25,.025,.09,.29,.24,.24),
        (-1,100,105,.65,1.25,.09,.01,.29,.24,.24),
        (-1,97,105,.3,.8,.065,.02,.32,0,.5),
        (1,103,92,.55,1.1,-.02,.08,.27,.21,.18),
        (-1,100,115,.4,1,.065,.01,0,.24,.4),
        (-1,100,105,.45,1,.07,.015,0,.20,-.45),
        (1,100,85,.45,1,.01,.08,0,.20,-.45),
        (-1,100,105,.5,1,.08,.035,.35,.5,-.3),
    ]
    lines = ["side,spot,strike,exercise,expiry,r,q,sigma,nu,theta,european,bermudan,boundary"]
    for row in cases:
        ref = one_date(*row)
        print(row,ref,flush=True)
        lines.append(",".join(str(x) for x in (*row,*ref)))
    target = Path(__file__).resolve().parents[1]/"fixtures/vg_bermudan_reference.csv"
    target.write_text("\n".join(lines)+"\n")


def grid_oracle(side, moneyness, times, r, q, sigma, nu, theta, step):
    """Independent multitime density-convolution reference on a log grid.

    Integrates each jump-density cell with GL nodes (not the Fortran
    pricer's static-replication kernel). Use level values rather than
    European premiums and a wide zero-padded domain. This reference is
    used only for parameters with bounded transition densities.
    """
    return grid_oracle_factors(side,moneyness,times,[exp(-r*t) for t in times],
                               [exp(-q*t) for t in times],sigma,nu,theta,step)


def grid_oracle_factors(side, moneyness, times, rate_factors, yield_factors, sigma, nu, theta, step):
    import numpy as np
    from numpy.polynomial.legendre import leggauss
    from scipy.signal import fftconvolve

    omega = log1p(-nu*(theta+.5*sigma*sigma))/nu
    n = round(8/step)
    grid = step*np.arange(-n,n+1)
    payoff = np.maximum(0,side*np.expm1(grid))
    value = payoff.copy()
    nodes,weights = leggauss(8)
    for j in range(len(times)-2,-1,-1):
        dt = times[j+1]-times[j]
        # Vectorized independent VG Bessel density.
        a = dt/nu
        b = 1/nu+theta**2/(2*sigma*sigma)
        rf = rate_factors[j+1]/rate_factors[j]
        yf = yield_factors[j+1]/yield_factors[j]
        shift = grid[:,None]+(step/2)*nodes[None,:]-(log(yf/rf)+omega*dt)
        aa = shift**2/(2*sigma*sigma)
        z = 2*np.sqrt(aa*b)
        logp = (log(2)-log(sigma)-.5*log(2*pi)-a*log(nu)-gammaln(a)
                + theta*shift/(sigma*sigma)+.5*(a-.5)*np.log(aa/b)+np.log(kve(a-.5,z))-z)
        kernel = np.exp(logp)@weights*(step/2)
        assert abs(kernel.sum()-1)<1e-7
        value = rf*fftconvolve(value,kernel[::-1],mode="same")
        if j>0:
            value = np.maximum(payoff,value)
    return np.interp(moneyness,grid,value)


if __name__ == "__main__":
    lines = ["side,spot,strike,bermudan"]
    for side in (1,-1):
        for k in (85,100,120):
            args = (side,log(100/k),[0,.25,.5,.75,1],.06,.035,.22,.21,-.28)
            coarse = k*grid_oracle(*args,1/1800)
            refined = k*grid_oracle(*args,1/3600)
            if abs(refined-coarse)>2e-5:
                raise ValueError((side,k,coarse,refined))
            print("quarterly:",side,k,coarse,refined,flush=True)
            lines.append(",".join(str(x) for x in (side,100,k,refined)))
    target = Path(__file__).resolve().parents[1]/"fixtures/vg_bermudan_quarterly.csv"
    target.write_text("\n".join(lines)+"\n")
