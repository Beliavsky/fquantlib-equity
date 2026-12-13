"""Independent density references for VG options with cash dividends."""
from functools import lru_cache
from math import exp, log, log1p, pi

import numpy as np
from scipy.integrate import quad
from scipy.signal import fftconvolve
from scipy.special import gammaln, kve
from pathlib import Path

from generate_vg_bermudan_reference import log_density, integral


def one_event(side, strike, cash, time, before, spot=100., t=1., r=.05, q=.035,
              sigma=.22, nu=.21, theta=-.28):
    """Nested direct Bessel-density quadrature for a single cash and decision date."""
    omega = log1p(-nu*(theta+.5*sigma*sigma))/nu
    carry = r-q+omega
    d0, d1 = log_density(time,sigma,nu,theta), log_density(t-time,sigma,nu,theta)

    @lru_cache(maxsize=6000)
    def hold(s):
        if s<=0:
            return exp(-r*(t-time))*max(0.,-side*strike)
        fence = log(strike/s)-carry*(t-time)
        lo,hi = (max(-40.,fence),40.) if side==1 else (-40.,min(fence,40.))
        f = lambda x: exp(d1(x))*max(0.,side*(s*exp(carry*(t-time)+x)-strike))
        return exp(-r*(t-time))*integral(f,lo,hi)

    def components(x):
        pre = spot*exp(carry*time+x)
        post = max(0.,pre-cash)
        e = hold(post)
        intrinsic = max(0.,side*((pre if before else post)-strike))
        return e,max(0.,intrinsic-e)

    breaks = [0.,log(cash/spot)-carry*time,log((strike+cash)/spot)-carry*time,log(strike/spot)-carry*time]
    def weighted(i):
        f = lambda x: exp(d0(x))*components(x)[i]
        points = [-40,*sorted(set(breaks)),40]
        return exp(-r*time)*sum(quad(f,a,b,epsabs=2e-8,limit=200)[0] for a,b in zip(points,points[1:]))
    euro = weighted(0)
    return euro,euro+weighted(1)


def cash_grid(side, spot, strike, times, rf, yf, cash, decisions, before, step):
    """Independent log-density convolution, followed by interpolation across each cash jump."""
    from numpy.polynomial.legendre import leggauss
    sigma,nu,theta = .22,.21,-.28
    omega = log1p(-nu*(theta+.5*sigma*sigma))/nu
    n = round(7/step)
    grid = step*np.arange(-n,n+1)
    spots = strike*np.exp(grid)
    value = np.broadcast_to(np.maximum(0,side*(np.maximum(0,spots-cash[-1])-strike)),(2,len(grid))).copy()
    zero = np.full(2,max(0,-side*strike),dtype=float)
    nodes,weights = leggauss(8)
    for j in range(len(times)-2,-1,-1):
        dt = times[j+1]-times[j]
        a,b = dt/nu,1/nu+theta**2/(2*sigma*sigma)
        d = rf[j+1]/rf[j]
        y = yf[j+1]/yf[j]
        shift = grid[:,None]+(step/2)*nodes[None,:]-(log(y/d)+omega*dt)
        aa = shift**2/(2*sigma*sigma)
        z = 2*np.sqrt(aa*b)
        logp = (log(2)-log(sigma)-.5*log(2*pi)-a*log(nu)-gammaln(a)
                +theta*shift/sigma**2+.5*(a-.5)*np.log(aa/b)+np.log(kve(a-.5,z))-z)
        kernel = np.exp(logp)@weights*(step/2)
        assert abs(kernel.sum()-1)<2e-7
        zero *= d
        post = np.maximum(0,spots-cash[j])
        for c in range(2):
            value[c] = d*fftconvolve(value[c],kernel[::-1],mode="same")
            if cash[j]>0:
                value[c] = np.interp(post,np.r_[0.,spots],np.r_[zero[c],value[c]])
        if decisions[j]:
            value[1] = np.maximum(value[1],side*((spots if before else post)-strike))
            zero[1] = max(zero[1],-side*strike)

    return tuple(np.interp(log(spot/strike),grid,row) for row in value)


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[1]/"fixtures"
    lines = ["side,k,cash,before,euro,bermudan"]
    for side,k,cash in ((1,100,12),(-1,100,12),(1,88,8),(-1,110,110)):
        for before in (0,1):
            values = one_event(side,k,cash,.5,before)
            print(side,k,cash,before,values,flush=True)
            lines.append(",".join(map(str,(side,k,cash,before,*values))))
    (root/"vg_cash_one.csv").write_text("\n".join(lines)+"\n")
    lines = ["side,k,before,euro,bermudan"]
    days = [0,91,182,273,364]
    times = [d/365 for d in days]
    rf = np.exp(-np.r_[0,np.cumsum(np.array([.05,.085,-.015,.08])*91/365)])
    yf = np.exp(-np.r_[0,np.cumsum(np.array([.015,.045,.06,.025])*91/365)])
    for side,k in ((1,90),(1,100),(-1,100),(-1,110)):
        for before in (0,1):
            args = (side,100.,k,times,rf,yf,[0,6,0,9,0],[False,True,True,True,False],before)
            a = cash_grid(*args,1/1600)
            b = cash_grid(*args,1/3200)
            assert max(abs(x-y) for x,y in zip(a,b))<3e-5,(a,b)
            print("dated",side,k,before,b,flush=True)
            lines.append(",".join(map(str,(side,k,before,*b))))
    (root/"vg_cash_dated.csv").write_text("\n".join(lines)+"\n")
