"""QuantLib 1.41 and numerical-kernel benchmarks for Black–Scholes/Hull–White."""
from itertools import product
from math import exp, expm1, log, sqrt
from pathlib import Path
import csv

import QuantLib as ql
from scipy.integrate import quad
from scipy.special import ndtr

assert ql.__version__ == "1.41"
base = Path(__file__).resolve().parents[1] / "fixtures"
S = 100.
DAYS = (0, 365, 1095, 3650, 7300)
R = (1., .973, .904, .650, .350)
Q = (1., .986, .966, .880, .730)

def black(side, f, k, d, w):
    if w == 0:
        return d*max(0.,side*(f-k))
    d1 = log(f/k)/w + w/2
    d2 = d1-w
    return d*side*(f*ndtr(side*d1)-k*ndtr(side*d2))

def ql_rows():
    now=ql.Date(1,1,2025)
    ql.Settings.instance().evaluationDate=now
    dc=ql.Actual365Fixed()
    spot=ql.QuoteHandle(ql.SimpleQuote(S))
    for mode in (0,1):
        if mode==0:
            rts=ql.YieldTermStructureHandle(ql.FlatForward(now,.027,dc))
            qts=ql.YieldTermStructureHandle(ql.FlatForward(now,.014,dc))
        else:
            dates=[now+j for j in DAYS]
            rts=ql.YieldTermStructureHandle(ql.DiscountCurve(dates,R,dc))
            qts=ql.YieldTermStructureHandle(ql.DiscountCurve(dates,Q,dc))
        for eta,a,sigma,rho in product((.15,.32),(.035,.7),(.008,.035),(-.7,0.,.65)):
            process=ql.BlackScholesMertonProcess(spot,qts,rts,
                ql.BlackVolTermStructureHandle(ql.BlackConstantVol(now,ql.NullCalendar(),eta,dc)))
            engine=ql.AnalyticBSMHullWhiteEngine(rho,process,ql.HullWhite(rts,a,sigma))
            for days,k,side in product((91,365,1374,3650),(75.,100.,130.),(-1,1)):
                expiry=now+days
                option=ql.VanillaOption(ql.PlainVanillaPayoff(side,k),ql.EuropeanExercise(expiry))
                option.setPricingEngine(engine)
                yield mode,days,side,k,rts.discount(expiry),qts.discount(expiry),eta,a,sigma,rho,option.NPV()

def kernel_rows():
    for t,a,eta,sigma,rho in (
        (2.75,0.,.2,.04,-.65), (2.75,1e-16,.2,.04,-.65),
        (.002,1e-9,.2,.2,.95), (1.2,.49/1.2,.14,.055,-1.),
        (1.2,.5/1.2,.14,.055,1.), (1.2,.51/1.2,.14,.055,1.),
        (20.,.017,.16,.03,-.95), (20.,5.,.16,.03,.91),
        (5.,.035,0.,.04,-.8), (1.,.035,.2,0.,.8),
        (2.,0.,.1,.1,-1.), (12.,.1,0.,0.,0.),
    ):
        def b(u):
            return u if a==0 else -expm1(-a*u)/a
        r=quad(lambda u:(sigma*b(u))**2,0.,t,epsabs=1e-13)[0]
        cross=quad(lambda u:2*rho*eta*sigma*b(u),0.,t,epsabs=1e-13)[0]
        var=quad(lambda u:(eta+rho*sigma*b(u))**2+(1-rho*rho)*(sigma*b(u))**2,
                 0.,t,epsabs=1e-13)[0]
        df=exp(-.016*t)
        qf=exp(-.009*t)
        for side,k in product((-1,1),(95.,100.,120.)):
            yield side,k,t,df,qf,eta,a,sigma,rho,var,r,cross,black(side,S*qf/df,k,df,sqrt(var))

def write(name,header,rows):
    path=base/name
    with path.open("w",newline="") as h:
        w=csv.writer(h,lineterminator="\n")
        w.writerow(header.split())
        w.writerows([format(x,".17g") for x in row] for row in rows)

if __name__ == "__main__":
    write("bsm_hw_quantlib.csv","curve days side strike rate_discount dividend_discount equity_vol a rate_vol rho price",
          ql_rows())
    write("bsm_hw_quadrature.csv","side strike t df dq equity_vol a rate_vol rho var rate_var cross_var price",kernel_rows())
