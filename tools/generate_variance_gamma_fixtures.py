"""QuantLib and independent difference-of-gammas European VG references."""
import csv
import itertools
from math import exp, log, log1p, sqrt
from pathlib import Path
import QuantLib as ql
from scipy.integrate import quad
from scipy.special import gammainc, gammaincc, gammaincinv

assert ql.__version__ == "1.41"
ROOT = Path(__file__).resolve().parents[1] / "fixtures"
S, R, Q = 100., .04, .015

def write(name, rows):
    with (ROOT/name).open("w",newline="") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow("side strike t sigma nu theta price".split())
        w.writerows([format(x,".17g") for x in row] for row in rows)

def quantlib_rows():
    now=ql.Date(1,1,2025)
    ql.Settings.instance().evaluationDate=now
    rate=ql.YieldTermStructureHandle(ql.FlatForward(now,R,ql.Actual360()))
    div=ql.YieldTermStructureHandle(ql.FlatForward(now,Q,ql.Actual360()))
    spot=ql.QuoteHandle(ql.SimpleQuote(S))
    for sigma,nu,theta in ((.19,.16,-.13),(.3,.3,.2),(.24,.25,0.),(.3,.4,-.35)):
        engine=ql.VarianceGammaEngine(ql.VarianceGammaProcess(spot,div,rate,sigma,nu,theta))
        for days,k,side in itertools.product((180,360,720),(75.,90.,100.,115.,135.),(-1,1)):
            v=ql.VanillaOption(ql.PlainVanillaPayoff(side,k),ql.EuropeanExercise(now+days))
            v.setPricingEngine(engine)
            yield side,k,days/360,sigma,nu,theta,v.NPV()

def independent(side,k,t,sigma,nu,theta):
    forward=S*exp((R-Q)*t)
    df=exp(-R*t)
    a=t/nu
    root=sqrt(theta**2+2*sigma**2/nu)
    plus=.5*nu*(root+theta)
    minus=.5*nu*(root-theta)
    shift=a*log1p(-nu*(theta+.5*sigma**2))
    if sigma==0:
        factor=forward*exp(shift)
        # The log return is exactly one signed Gamma variate.
        if theta>0:
            b=max(0.,log(k/factor)/plus)
            c=factor*exp(-a*log1p(-plus))*gammaincc(a,b*(1-plus))-k*gammaincc(a,b)
        else:
            b=max(0.,log(factor/k)/minus)
            c=factor*exp(-a*log1p(minus))*gammainc(a,b*(1+minus))-k*gammainc(a,b)
        return df*(c if side==1 else c+k-forward)
    # Independently represent the VG return as G+ minus G-. Condition
    # on G- and integrate G+ analytically, using a uniform quantile.
    rel=log(k/forward)-shift
    tilt=forward*exp(shift-a*log1p(-plus))
    def integrand(u):
        y=minus*gammaincinv(a,u)
        cut=max(0.,(rel+y)/plus)
        if side==1:
            return tilt*exp(-y)*gammaincc(a,cut*(1-plus))-k*gammaincc(a,cut)
        return k*gammainc(a,cut)-tilt*exp(-y)*gammainc(a,cut*(1-plus))
    split=gammainc(a,-rel/minus) if rel<0 else 0.
    splits=[split] if 0.<split<1. else None
    value=quad(integrand,0.,1.,points=splits,epsabs=1e-8,epsrel=1e-10,limit=400)[0]
    return df*value

def independent_rows():
    cases=((.3,.4,-.35,1/360),(.3,.4,.28,7/360),(.55,1.2,.5,.42),
           (.24,.15,-.3,1.25),(0.,.18,.32,.7),(0.,.21,-.45,.65),(.25,1e-4,-.28,1.))
    for sigma,nu,theta,t in cases:
        for k,side in itertools.product((70.,90.,100.,110.,140.),(-1,1)):
            yield side,k,t,sigma,nu,theta,independent(side,k,t,sigma,nu,theta)

if __name__=="__main__":
    write("variance_gamma_quantlib.csv",quantlib_rows())
    write("variance_gamma_independent.csv",independent_rows())
