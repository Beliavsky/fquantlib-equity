"""Optional checks for CEV early exercise: QuantLib 1.41 and independent SciPy quadrature."""
from pathlib import Path
from math import exp, expm1, sqrt
import csv
import itertools

import QuantLib as ql
from scipy.integrate import quad
from scipy.special import ive
from scipy.stats import ncx2

assert ql.__version__ == "1.41"
base = Path(__file__).resolve().parents[1] / "fixtures"

def write(name, header, rows):
    with (base / name).open("w", newline="") as fp:
        w = csv.writer(fp, lineterminator="\n")
        w.writerow(header.split())
        w.writerows(tuple(format(x, ".17g") for x in row) for row in rows)

def quantlib_rows():
    today = ql.Date(1, 1, 2025)
    ql.Settings.instance().evaluationDate = today
    for beta, vol, strike, r, side in itertools.product(
        (.25, .5, .8), (.18, .33), (85., 100., 115.), (-.02, .07), (-1, 1)
    ):
        alpha = vol * 100 ** (1 - beta)
        rate = ql.YieldTermStructureHandle(ql.FlatForward(today, r, ql.Actual365Fixed()))
        fd = ql.FdCEVVanillaEngine(100., alpha, beta, rate, 1500, 1500, 2)
        for style, ex in enumerate((ql.EuropeanExercise(today + 365),
                                    ql.BermudanExercise([today+137, today+291, today+365]),
                                    ql.AmericanExercise(today, today + 365))):
            v = ql.VanillaOption(ql.PlainVanillaPayoff(side, strike), ex)
            v.setPricingEngine(fd)
            yield side, strike, alpha, beta, r, style, v.NPV()

def absorbed_rows():
    # beta=.5: given Poisson N, terminal spot is Gamma(N,scale), with an atom for N=0.
    x, alpha, r = .07, .4, .15
    for b, k, side in itertools.product((0., r), (.03, .07, .12), (-1, 1)):
        def law(s, h):
            scale = alpha**2 / 2 * (h if b == 0 else expm1(b*h)/b)
            fwd = s*exp(b*h)
            return scale, fwd, fwd/scale
        def european(s, h):
            scale, fwd, mu = law(s, h)
            y = k/scale
            if side == 1:
                price = fwd*ncx2.sf(2*y,4,2*mu) - k*ncx2.cdf(2*mu,2,2*y)
            else:
                price = k*ncx2.sf(2*mu,2,2*y) - fwd*ncx2.cdf(2*y,4,2*mu)
            return exp(-r*h)*price
        def exercise_prem(s):
            return max(0., side*(s-k)-european(s,1.))
        scale, _, mu = law(x,1.)
        def weighted(s):
            y = s/scale
            density = (exp(-(sqrt(mu)-sqrt(y))**2)*sqrt(mu/y)*ive(1,2*sqrt(mu*y))/scale
                       if y else exp(-mu)*mu/scale)
            return density*exercise_prem(s)
        atom = exp(-mu)*exercise_prem(0.)
        cont = quad(weighted,0.,4.8,points=[k],epsabs=1e-12,limit=400)[0]
        e = european(x,2.)
        yield side,k,b,e,e+exp(-r)*(atom+cont)

if __name__ == "__main__":
    write("cev_fd_quantlib.csv", "side strike alpha beta r style price", quantlib_rows())
    write("cev_fd_absorbed.csv", "side strike drift european bermudan", absorbed_rows())
