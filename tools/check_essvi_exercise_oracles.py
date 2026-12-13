"""Reproduce the independent flat-volatility anchors in test_essvi_exercise."""
import argparse
from math import erfc, exp, fsum, log, pi, sqrt

SPOT, STRIKE = 100.0, 100.0
RATE, YIELD, VOL, EXPIRY = 0.075, 0.09, 0.24, 0.75


def black_scholes(side, spot, t):
    sd = VOL*sqrt(t)
    d1 = (log(spot/STRIKE)+(RATE-YIELD+VOL**2/2)*t)/sd
    d2 = d1-sd
    return 0.5*side*(spot*exp(-YIELD*t)*erfc(-side*d1/sqrt(2))
                     - STRIKE*exp(-RATE*t)*erfc(-side*d2/sqrt(2)))


def midpoint_bermudan(side, intervals=40000):
    exercise_date = EXPIRY/2
    width = 20/intervals

    def integrand(j):
        z = -10+(j+0.5)*width
        stock = SPOT*exp((RATE-YIELD-VOL**2/2)*exercise_date+VOL*sqrt(exercise_date)*z)
        return exp(-z*z/2)*max(side*(stock-STRIKE), black_scholes(side, stock, EXPIRY-exercise_date))

    return fsum(map(integrand, range(intervals)))*width*exp(-RATE*exercise_date)/sqrt(2*pi)


def american_quantlib():
    import QuantLib as ql
    now = ql.Date(1, 1, 2023)
    end = now+270  # Actual/360 = 0.75 exactly
    ql.Settings.instance().evaluationDate = now
    dc = ql.Actual360()
    spot = ql.QuoteHandle(ql.SimpleQuote(SPOT))
    r = ql.YieldTermStructureHandle(ql.FlatForward(now, RATE, dc))
    q = ql.YieldTermStructureHandle(ql.FlatForward(now, YIELD, dc))
    v = ql.BlackVolTermStructureHandle(ql.BlackConstantVol(now, ql.NullCalendar(), VOL, dc))
    engine = ql.FdBlackScholesVanillaEngine(ql.BlackScholesMertonProcess(spot, q, r, v), 1500, 1800)
    for side in (ql.Option.Put, ql.Option.Call):
        option = ql.VanillaOption(ql.PlainVanillaPayoff(side, STRIKE), ql.AmericanExercise(now, end))
        option.setPricingEngine(engine)
        print(f"QuantLib {ql.__version__} American {side}: {option.NPV():.14f}")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--quantlib", action="store_true", help="Also compute the American reference with QuantLib")
    args = p.parse_args()
    for right in (-1, 1):
        p1, p2 = (midpoint_bermudan(right, n) for n in (40000, 80000))
        if abs(p1-p2) > 1e-7:
            raise ValueError("midpoint quadrature did not stabilize")
        print(f"Side {right}: European {black_scholes(right, SPOT, EXPIRY):.14f}, one-date Bermudan {p1:.14f}")
    if args.quantlib:
        american_quantlib()
