"""Regenerate European hybrid prices with QuantLib-Python 1.41."""
from pathlib import Path
import csv
import itertools
import QuantLib as ql


def main():
    if ql.__version__ != "1.41":
        raise RuntimeError("Use QuantLib 1.41 to reproduce this fixture")
    today = ql.Date(2, 1, 2025)
    ql.Settings.instance().evaluationDate = today
    dc = ql.Actual365Fixed()
    stock = ql.QuoteHandle(ql.SimpleQuote(100.0))
    path = Path(__file__).resolve().parents[1] / "fixtures" / "heston_hw.csv"
    with path.open("w", newline="") as handle:
        w = csv.writer(handle, lineterminator="\n")
        w.writerow("days,r,q,v0,kappa,theta,sigma,rho,a,eta,side,strike,price".split(","))
        for days, carry, variance, rates in itertools.product(
            (91, 730, 2555), ((0.035, 0.013), (-0.012, 0.02)),
            ((0.042, 1.35, 0.057, 0.39, -0.72), (0.07, 0.65, 0.032, 0.32, 0.4)),
            ((0.15, 0.0), (0.15, 0.025), (1e-8, 0.06), (1.2, 0.075)),
        ):
            r, q = carry
            a, eta = rates
            rf = ql.YieldTermStructureHandle(ql.FlatForward(today, r, dc))
            dq = ql.YieldTermStructureHandle(ql.FlatForward(today, q, dc))
            model = ql.HestonModel(ql.HestonProcess(rf, dq, stock, *variance))
            # The QuantLib model constraint excludes exactly zero rate vol.
            if eta == 0.0:
                engine = ql.AnalyticHestonEngine(model, 192)
            else:
                engine = ql.AnalyticHestonHullWhiteEngine(model, ql.HullWhite(rf, a, eta), 192)
            for side, strike in itertools.product((1, -1), (65.0, 90.0, 100.0, 112.0, 150.0)):
                payoff = ql.PlainVanillaPayoff(side, strike)
                option = ql.VanillaOption(payoff, ql.EuropeanExercise(today + days))
                option.setPricingEngine(engine)
                w.writerow((days, r, q, *variance, *rates, side, strike, format(option.NPV(), ".17g")))


if __name__ == "__main__":
    main()
