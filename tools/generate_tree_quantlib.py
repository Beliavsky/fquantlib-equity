"""QuantLib 1.41 same-lattice and finite-difference reference prices."""
import csv
from itertools import product
from pathlib import Path

import QuantLib as ql

assert ql.__version__ == "1.41"
today = ql.Date(4, 1, 2024)
ql.Settings.instance().evaluationDate = today
dc = ql.Actual365Fixed()
cal = ql.NullCalendar()
path = Path(__file__).resolve().parents[1] / "fixtures" / "tree_quantlib_1_41.csv"
# Flat-rate examples include negative interest, early-exercise puts, and
# high dividend yields so some calls exercise early.
markets = [
    (100.0, 85.0, 30, .03, 0.0, .2),
    (100.0, 100.0, 90, .05, 0.0, .22),
    (100.0, 110.0, 365, .06, 0.0, .25),
    (100.0, 130.0, 180, .07, .02, .15),
    (100.0, 80.0, 365, .02, .08, .20),
    (100.0, 100.0, 730, .015, .09, .30),
    (100.0, 105.0, 200, -.015, .01, .15),
    (240.0, 250.0, 365, .03, .015, .4),
]
with path.open("w", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(["side", "american", "s", "k", "t", "r", "q", "vol", "steps", "ql_crr", "limit_ref"])
    for (s, k, days, r, q, vol), side, early in product(markets, (1, -1), (0, 1)):
        end = today + days
        payoff = ql.PlainVanillaPayoff(ql.Option.Call if side == 1 else ql.Option.Put, k)
        exercise = ql.AmericanExercise(today, end) if early else ql.EuropeanExercise(end)
        option = ql.VanillaOption(payoff, exercise)
        risk = ql.YieldTermStructureHandle(ql.FlatForward(today, r, dc))
        div = ql.YieldTermStructureHandle(ql.FlatForward(today, q, dc))
        sigma = ql.BlackVolTermStructureHandle(ql.BlackConstantVol(today, cal, vol, dc))
        process = ql.BlackScholesMertonProcess(ql.QuoteHandle(ql.SimpleQuote(s)), div, risk, sigma)
        option.setPricingEngine(ql.FdBlackScholesVanillaEngine(process, 1600, 1800, 2)
                                if early else ql.AnalyticEuropeanEngine(process))
        limit_ref = option.NPV()
        for steps in (25, 100, 400):
            option.setPricingEngine(ql.BinomialVanillaEngine(process, "crr", steps))
            out.writerow([side, early, s, k, days/365, r, q, vol, steps, option.NPV(), limit_ref])
