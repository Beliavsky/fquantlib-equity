"""Reference prices for cash events under the QuantLib 1.41 Spot model."""
import csv
from itertools import product
from pathlib import Path

import QuantLib as ql

assert ql.__version__ == "1.41"
today = ql.Date(4, 1, 2024)
ql.Settings.instance().evaluationDate = today
dc = ql.Actual365Fixed()
calendar = ql.NullCalendar()
markets = [
    (100., 100., 365, .04, 0., .22, (73,), (3.,)),
    (100., 92., 180, .03, 0., .18, (15, 130), (3.5, 2.)),
    (120., 100., 60, .04, 0., .20, (4,), (12.,)),
    (100., 110., 365, -.01, .02, .32, (182, 300), (5., 4.)),
    (100., 103., 96, .05, .01, .18, (4, 93), (1.25, 2.)),
    (85., 100., 730, .04, .01, .38, (200, 201), (2., 4.)),
]
path = Path(__file__).resolve().parents[1] / "fixtures" / "cash_quantlib_1_41.csv"
with path.open("w", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(["side", "american", "spot", "strike", "t", "r", "q", "vol",
                  "n", "time1", "cash1", "time2", "cash2", "price", "delta", "gamma"])
    for (s, k, days, r, q, vol, exdays, amounts), side, early in product(markets, (1, -1), (0, 1)):
        risk = ql.YieldTermStructureHandle(ql.FlatForward(today, r, dc))
        div = ql.YieldTermStructureHandle(ql.FlatForward(today, q, dc))
        sigma = ql.BlackVolTermStructureHandle(ql.BlackConstantVol(today, calendar, vol, dc))
        process = ql.BlackScholesMertonProcess(ql.QuoteHandle(ql.SimpleQuote(s)), div, risk, sigma)
        payoff = ql.PlainVanillaPayoff(ql.Option.Call if side == 1 else ql.Option.Put, k)
        exercise = ql.AmericanExercise(today, today+days) if early else ql.EuropeanExercise(today+days)
        option = ql.VanillaOption(payoff, exercise)
        schedule = [ql.FixedDividend(d, today+day) for day, d in zip(exdays, amounts)]
        option.setPricingEngine(ql.FdBlackScholesVanillaEngine(process, schedule, 1600, 1800, 2))
        pairs = [val for day, amount in zip(exdays, amounts) for val in (day/365, amount)]
        out.writerow([side, early, s, k, days/365, r, q, vol, len(exdays),
                      *(pairs + [0., 0.]*(2-len(exdays))), option.NPV(), option.delta(), option.gamma()])
