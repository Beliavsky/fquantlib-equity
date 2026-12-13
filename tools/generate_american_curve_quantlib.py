"""Regenerate reference prices using QuantLib 1.41's term-structure FD engine."""
import csv
from itertools import product
from math import exp
from pathlib import Path
import QuantLib as ql

assert ql.__version__ == "1.41", ql.__version__
root = Path(__file__).resolve().parents[1]
today = ql.Date(28, 2, 2024)
ql.Settings.instance().evaluationDate = today
basis = ql.Actual365Fixed()
calendar = ql.NullCalendar()
breaks = (90, 183, 365, 730)
forwards = (-.045, .095, .027, .06)
dfs = [1.]
for left, right, rate in zip((0, *breaks[:-1]), breaks, forwards):
    dfs.append(dfs[-1]*exp(-rate*(right-left)/365))
dates = [today, *(today+d for d in breaks)]
curve = ql.DiscountCurve(dates, dfs, basis, calendar)
with (root / "fixtures" / "american_curve_discounts.csv").open("w", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(("date", "discount"))
    out.writerows((date.ISO(), df) for date, df in zip(dates, dfs))
markets = (
    (100., 100., 365, .01, .23, (), ()),
    (100., 105., 365, 0., .28, (90, 240), (1.25, 2.5)),  # first dividend coincides with a rate change
    (100., 95., 270, .025, .26, (45, 183), (2.0, 1.0)),
    (92., 100., 730, .015, .32, (120, 365), (4.0, 3.0)),
)
with (root / "fixtures" / "american_curve_quantlib_1_41.csv").open("w", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(("side", "american", "spot", "strike", "expiry", "q", "vol", "n",
                  "cash_date1", "amount1", "cash_date2", "amount2", "price", "delta", "gamma"))
    for (s, k, days, q, vol, exdays, amounts), side, american in product(markets, (1, -1), (0, 1)):
        process = ql.BlackScholesMertonProcess(
            ql.QuoteHandle(ql.SimpleQuote(s)),
            ql.YieldTermStructureHandle(ql.FlatForward(today, q, basis)),
            ql.YieldTermStructureHandle(curve),
            ql.BlackVolTermStructureHandle(ql.BlackConstantVol(today, calendar, vol, basis)),
        )
        payoff = ql.PlainVanillaPayoff(ql.Option.Call if side == 1 else ql.Option.Put, k)
        expiry = today+days
        exercise = ql.AmericanExercise(today, expiry) if american else ql.EuropeanExercise(expiry)
        option = ql.VanillaOption(payoff, exercise)
        dividends = [ql.FixedDividend(amount, today+day) for day, amount in zip(exdays, amounts)]
        option.setPricingEngine(ql.FdBlackScholesVanillaEngine(process, dividends, 1800, 1900, 2))
        events = [x for d, c in zip(exdays, amounts) for x in ((today+d).ISO(), c)]
        out.writerow([side, american, s, k, expiry.ISO(), q, vol, len(exdays),
                      *(events + ["0000-00-00", 0]*(2-len(exdays))), option.NPV(), option.delta(), option.gamma()])
