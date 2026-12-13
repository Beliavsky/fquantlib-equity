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
with (root / "fixtures" / "american_curve_discounts.csv").open() as f:
    rates = list(csv.DictReader(f))
dates = [ql.DateParser.parseISO(row["date"]) for row in rates]
curve = ql.DiscountCurve(dates, [float(row["discount"]) for row in rates], basis, calendar)

breaks = (60, 90, 240, 430, 620)
forwards = (-.13, .15, -.02, .025, .05)
factors = [1.]
for left, right, q in zip((0, *breaks[:-1]), breaks, forwards):
    factors.append(factors[-1]*exp(-q*(right-left)/365))
yield_dates = [today, *(today+d for d in breaks)]
yield_curve = ql.DiscountCurve(yield_dates, factors, basis, calendar)
yield_curve.enableExtrapolation()
with (root / "fixtures" / "american_yield_curve_factors.csv").open("w", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(("date", "discount"))
    out.writerows((date.ISO(), factor) for date, factor in zip(yield_dates, factors))
markets = (
    (100., 100., 365, .23, (), ()),
    (100., 105., 365, .28, (90, 240), (1.25, 2.5)),  # day 90: both curves change; day 240: yield changes
    (100., 95., 270, .26, (45, 183), (2.0, 1.0)),
    (92., 100., 730, .32, (120, 365), (4.0, 3.0)),
)
with (root / "fixtures" / "american_yield_curve_quantlib_1_41.csv").open("w", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(("side", "american", "spot", "strike", "expiry", "vol", "n",
                  "cash_date1", "amount1", "cash_date2", "amount2", "price", "delta", "gamma"))
    for (s, k, days, vol, exdays, amounts), side, american in product(markets, (1, -1), (0, 1)):
        process = ql.BlackScholesMertonProcess(
            ql.QuoteHandle(ql.SimpleQuote(s)),
            ql.YieldTermStructureHandle(yield_curve),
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
        out.writerow([side, american, s, k, expiry.ISO(), vol, len(exdays),
                      *(events + ["0000-00-00", 0]*(2-len(exdays))), option.NPV(), option.delta(), option.gamma()])

marks = []
with (root / "fixtures" / "american_yield_curve_quantlib_1_41.csv").open() as f:
    for i, row in enumerate(csv.DictReader(f), 1):
        if not (row["american"] == "1" and row["side"] == "1"):
            continue
        value = float(row["price"])
        schedule = f"s{i}" if int(row["n"]) else "-"
        marks.append((f"c{i}", "A", "C", row["spot"], row["strike"], row["expiry"], value-.01, value+.01, schedule, row))
with (root / "fixtures" / "example_american_yield_curve_chain.csv").open("w", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(("id", "exercise", "side", "spot", "strike", "expiry", "bid", "ask", "schedule"))
    out.writerows(mark[:-1] for mark in marks)
with (root / "fixtures" / "example_american_yield_curve_cash.csv").open("w", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(("schedule", "ex_date", "cash"))
    for *_, schedule, row in marks:
        for j in range(1, int(row["n"])+1):
            out.writerow((schedule, row[f"cash_date{j}"], row[f"amount{j}"]))
