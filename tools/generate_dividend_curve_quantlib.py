"""Regenerate two-curve European fixtures using QuantLib 1.41."""
import csv
from itertools import product
from pathlib import Path

import QuantLib as ql

assert ql.__version__ == "1.41", ql.__version__
fix = Path(__file__).resolve().parents[1] / "fixtures"
basis, calendar = ql.Actual365Fixed(), ql.NullCalendar()
date = ql.DateParser.parseISO
with (fix / "example_discount_factors.csv").open() as f:
    rates = list(csv.DictReader(f))
rate_days = [date(row["date"]) for row in rates]
asof = rate_days[0]
ql.Settings.instance().evaluationDate = asof
rates_curve = ql.DiscountCurve(rate_days, [float(row["discount"]) for row in rates], basis, calendar)

# Staggered relative to the rate pillars, with a negative initial yield.
pillars = ["2024-02-28", "2024-04-24", "2024-08-12", "2025-01-30", "2025-10-15"]
factors = [1., 1.007, .992, .951, .933]
yield_curve = ql.DiscountCurve(list(map(date, pillars)), factors, basis, calendar)
yield_curve.enableExtrapolation()
with (fix / "example_dividend_factors.csv").open("w", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(("date", "discount"))
    out.writerows(zip(pillars, factors))

spot = 100.
examples = []
with (fix / "dividend_curve_quantlib_1_41.csv").open("w", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(("expiry", "side", "spot", "strike", "years", "vol", "discount", "dividend_factor",
                  "price", "delta", "gamma", "vega", "parallel_rho"))
    expiries = ["2024-03-14", "2024-04-24", "2024-11-13", "2025-01-30", "2025-10-15", "2026-01-08"]
    for expiry, side, strike, vol in product(expiries, (1, -1), (97., 100., 103., 108.), (.18, .33)):
        maturity = date(expiry)
        process = ql.BlackScholesMertonProcess(
            ql.QuoteHandle(ql.SimpleQuote(spot)),
            ql.YieldTermStructureHandle(yield_curve),
            ql.YieldTermStructureHandle(rates_curve),
            ql.BlackVolTermStructureHandle(ql.BlackConstantVol(asof, calendar, vol, basis)),
        )
        kind = ql.Option.Call if side == 1 else ql.Option.Put
        option = ql.VanillaOption(ql.PlainVanillaPayoff(kind, strike), ql.EuropeanExercise(maturity))
        option.setPricingEngine(ql.AnalyticEuropeanEngine(process))
        price = option.NPV()
        out.writerow((expiry, side, spot, strike, basis.yearFraction(asof, maturity), vol,
                      rates_curve.discount(maturity), yield_curve.discount(maturity),
                      price, option.delta(), option.gamma(), option.vega(), option.rho()))
        if strike == 100. and vol == .33 and expiry in (expiries[0], expiries[-1]):
            examples.append((f"{expiry}-{'c' if side == 1 else 'p'}",
                             "C" if side == 1 else "P", spot, strike, expiry, price, vol))

for filename, column, ix in [("example_yield_curve_marks.csv", "price", 5),
                              ("example_yield_curve_vols.csv", "volatility", 6)]:
    with (fix / filename).open("w", newline="") as f:
        out = csv.writer(f, lineterminator="\n")
        out.writerow(("id", "side", "spot", "strike", "expiry", column))
        out.writerows((*row[:5], row[ix]) for row in examples)
