"""Regenerate the dated term-structure reference with QuantLib==1.41."""
import csv
from itertools import product
from pathlib import Path
import QuantLib as ql

assert ql.__version__ == "1.41", ql.__version__
root = Path(__file__).resolve().parents[1]
pillars = ["2024-02-28", "2024-03-29", "2024-09-01", "2025-02-28", "2026-02-28"]
factors = [1., 1.0015, .9875, .962, .915]
days = list(map(ql.DateParser.parseISO, pillars))
calendar, basis = ql.NullCalendar(), ql.Actual365Fixed()
asof = days[0]
ql.Settings.instance().evaluationDate = asof
curve = ql.DiscountCurve(days, factors, basis, calendar)
curve.enableExtrapolation()
discount_handle = ql.YieldTermStructureHandle(curve)
with (root / "fixtures" / "example_discount_factors.csv").open("w", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(("date", "discount"))
    out.writerows(zip(pillars, factors))
with (root / "fixtures" / "discount_quantlib_1_41.csv").open("w", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(("expiry", "side", "spot", "strike", "years", "dividend_yield", "vol", "discount",
                  "price", "delta", "gamma", "vega", "parallel_rho", "needs_extrapolation"))
    expiries = ["2024-03-14", "2024-03-29", "2024-07-03", "2025-02-28", "2026-02-28", "2026-08-28"]
    for expiry, side, strike, q, vol in product(expiries, (1, -1), (100., 103.), (0., .022), (.18, .33)):
        maturity = ql.DateParser.parseISO(expiry)
        spot = 100.
        process = ql.BlackScholesMertonProcess(
            ql.QuoteHandle(ql.SimpleQuote(spot)),
            ql.YieldTermStructureHandle(ql.FlatForward(asof, q, basis)),
            discount_handle,
            ql.BlackVolTermStructureHandle(ql.BlackConstantVol(asof, calendar, vol, basis)),
        )
        kind = ql.Option.Call if side == 1 else ql.Option.Put
        option = ql.VanillaOption(ql.PlainVanillaPayoff(kind, strike), ql.EuropeanExercise(maturity))
        option.setPricingEngine(ql.AnalyticEuropeanEngine(process))
        out.writerow((expiry, side, spot, strike, basis.yearFraction(asof, maturity), q, vol, curve.discount(maturity),
                      option.NPV(), option.delta(), option.gamma(), option.vega(), option.rho(), int(maturity > days[-1])))
