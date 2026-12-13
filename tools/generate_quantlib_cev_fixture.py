"""Generate CSV oracle for driftless CEV using QuantLib 1.41 (optional)."""
import csv
import itertools
from pathlib import Path

import QuantLib as ql

if ql.__version__ != "1.41":
    raise RuntimeError("Fixture pinned to QuantLib 1.41")

today = ql.Date(1, 1, 2025)
ql.Settings.instance().evaluationDate = today
out = Path(__file__).resolve().parents[1] / "fixtures" / "quantlib_cev.csv"
base = (
    (f, k * f, days, vol * f ** (1 - beta), beta, r)
    for f, k, days, vol, beta, r in itertools.product(
        (1.0, 100.0), (0.8, 1.0, 1.2), (91, 365), (0.16, 0.65),
        (0.0, 0.3, 0.5, 0.85, 1.2, 1.5), (-0.01, 0.05)
    )
)
extra = [(100.0, k, 365, 0.1, 0.5, 0.03) for k in (98.0, 100.0, 102.0)]
extra += [(0.07, 0.07, 730, 0.4, 0.5, 0.04), (1.0, 1.0, 365, 1.0, 1.5, 0.03)]
with out.open("w", newline="") as fp:
    writer = csv.writer(fp, lineterminator="\n")
    writer.writerow("side f0 strike t alpha beta discount price".split())
    for f, k, days, alpha, beta, r in itertools.chain(base, extra):
        curve = ql.FlatForward(today, r, ql.Actual365Fixed())
        maturity = today + days
        engine = ql.AnalyticCEVEngine(f, alpha, beta, ql.YieldTermStructureHandle(curve))
        for side in (1, -1):
            option = ql.VanillaOption(ql.PlainVanillaPayoff(side, k), ql.EuropeanExercise(maturity))
            option.setPricingEngine(engine)
            row = [side, f, k, days / 365, alpha, beta, curve.discount(maturity), option.NPV()]
            writer.writerow(format(x, ".17g") for x in row)
