"""Regenerate synthetic European price panels with QuantLib 1.41 (optional)."""
from pathlib import Path

import QuantLib as ql

TRUTH = (.032, 1.4, .045, .55, -.72)
LOWER = (.003, .20, .008, .08, -.95)
UPPER = (.15, 4.5, .16, 1.3, .65)
STARTS = [(.06, 2.5, .025, .38, -.45), (.018, .7, .10, .82, -.20), (.048, 1.9, .06, .65, .20)]
today = ql.Date(4, ql.December, 2026)
ql.Settings.instance().evaluationDate = today
dc = ql.Actual365Fixed()
spot = 100.
training = (45, 120, 270, 525, 900)
holdout = (70, 365, 730)
engine = ql.AnalyticHestonEngine
integration = ql.AnalyticHestonEngine_Integration
out = Path(__file__).resolve().parents[1] / "fixtures" / "heston_calibration_synthetic.txt"
with out.open("w", newline="\n") as stream:
    def row(*args):
        print(*args, file=stream)

    row(len(training), len(holdout), len(STARTS))
    row(*LOWER)
    row(*UPPER)
    for x in STARTS:
        row(*x)
    for days in (*training, *holdout):
        maturity = today + days
        t = dc.yearFraction(today, maturity)
        r, q = .025 + .003*t, .01 + .002*t
        strikes = (79, 88, 94, 100, 106, 113, 124) if days in training else (82, 92, 98, 103, 109, 118, 129)
        risk = ql.YieldTermStructureHandle(ql.FlatForward(today, r, dc))
        div = ql.YieldTermStructureHandle(ql.FlatForward(today, q, dc))
        m = ql.HestonModel(ql.HestonProcess(risk, div, ql.QuoteHandle(ql.SimpleQuote(spot)), *TRUTH))
        pricer = engine(m, engine.AngledContour, integration.expSinh(2e-11))
        row(len(strikes), spot, t, r, q)
        for k in strikes:
            side = -1 if k <= spot*risk.discount(maturity)**-1*div.discount(maturity) else 1
            opt = ql.VanillaOption(ql.PlainVanillaPayoff(side, k), ql.EuropeanExercise(maturity))
            opt.setPricingEngine(pricer)
            row(side, k, max(0., opt.NPV()), 1.)
