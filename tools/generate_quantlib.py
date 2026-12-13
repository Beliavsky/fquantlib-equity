"""Regenerate the reference CSV: python -m pip install QuantLib==1.41."""
import csv
from itertools import product
from math import exp, log, sqrt
from pathlib import Path
import QuantLib as ql

assert ql.__version__ == "1.41", ql.__version__
path = Path(__file__).resolve().parents[1] / "fixtures" / "quantlib_1_41.csv"
with path.open("w", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(("side", "spot", "strike", "years", "rate", "dividend_yield", "vol",
                  "price", "delta", "gamma", "vega", "theta", "rho", "iv_ref"))
    for side, k, t, r, q, vol in product((1, -1), (70., 96., 100., 104., 135.),
                                       (1/365, .25, 2.), (-.015, .04), (0., .025), (.15, .5)):
        s = 100.
        k_type = ql.Option.Call if side == 1 else ql.Option.Put
        forward = s*exp((r-q)*t)
        disc = exp(-r*t)
        sd = vol*sqrt(t)
        if abs(log(forward/k)/sd) > 7:
            continue  # QuantLib's closed form is not the independently tested deep-tail oracle.
        b = ql.BlackCalculator(ql.PlainVanillaPayoff(k_type, k), forward, sd, disc)
        price = b.value()
        lower = disc*max(0., side*(forward-k))
        upper = disc*(forward if side == 1 else k)
        iv_ref = -1.
        if price-lower > 1.e-10 and upper-price > 1.e-10 and b.vega(t) > 1.e-4:
            iv_ref = ql.blackFormulaImpliedStdDev(k_type, k, forward, price, disc, 0.,
                                                 sd, 1.e-13, 200)/sqrt(t)
        out.writerow((side, s, k, t, r, q, vol, price, b.delta(s), b.gamma(s), b.vega(t),
                      b.theta(s, t), b.rho(t), iv_ref))
