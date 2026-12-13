"""Compare three-factor FD Greeks with QuantLib 1.44 and Gaussian cash-event quadrature."""
import argparse
import csv
from functools import lru_cache
import json
import subprocess

import QuantLib as ql
from generate_hybrid_cash_quadrature import reference

FIELDS = ("price", "delta", "gamma", "vega")


def compare(rows):
    date = ql.Date(2, ql.July, 2026)
    ql.Settings.instance().evaluationDate = date
    dc = ql.Actual365Fixed()
    risk = ql.YieldTermStructureHandle(ql.FlatForward(date, .035, dc))
    div = ql.YieldTermStructureHandle(ql.FlatForward(date, .018, dc))
    s = ql.QuoteHandle(ql.SimpleQuote(100))
    model = ql.HestonModel(ql.HestonProcess(risk, div, s, .05, 1.1, .045, .38, -.55))
    hw = ql.HullWhiteProcess(risk, .09, .018)
    engine = ql.FdHestonHullWhiteVanillaEngine(model, hw, .3, 150, 175, 45, 24, 2, False)
    expiry = date + 365
    exercises = (ql.EuropeanExercise(expiry),
                 ql.BermudanExercise([date + d for d in (91, 182, 273, 365)]),
                 ql.AmericanExercise(date, expiry))

    @lru_cache(None)
    def ql_ref(style, side, strike):
        opt = ql.VanillaOption(ql.PlainVanillaPayoff(side, strike), exercises[style])
        opt.setPricingEngine(engine)
        return opt.NPV(), opt.delta(), opt.gamma()

    @lru_cache(None)
    def cash_ref(before, side, strike, t, ex):
        def price(spot, vol):
            return reference(spot, strike, ex, t, .04, .01, vol, .15, .025, .35, 12., side, before, 96)[1]
        lo, at, hi = (price(spot, .20) for spot in (99, 100, 101))
        vega = (price(100, .2002) - price(100, .1998)) / .0004
        return at, (hi-lo)/2, (hi-at)-(at-lo), vega

    measurements = []
    for row in rows:
        mode, grid, style, side = (int(row[k]) for k in ("mode", "grid", "style", "side"))
        strike, t, ex = (float(row[k]) for k in ("strike", "t", "ex_date"))
        if mode == 0:
            ref = ql_ref(style, side, strike)
        else:
            ref = cash_ref(bool(style), side, strike, t, ex)
        native = [float(row[k]) for k in FIELDS]
        measurements.append(dict(mode=mode, grid=grid, style=style, side=side, strike=strike,
                                 t=t, ex_date=ex, native=dict(zip(FIELDS, native)),
                                 reference=dict(zip(FIELDS, ref)),
                                 error=dict(zip(FIELDS, [abs(a-b) for a, b in zip(native, ref)]))))
    summaries = {}
    for mode, label in enumerate(("quantlib_no_cash", "gaussian_cash_six_months", "gaussian_cash_tomorrow")):
        summaries[label] = {}
        for grid in (1, 2):
            selected = [r for r in measurements if r["mode"] == mode and r["grid"] == grid]
            summaries[label][grid] = dict(count=len(selected), max_abs={
                k: max(row["error"][k] for row in selected) for k in selected[0]["error"]
            })
    return dict(quantlib_version=ql.__version__, summary=summaries, measurements=measurements)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    source = cli.add_mutually_exclusive_group(required=True)
    source.add_argument("--executable", help="build tools/verify_heston_hw_fd_greeks.f90 against the library")
    source.add_argument("--csv", help="use saved standard output from the native benchmark")
    args = cli.parse_args()
    if ql.__version__ != "1.44":
        raise SystemExit("Use QuantLib 1.44 for the recorded comparisons.")
    if args.csv:
        with open(args.csv, encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
    else:
        rows = list(csv.DictReader(subprocess.check_output([args.executable], text=True).splitlines()))
    if len(rows) != 52:
        raise AssertionError(f"52 native rows required, got {len(rows)}")
    print(json.dumps(compare(rows), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
