"""Check the native three-factor FD grid against QuantLib 1.44."""
import argparse
import json
import subprocess

import QuantLib as ql


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("executable", help="build tools/verify_heston_hw_fd_grid.f90 against the FPM library")
    args = cli.parse_args()
    if ql.__version__ != "1.44":
        raise SystemExit("Use QuantLib 1.44 for the recorded comparison.")
    dc = ql.Actual365Fixed()
    date = ql.Date(2, ql.July, 2026)
    ql.Settings.instance().evaluationDate = date
    risk = ql.YieldTermStructureHandle(ql.FlatForward(date, .035, dc))
    div = ql.YieldTermStructureHandle(ql.FlatForward(date, .018, dc))
    s = ql.QuoteHandle(ql.SimpleQuote(100))
    heston = ql.HestonModel(ql.HestonProcess(risk, div, s, .05, 1.1, .045, .38, -.55))
    hw = ql.HullWhiteProcess(risk, .09, .018)
    errors = [[], [], []]
    rows = subprocess.check_output([args.executable], text=True).splitlines()
    if len(rows) != 33:
        raise AssertionError(len(rows))
    for row in rows:
        fields = row.split()
        a, days, style, side, status = map(int, fields[:5])
        rho, strike, native = map(float, fields[5:])
        if status != 0:
            raise AssertionError(row)
        expiry = date + days
        if style == 0:
            exercise = ql.EuropeanExercise(expiry)
        elif style == 1:
            exercise = ql.BermudanExercise([date + d for d in (91, 182, 273, days)])
        else:
            exercise = ql.AmericanExercise(date, expiry)
        option = ql.VanillaOption(ql.PlainVanillaPayoff(side, strike), exercise)
        engine = ql.FdHestonHullWhiteVanillaEngine(
            heston, hw, rho, 160 if style < 2 else 240, 155, 45, 26, 2, style == 0
        )
        option.setPricingEngine(engine)
        reference = option.NPV()
        errors[style].append((abs(native - reference), [a, days, rho, side, strike, native, reference]))
    print(json.dumps({
        name: dict(count=len(items), max_difference=max(items))
        for name, items in zip(("european", "bermudan", "american"), errors)
    }, indent=2))
    if max(errors[0])[0] > .025 or max(errors[1])[0] > .04 or max(errors[2])[0] > .06:
        raise AssertionError("FD methods disagree beyond the documented tolerances")


if __name__ == "__main__":
    main()
