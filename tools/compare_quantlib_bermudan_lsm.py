#!/usr/bin/env python3
"""Compare the fitted-policy estimate with QuantLib's Bermudan FD solver."""
import csv
import subprocess
import sys

import QuantLib as ql


def main(binary):
    today = ql.Date(4, ql.December, 2026)
    ql.Settings.instance().evaluationDate = today
    dc = ql.Actual365Fixed()
    offsets = [91, 182, 273, 365]
    dates = [today + d for d in offsets]
    times = [dc.yearFraction(today, date) for date in dates]
    cases = [
        ("P", 100, 100, 0.05, 0, 0.2),
        ("C", 100, 100, 0.03, 0.09, 0.2),
        ("P", 90, 100, 0.08, 0.025, 0.32),
        ("C", 123, 110, 0.03, 0.09, 0.25),
    ]
    print("side,spot,strike,lsm,quantlib,standard_error,gap_in_standard_errors")
    for side, s, k, r, q, v in cases:
        rate = ql.YieldTermStructureHandle(ql.FlatForward(today, r, dc))
        div = ql.YieldTermStructureHandle(ql.FlatForward(today, q, dc))
        vol = ql.BlackVolTermStructureHandle(ql.BlackConstantVol(today, ql.NullCalendar(), v, dc))
        process = ql.BlackScholesMertonProcess(ql.QuoteHandle(ql.SimpleQuote(s)), div, rate, vol)
        payoff = ql.PlainVanillaPayoff(ql.Option.Call if side == "C" else ql.Option.Put, k)
        option = ql.VanillaOption(payoff, ql.BermudanExercise(dates))
        option.setPricingEngine(ql.FdBlackScholesVanillaEngine(process, 1800, 1300, 2))
        ref = option.NPV()
        args = [side, s, k, times[-1], r, q, v, *times[:-1]]
        out = subprocess.check_output(
            [binary, *map(str, args), "--train=131072", "--price=524288", "--seed=204"], text=True
        )
        row = next(csv.DictReader(out.splitlines()))
        price, se = (float(row[name]) for name in ("price", "standard_error"))
        gap = (price - ref) / se
        print(f"{side},{s},{k},{price:.8f},{ref:.8f},{se:.8f},{gap:.3f}")
        assert abs(gap) < 3, (side, s, k, price, ref, se)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: compare_quantlib_bermudan_lsm.py path/to/bermudan_lsm")
    main(sys.argv[1])
