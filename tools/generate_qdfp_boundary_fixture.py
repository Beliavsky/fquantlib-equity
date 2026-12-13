"""Generate independent exercise-neighborhood probes with QuantLib 1.41."""
import argparse
import csv
from pathlib import Path

import QuantLib as ql

from generate_qdfp_fixture import ASOF, make_option

# (days, rate, yield, vol); positive carry and equal/near-equal rates.
MARKETS = [(30, .04, .09, .18), (365, .03, .05, .25), (730, .07, .03, .45),
           (90, .04, .04, .25), (365, .0496, .05, .3), (180, .0512, .05, .2)]
OFFSETS = [-.015, -.005, .005, .015]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    if ql.__version__ != "1.41":
        parser.error("use QuantLib Python 1.41")
    ql.Settings.instance().evaluationDate = ASOF
    engine = ql.QdFpAmericanEngine
    accurate, precise = engine.accurateScheme(), engine.highPrecisionScheme()
    fieldnames = ["side", "spot", "strike", "years", "rate", "dividend_yield", "vol",
                  "premium_crossing", "offset", "exercise", "qdfp_accurate", "qdfp_highPrecision"]
    with args.output.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        for side in (1, -1):
            for days, rate, yield_, vol in MARKETS:
                strike = 100.
                row = dict(side=side, strike=strike, years=days / 365, rate=rate,
                           dividend_yield=yield_, vol=vol)

                def value(s, scheme):
                    return make_option(dict(row, spot=s), scheme).NPV()

                def premium(s):
                    return value(s, precise) - max(0., side * (s - strike))

                # A price-observable guide, not an assertion of the analytic
                # boundary. A small positive premium avoids classifying noise.
                def in_exercise(s):
                    return premium(s) <= 2e-5

                lo, hi = (strike, 8 * strike) if side == 1 else (.05 * strike, strike)
                assert in_exercise(lo) == (side == -1) and in_exercise(hi) == (side == 1)
                for _ in range(32):
                    mid = .5 * (lo + hi)
                    if in_exercise(mid) == (side == 1):
                        hi = mid
                    else:
                        lo = mid
                center = .5 * (lo + hi)
                for off in OFFSETS:
                    spot = center * (1 + off)
                    precise_price = value(spot, precise)
                    exercise = int(side * off > 0)
                    observed_premium = precise_price - max(0., side * (spot - strike))
                    assert (abs(observed_premium) < 2e-5 if exercise else observed_premium > 2e-5), (row, off, observed_premium)
                    writer.writerow(dict(row, spot=spot, premium_crossing=center, offset=off,
                                         exercise=exercise, qdfp_accurate=value(spot, accurate),
                                         qdfp_highPrecision=precise_price))


if __name__ == "__main__":
    main()
