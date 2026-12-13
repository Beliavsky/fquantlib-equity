"""Benchmark QuantLib 1.41 fixed-point settings, and save reproducible prices."""
import argparse
import csv
from pathlib import Path
from statistics import median
from time import process_time

import QuantLib as ql

from generate_bjerksund_fixture import ASOF


def make_option(row, scheme):
    dc = ql.Actual365Fixed()
    def flat(field):
        return ql.YieldTermStructureHandle(ql.FlatForward(ASOF, float(row[field]), dc))

    spot = ql.QuoteHandle(ql.SimpleQuote(float(row["spot"])))
    vol = ql.BlackVolTermStructureHandle(
        ql.BlackConstantVol(ASOF, ql.NullCalendar(), float(row["vol"]), dc))
    process = ql.BlackScholesMertonProcess(spot, flat("dividend_yield"), flat("rate"), vol)
    side = ql.Option.Call if int(row["side"]) == 1 else ql.Option.Put
    days = round(365 * float(row["years"]))
    if abs(days / 365 - float(row["years"])) > 1e-12:
        raise ValueError("fixture maturity not expressible as an ACT/365F date")
    option = ql.VanillaOption(ql.PlainVanillaPayoff(side, float(row["strike"])),
                             ql.AmericanExercise(ASOF, ASOF + days))
    option.setPricingEngine(ql.QdFpAmericanEngine(process, scheme))
    return option


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--timing", action="store_true")
    args = parser.parse_args()
    if ql.__version__ != "1.41":
        parser.error("use QuantLib Python 1.41")
    ql.Settings.instance().evaluationDate = ASOF
    with args.input.open(newline="") as source:
        reader = csv.DictReader(source)
        rows = list(reader)
        fields = reader.fieldnames
    cohorts = {
        "calls": lambda row: int(row["side"]) == 1,
        "puts": lambda row: int(row["side"]) == -1,
        "near": lambda row: int(row["boundary_probe"]) == 1,
        "all": lambda row: True,
    }
    additions = []
    for preset in ("accurate", "highPrecision"):
        options = [make_option(row, getattr(ql.QdFpAmericanEngine, preset + "Scheme")()) for row in rows]
        name = "qdfp_" + preset
        additions.append(name)
        for option, row in zip(options, rows):
            row[name] = option.NPV()
        if args.timing:
            for group, predicate in cohorts.items():
                batch = [opt for opt, row in zip(options, rows) if predicate(row)]
                elapsed = []
                for _ in range(5):
                    start = process_time()
                    for _ in range(5):
                        for opt in batch:
                            opt.recalculate()  # Force native repricing, not a cached NPV.
                    elapsed.append((process_time() - start) * 1e6 / (5 * len(batch)))
                print(f"{preset},{group},{len(batch)},{median(elapsed):.3f} us")
    with args.output.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=fields + additions, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
