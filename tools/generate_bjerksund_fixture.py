"""Price the unchanged BAW benchmark contracts with QuantLib 1.41's Bjerksund–Stensland engine."""
import argparse
import csv
from pathlib import Path

import QuantLib as ql

ASOF = ql.Date(28, ql.February, 2024)


def price(side, spot, strike, days, r, q, vol):
    count = ql.Actual365Fixed()
    u = ql.QuoteHandle(ql.SimpleQuote(spot))
    rf = ql.YieldTermStructureHandle(ql.FlatForward(ASOF,r,count))
    div = ql.YieldTermStructureHandle(ql.FlatForward(ASOF,q,count))
    bv = ql.BlackVolTermStructureHandle(ql.BlackConstantVol(ASOF,ql.NullCalendar(),vol,count))
    process = ql.BlackScholesMertonProcess(u,div,rf,bv)
    payoff = ql.PlainVanillaPayoff(ql.Option.Call if side == 1 else ql.Option.Put,strike)
    option = ql.VanillaOption(payoff,ql.AmericanExercise(ASOF,ASOF+days))
    option.setPricingEngine(ql.BjerksundStenslandApproximationEngine(process))
    return option.NPV()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("input",type=Path)
    p.add_argument("output",type=Path)
    opt = p.parse_args()
    if ql.__version__ != "1.41":
        p.error("use the pinned QuantLib Python 1.41 release")
    ql.Settings.instance().evaluationDate = ASOF
    with opt.input.open() as f, opt.output.open("w",newline="") as out:
        rows = csv.DictReader(f)
        writer = csv.DictWriter(out,fieldnames=rows.fieldnames+["quantlib_bjerksund"],lineterminator="\n")
        writer.writeheader()
        for row in rows:
            row["quantlib_bjerksund"] = price(
                int(row["side"]),float(row["spot"]),float(row["strike"]),round(365*float(row["years"])),
                float(row["rate"]),float(row["dividend_yield"]),float(row["vol"]))
            writer.writerow(row)


if __name__ == "__main__":
    main()
