"""Generate positive-volatility BAW references using QuantLib Python 1.41."""
import argparse
import csv
from itertools import product
from pathlib import Path

import QuantLib as ql

ASOF = ql.Date(28, ql.February, 2024)
DAY_COUNT = ql.Actual365Fixed()
CALENDAR = ql.NullCalendar()


def make(side,days,r,q,vol):
    spot = ql.SimpleQuote(100.)
    risk = ql.FlatForward(ASOF,r,DAY_COUNT)
    dividends = ql.FlatForward(ASOF,q,DAY_COUNT)
    volatility = ql.BlackConstantVol(ASOF,CALENDAR,vol,DAY_COUNT)
    process = ql.BlackScholesMertonProcess(
        ql.QuoteHandle(spot),ql.YieldTermStructureHandle(dividends),ql.YieldTermStructureHandle(risk),
        ql.BlackVolTermStructureHandle(volatility))
    payoff = ql.PlainVanillaPayoff(ql.Option.Call if side==1 else ql.Option.Put,100.)
    option = ql.VanillaOption(payoff,ql.AmericanExercise(ASOF,ASOF+days))
    option.setPricingEngine(ql.BaroneAdesiWhaleyApproximationEngine(process))
    def price(s):
        spot.setValue(s)
        return option.NPV()
    return price


def cases():
    for side,days,(r,q),vol in product((1,-1),(30,183,365,730),((.025,0.),(.05,.02),(.04,.09)),(.15,.30)):
        price = make(side,days,r,q,vol)
        for s in (70.,90.,100.,110.,145.):
            yield side,s,100.,days/365,r,q,vol,price(s),0
    # Select the change from continuation to exercise independently in the
    # upstream engine, then test prices on both sides. The exercise root
    # itself is not exposed in the Python API.
    for side,days,(r,q) in product((1,-1),(90,365),((.03,.05),(.07,.10))):
        vol = .25
        price = make(side,days,r,q,vol)
        lo,hi = 20.,500.
        for _ in range(45):
            mid = (lo+hi)/2
            immediate = max(0.,side*(mid-100.))
            exercise = immediate > 0 and price(mid) == immediate
            if exercise == (side==1):
                hi = mid
            else:
                lo = mid
        boundary = (lo+hi)/2
        assert 20. < boundary < 500.,(side,days,r,q,boundary)
        for fraction in (.985,.9975,1.0025,1.015):
            s = boundary*fraction
            yield side,s,100.,days/365,r,q,vol,price(s),1


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output",type=Path)
    args = p.parse_args()
    if ql.__version__ != "1.41":
        p.error("use the pinned QuantLib Python 1.41 release")
    ql.Settings.instance().evaluationDate = ASOF
    with args.output.open("w",newline="") as f:
        w = csv.writer(f,lineterminator="\n")
        w.writerow(("side","spot","strike","years","rate","dividend_yield","vol","quantlib_value","boundary_probe"))
        w.writerows(cases())


if __name__ == "__main__":
    main()
