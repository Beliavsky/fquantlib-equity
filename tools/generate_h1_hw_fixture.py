"""Regenerate the H1-HW pricing comparisons with QuantLib-Python 1.41."""
from pathlib import Path
import argparse
import csv
import itertools
import QuantLib as ql

DAY = ql.Date(2, 1, 2025)
STRIKES = (40.0, 80.0, 100.0, 120.0, 180.0)
GRIDS = ((30, 70, 27, 13), (60, 115, 43, 19), (100, 160, 59, 25), (145, 215, 76, 33))


def engines(vol, a, eta, rho):
    dc = ql.Actual365Fixed()
    rf = ql.YieldTermStructureHandle(ql.FlatForward(DAY, 0.02, dc))
    dq = ql.YieldTermStructureHandle(ql.FlatForward(DAY, 0.0, dc))
    equity = ql.QuoteHandle(ql.SimpleQuote(100.0))
    model = ql.HestonModel(ql.HestonProcess(rf, dq, equity, 0.05, 0.3, 0.05, vol, -0.3))
    rates = ql.HullWhite(rf, a, eta)
    return ql.AnalyticH1HWEngine(model, rates, rho, 192), model, rf


def option(side, strike, days):
    return ql.VanillaOption(ql.PlainVanillaPayoff(side, strike), ql.EuropeanExercise(DAY + days))


def main():
    if ql.__version__ != "1.41":
        raise RuntimeError("Use QuantLib 1.41 to reproduce the fixture")
    ap = argparse.ArgumentParser()
    ap.add_argument("--fd", action="store_true", help="Run the separate three-factor refinement comparison")
    args = ap.parse_args()
    ql.Settings.instance().evaluationDate = DAY
    if args.fd:
        print("vol_of_vol,t_grid,x_grid,v_grid,r_grid,fd_independent,fd_correlated,fd_lift")
        for vol in (0.3, 0.6):
            _, model, rf = engines(vol, 0.01, 0.01, 0.6)
            rp = ql.HullWhiteProcess(rf, 0.01, 0.01)
            opt = option(1, 100.0, 3650)
            for grid in GRIDS:
                prices = []
                for rho in (0.0, 0.6):
                    opt.setPricingEngine(ql.FdHestonHullWhiteVanillaEngine(model, rp, rho, *grid))
                    prices.append(opt.NPV())
                print(*((vol,) + grid + tuple(prices) + (prices[1] - prices[0],)), sep=",", flush=True)
        return
    path = Path(__file__).resolve().parents[1] / "fixtures" / "h1_hw.csv"
    with path.open("w", newline="") as handle:
        w = csv.writer(handle, lineterminator="\n")
        w.writerow(("days", "vol_of_vol", "a", "eta", "rho", "side", "strike", "price"))
        for days, vol, a, rho in itertools.product((91, 730, 3650), (0.3, 0.6), (0.01, 0.2), (0.15, 0.6)):
            eta = 0.01
            engine, _, _ = engines(vol, a, eta, rho)
            for side, strike in itertools.product((1, -1), STRIKES):
                opt = option(side, strike, days)
                opt.setPricingEngine(engine)
                w.writerow((days, vol, a, eta, rho, side, strike, format(opt.NPV(), ".17g")))


if __name__ == "__main__":
    main()
