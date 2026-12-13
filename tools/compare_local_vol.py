"""Independent log-grid PDE and optional QuantLib 1.41 comparison. Requires SciPy."""
import argparse
import csv
import math
import subprocess

import numpy as np
from scipy.linalg import solve_banded


T, R, Q, S = 270 / 365, .04, .055, 100.


def sigma(time, spot):
    return .23 + .035 * time - .065 * np.tanh(1.7 * np.log(spot / 100))


def scipy_price(side, early, strike, nx, nt):
    # Central log derivatives on a wide, uniform domain, with a direct
    # tridiagonal solve and projected fine Bermudan dates for early exercise.
    # This deliberately does not use qf-equity's drift-matching stencil,
    # variable theta, policy iteration, or spot/strike concentration.
    x = np.linspace(-2., 2., nx + 1)
    h = x[1] - x[0]
    spots = S * np.exp(x)
    payoff = np.maximum(side * (spots - strike), 0)
    value = payoff.copy()
    dt = T / nt
    new = value.copy()
    band = np.zeros((3, nx - 1))

    def boundaries(tau):
        b = np.maximum(side * (spots[[0, -1]] * math.exp(-Q*tau) - strike * math.exp(-R*tau)), 0)
        return np.maximum(b, payoff[[0, -1]]) if early else b

    tau = 0.
    # Two implicit half-steps smooth the payoff kink; then use CN.
    for i in range(nt + 1):
        step = dt / 2 if i < 2 else dt
        theta = 1. if i < 2 else .5
        v = sigma(T - (tau + step / 2), spots[1:-1]) ** 2
        mu = R - Q - v / 2
        low, up = (v / h**2 - mu / h) / 2, (v / h**2 + mu / h) / 2
        diag = low + up + R
        new[[0, -1]] = boundaries(tau + step)
        band[0, 1:] = -theta * step * up[:-1]
        band[1] = 1. + theta * step * diag
        band[2, :-1] = -theta * step * low[1:]
        rhs = value[1:-1] + (1-theta) * step * (low*value[:-2] - diag*value[1:-1] + up*value[2:])
        rhs[0] += theta*step*low[0]*new[0]
        rhs[-1] += theta*step*up[-1]*new[-1]
        new[1:-1] = solve_banded((1, 1), band, rhs, check_finite=False)
        if early:
            np.maximum(new, payoff, out=new)
        value, new = new, value
        tau += step
    return float(value[nx//2])


def quantlib_pricer():
    import QuantLib as ql
    today = ql.Date(5, 12, 2026)
    ql.Settings.instance().evaluationDate = today
    expiry = today + 270
    dc = ql.Actual365Fixed()
    cal = ql.NullCalendar()
    times = [0., T / 2, T]
    spots = S * np.exp(np.linspace(-2., 2., 801))
    vols = ql.Matrix(len(spots), len(times))
    for i, x in enumerate(spots):
        for j, t in enumerate(times):
            vols[i][j] = float(sigma(t, x))
    local = ql.FixedLocalVolSurface(today, times, spots.tolist(), vols, dc)
    rate = ql.YieldTermStructureHandle(ql.FlatForward(today, R, dc))
    div = ql.YieldTermStructureHandle(ql.FlatForward(today, Q, dc))
    base = ql.BlackVolTermStructureHandle(ql.BlackConstantVol(today, cal, .32, dc))
    process = ql.GeneralizedBlackScholesProcess(ql.QuoteHandle(ql.SimpleQuote(S)), div, rate, base,
                                               ql.LocalVolTermStructureHandle(local))
    engine = ql.FdBlackScholesVanillaEngine(process, 2200, 1101, 2, ql.FdmSchemeDesc.CrankNicolson(), True)

    def price(side, early, strike):
        exercise = ql.AmericanExercise(today, expiry) if early else ql.EuropeanExercise(expiry)
        option = ql.VanillaOption(ql.PlainVanillaPayoff(ql.Option.Call if side == 1 else ql.Option.Put, strike),
                                  exercise)
        option.setPricingEngine(engine)
        return option.NPV()
    print("QuantLib version:", ql.__version__)
    return price


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("executable", help="path to compiled local_vol_demo")
    parser.add_argument("--quantlib", action="store_true", help="also verify with QuantLib Python")
    args = parser.parse_args()
    ql_price = quantlib_pricer() if args.quantlib else None
    rows = list(csv.DictReader(subprocess.check_output([args.executable], text=True).splitlines()))
    assert len(rows) == 12
    scipy_gap = ql_gap = oracle_gap = 0.
    print("side american strike Fortran SciPy coarse SciPy fine" + (" QuantLib" if ql_price else ""))
    for row in rows:
        side, early, strike = (int(row[k]) for k in ("side", "american", "strike"))
        coarse = scipy_price(side, early, strike, 1100, 1400)
        fine = scipy_price(side, early, strike, 2200, 2800)
        actual = float(row["price"])
        cols = [side, early, strike, actual, coarse, fine]
        scipy_gap = max(scipy_gap, abs(actual - fine))
        oracle_gap = max(oracle_gap, abs(coarse - fine))
        if ql_price:
            ql_ref = ql_price(side, early, strike)
            cols.append(ql_ref)
            ql_gap = max(ql_gap, abs(actual - ql_ref))
        print(*cols)
    print(f"max errors/reference refinement: {scipy_gap:.6g}, {oracle_gap:.6g}")
    assert scipy_gap < .012 and oracle_gap < .004
    if ql_price:
        print(f"max QuantLib gap: {ql_gap:.6g}")
        assert ql_gap < .012


if __name__ == "__main__":
    main()
