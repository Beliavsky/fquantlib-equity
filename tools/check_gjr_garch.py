"""QuantLib 1.41 parity and independent daily-recursion Monte Carlo checks."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from scipy.special import ndtr


def native(exe, s, df, qdf, n, pars, strikes, sides):
    with tempfile.TemporaryDirectory() as folder:
        src = Path(folder) / "strip.txt"
        src.write_text(
            f"{len(strikes)} {n} {s:.17g} {df:.17g} {qdf:.17g}\n"
            + " ".join(map(str, pars)) + "\n"
            + "".join(f"{side} {k}\n" for side, k in zip(sides, strikes, strict=True)),
            encoding="ascii",
        )
        rows = list(csv.DictReader(subprocess.check_output([exe, str(src)], text=True).splitlines()))
    assert len(rows) == len(strikes)
    assert all(int(row["status"]) == 0 for row in rows), rows
    return np.array([float(row["price"]) for row in rows]), [row["violates_bounds"] == "T" for row in rows]


def upstream(spot, r, q, n, pars, strikes, sides):
    import QuantLib as ql

    today = ql.Date(15, 1, 2026)
    ql.Settings.instance().evaluationDate = today
    y = ql.Actual365Fixed()
    rf = ql.YieldTermStructureHandle(ql.FlatForward(today, r, y))
    div = ql.YieldTermStructureHandle(ql.FlatForward(today, q, y))
    s = ql.QuoteHandle(ql.SimpleQuote(spot))
    process = ql.GJRGARCHProcess(rf, div, s, *pars, 365.0)
    engine = ql.AnalyticGJRGARCHEngine(ql.GJRGARCHModel(process))
    vals = []
    for strike, side in zip(strikes, sides, strict=True):
        option = ql.VanillaOption(
            ql.PlainVanillaPayoff(ql.Option.Call if side == "C" else ql.Option.Put, strike),
            ql.EuropeanExercise(today + n),
        )
        option.setPricingEngine(engine)
        # QL uses df/qdf and reports values in dividend-reinvested numeraire.
        vals.append(option.NPV() * div.discount(today + n))
    return np.array(vals)


def simulate(s, df, qdf, n, pars, strikes, sides, pairs, seed):
    """Antithetic simulation of the discrete model, integrating the final shock."""
    rng = np.random.default_rng(seed)
    v0, omega, alpha, beta, gamma, lam = pars
    h = np.full((2, pairs), v0)
    x = np.full((2, pairs), math.log(s))
    carry = math.log(qdf / df) / n
    for _ in range(n - 1):
        z = rng.standard_normal(pairs)
        z = np.stack((z, -z))
        x += carry - 0.5 * h + np.sqrt(h) * z
        u = z - lam
        h = omega + (beta + (alpha + gamma * (u < 0)) * u * u) * h
    f = np.exp(x + carry)
    sig = np.sqrt(h)
    result = []
    for k, side in zip(strikes, sides, strict=True):
        d1 = (np.log(f / k) + h / 2) / sig
        d2 = d1 - sig
        if side == "C":
            values = f * ndtr(d1) - k * ndtr(d2)
        else:
            values = k * ndtr(-d2) - f * ndtr(-d1)
        paired = df * values.mean(axis=0)
        result.append((paired.mean(), paired.std(ddof=1) / math.sqrt(pairs)))
    return np.array(result)


def main():
    import QuantLib as ql

    exe = str(Path(sys.argv[1]).resolve())
    assert ql.__version__ == "1.41", ql.__version__
    maxerr = 0.
    count = 0
    strikes = [70., 85., 95., 100., 105., 115., 130.] * 2
    sides = ["C"] * 7 + ["P"] * 7
    for n in [2, 5, 21, 63, 180]:
        for r, q in [(0.05, 0.), (-0.02, 0.03), (0.05, 0.02)]:
            for pars in [(0.00013, 2e-6, 0.024, 0.93, 0.059, 0.1),
                         (0.00036, 9e-6, 0.08, 0.80, 0.12, -0.15),
                         (0.0004, 3e-6, 0.045, 0.85, -0.02, 0.2)]:
                df, qdf = math.exp(-r*n/365), math.exp(-q*n/365)
                prices, _ = native(exe, 100, df, qdf, n, pars, strikes, sides)
                ref = upstream(100, r, q, n, pars, strikes, sides)
                maxerr = max(maxerr, np.max(np.abs(prices-ref)))
                count += len(prices)
                np.testing.assert_allclose(prices, ref, rtol=0, atol=5e-8)
                np.testing.assert_allclose(prices[:7]-prices[7:],100*qdf-df*np.array(strikes[:7]),atol=1e-12)
    print(f"{count} QuantLib prices, max absolute difference {maxerr:.4g}", flush=True)
    print("case,steps,side,strike,edgeworth,mc,paired_se,edgeworth_minus_mc,violates_bounds", flush=True)
    for case, p in enumerate([(0.00016, 2e-6, .024, .93, .03, .1),
                             (0.00036, 9e-6, .08, .80, .12, -.15)]):
        for n in [5, 21, 63, 180]:
            df, qdf = math.exp(-.04*n/365), math.exp(-.015*n/365)
            k = [80., 90., 95., 100., 100., 105., 110., 120.]
            side = list("PPPPCCCC")
            prices, flags = native(exe, 100., df, qdf, n, p, k, side)
            mc = simulate(100., df, qdf, n, p, k, side, 2**18, 81307+n+case*101)
            for i, strike in enumerate(k):
                price, se = mc[i]
                print(f"{case},{n},{side[i]},{strike:g},{prices[i]:.8f},{price:.8f},"
                      f"{se:.8f},{prices[i]-price:.8f},{flags[i]}", flush=True)


if __name__ == "__main__":
    main()
