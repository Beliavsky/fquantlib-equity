"""Synthetic demo regression and independent noisy weighted fit (SciPy, QuantLib 1.41)."""
import argparse
import csv
import io
import math
from pathlib import Path
import subprocess
import tempfile

import numpy as np
import QuantLib as ql
from scipy.optimize import least_squares

TRUTH = np.array([.032, 1.4, .045, .55, -.72])
NAMES = ("v0", "kappa", "theta", "sigma", "rho")
FIXTURE = Path("fixtures/heston_calibration_synthetic.txt")


def run(cmd, path):
    out = subprocess.check_output([*cmd, str(path)], text=True)
    return list(csv.DictReader(io.StringIO(out[out.index("start,status,"):])))


def fit_vector(row):
    return np.array([float(row[name]) for name in NAMES])


def make_noisy(cmd, directory):
    data = [list(map(float, line.split())) for line in FIXTURE.read_text().splitlines()]
    nfit, _, nstarts = map(int, data[0])
    ql_today = ql.Date(4, ql.December, 2026)
    ql.Settings.instance().evaluationDate = ql_today
    dc = ql.Actual365Fixed()
    engines = []
    i = 3 + nstarts
    cap = 0
    algo = ql.AnalyticHestonEngine
    integration = ql.AnalyticHestonEngine_Integration.gaussLaguerre(96)
    for _ in range(nfit):
        n, s, t, r, q = data[i]
        rate = ql.YieldTermStructureHandle(ql.FlatForward(ql_today, r, dc))
        div = ql.YieldTermStructureHandle(ql.FlatForward(ql_today, q, dc))
        expiry = ql_today + round(365*t)
        process = ql.HestonProcess(rate, div, ql.QuoteHandle(ql.SimpleQuote(s)), *TRUTH)
        model = ql.HestonModel(process)
        engine = algo(model, algo.AngledContour, integration)
        opts = []
        for _ in range(int(n)):
            i += 1
            cap += 1
            side, k, price, _ = data[i]
            price = max(price+.015*math.sin(1.28*cap), 0)
            weight = .35+.19*(cap % 7)
            data[i][2:] = price, weight
            opt = ql.VanillaOption(ql.PlainVanillaPayoff(int(side), k), ql.EuropeanExercise(expiry))
            opt.setPricingEngine(engine)
            opts.append((opt, price, weight, s))
        i += 1
        engines.append((model, opts))
    weight_scale = max(w for _, opts in engines for _, _, w, _ in opts)

    def objective(p):
        residual = []
        v0, kappa, theta, sigma, rho = p
        for model, opts in engines:
            # QuantLib model (not process) parameter ordering.
            model.setParams(ql.Array([theta, kappa, sigma, rho, v0]))
            residual.extend((opt.NPV()-price)/s*w/weight_scale for opt, price, w, s in opts)
        return residual

    native = run(cmd, dump_panel(data, directory))
    fits = [least_squares(objective, x, bounds=(data[1], data[2]), ftol=1e-12, gtol=1e-12, xtol=1e-12)
            for x in data[3:3+nstarts]]
    assert all(r.success for r in fits)
    assert len(native) == len(fits)
    check = []
    for row, fit in zip(native, fits):
        assert int(row["status"]) == 0 and int(row["rank"]) == 5, row
        ql_rmse = np.linalg.norm(fit.fun)/np.sqrt(len(fit.fun))
        assert abs(ql_rmse-float(row["train_rmse"])) < 1e-10, (ql_rmse, row)
        error = np.max(abs(fit.x-fit_vector(row)))
        assert error < 3e-5, (fit.x, row)
        check.append(error)
    return max(check), float(native[0]["train_rmse"])


def dump_panel(data, directory):
    # Already inside a temporary directory owned by the caller.
    path = Path(directory) / "noisy.txt"
    with path.open("w") as f:
        for i, row in enumerate(data):
            if i == 0:
                row = [int(v) for v in row]
            elif i >= 3+int(data[0][2]):
                row = [int(row[0]), *row[1:]]
            print(*row, file=f)
    return path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--executable")
    args = p.parse_args()
    cmd = [args.executable] if args.executable else ["fpm", "run", "--profile", "release", "--target", "heston_calibrate", "--"]
    rows = run(cmd, FIXTURE)
    assert len(rows) == 3
    for row in rows:
        assert int(row["status"]) == 0 and int(row["rank"]) == 5 and int(row["at_bound"]) == 0, row
        assert int(row["heldout_count"]) == 21
        assert max(abs(fit_vector(row)-TRUTH)) < 5e-6
        assert float(row["heldout_max_error"]) < 1e-7
    with tempfile.TemporaryDirectory() as path:
        error, rmse = make_noisy(cmd, path)
    max_holdout = max(float(r["heldout_max_error"]) for r in rows)
    print(f"Clean: 3 starts, 35 fitted quotes, 21 holdouts; max held-out error {max_holdout:.3g}")
    print(f"Noisy: all starts match SciPy/QuantLib; max parameter discrepancy {error:.3g}, normalized RMSE {rmse:.8g}")


if __name__ == "__main__":
    main()
