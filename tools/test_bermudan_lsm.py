#!/usr/bin/env python3
"""Compare the CLI to an independent NumPy path/policy/SE implementation."""

import csv
import subprocess
import sys

import numpy as np


def normal_panel(n, dates, domain, seed):
    # Unsigned multiply in NumPy; the Fortran uses 16-bit limbs instead.
    mask = np.uint64(0xFFFFFFFF)
    x = np.arange(n * dates, dtype=np.uint64)
    y = np.full_like(x, domain)
    key = seed
    for _ in range(10):
        p = np.uint64(0xD256D193) * x
        x, y = (p >> np.uint64(32)) ^ y ^ np.uint64(key), p & mask
        key = (key + 0x9E3779B9) & int(mask)
    if domain == 0 and seed == 0:
        assert (int(x[0]), int(y[0])) == (0xFF1DAE59, 0x6CD10DF2)
    u, v = ((a.astype(np.float64) + 0.5) / 2**32 for a in (x, y))
    return (np.sqrt(-2 * np.log(u)) * np.cos(2 * np.pi * v)).reshape(n, dates)


def policy_reference(side, spot, strike, expiry, rate, div, vol, exercise, nt, npv, seed):
    times = np.array([*exercise, expiry])
    dt = np.diff(times, prepend=0)
    discounts = np.exp(-rate * times)
    steps = np.exp(-rate * dt)
    sign = 1 if side == "C" else -1

    def paths(n, domain):
        increments = (rate - div - 0.5 * vol**2) * dt + vol * np.sqrt(dt) * normal_panel(n, len(dt), domain, seed)
        s = np.exp(np.log(spot) + np.cumsum(increments, axis=1))
        return s, np.maximum(sign * (s - strike), 0)

    x, exercise_value = paths(nt, 0)
    y = exercise_value[:, -1].copy()
    coeffs = []
    for j in range(len(times) - 2, -1, -1):
        y *= steps[j + 1]
        ind = exercise_value[:, j] > 0
        if ind.sum() < 3:
            coeff = np.zeros(3)
        else:
            z = x[ind, j] / strike
            coeff, _, rank, _ = np.linalg.lstsq(np.stack([np.ones_like(z), z, z**2], axis=1), y[ind], rcond=None)
            assert rank == 3
        coeffs.append(coeff)
        y[ind] = np.where(np.polynomial.polynomial.polyval(x[ind, j] / strike, coeff) < exercise_value[ind, j],
                          exercise_value[ind, j], y[ind])
    x, ex = paths(npv, 1)
    chosen = np.full(npv, len(times) - 1)
    for i, coeff in enumerate(reversed(coeffs)):
        take = ((chosen == len(times) - 1) & (ex[:, i] > 0) &
                (np.polynomial.polynomial.polyval(x[:, i] / strike, coeff) < ex[:, i]))
        chosen[take] = i
    values = discounts[chosen] * ex[np.arange(len(chosen)), chosen]
    return (values.mean(), values.std(ddof=1) / np.sqrt(npv), (chosen < len(times) - 1).mean(), (values > 0).sum())


def main(binary):
    cases = [
        ("P", 100, 100, 1, 0.05, 0, 0.2, [0.25, 0.5, 0.75], 4096, 16384, 0),
        ("C", 100, 100, 1, 0.03, 0.09, 0.2, [0.12, 0.41, 0.85], 5120, 20480, 42),
        ("P", 110, 100, 0.36, 0.08, 0.05, 0.21, [0.21], 4000, 12000, 2147483647),
        ("C", 117, 100, 0.75, -0.02, 0.14, 0.29, [], 4096, 16384, 44),
    ]
    for *market, dates, nt, npv, seed in cases:
        args = [*map(str, market), *map(str, dates), f"--train={nt}", f"--price={npv}", f"--seed={seed}"]
        out = subprocess.check_output([binary, *args], text=True)
        row = next(csv.DictReader(out.splitlines()))
        ref = policy_reference(*market, dates, nt, npv, seed)
        for key, val in zip(("price", "standard_error", "early_exercise_fraction", "positive_payoff_paths"), ref):
            got = float(row[key])
            assert abs(got - val) <= 2e-11, (market, key, got, val)
    for suffix in (["/"], ["0.9", "0.4"], ["1"], ["--price=1"], ["--seed=-1"], ["--train=/"]):
        bad = subprocess.run([binary, "P", "100", "100", "1", ".05", "0", ".2", *suffix], capture_output=True)
        assert bad.returncode != 0, suffix
    print("LSM: four NumPy path/policy/SE comparisons and six invalid CLI cases passed")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: test_bermudan_lsm.py path/to/bermudan_lsm")
    main(sys.argv[1])
