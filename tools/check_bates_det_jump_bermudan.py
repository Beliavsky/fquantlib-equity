#!/usr/bin/env python3
"""Independent one-date oracle: Poisson sums, conditional Black, normal quadrature."""
import argparse
import csv
import io
from math import exp, expm1, factorial, log, pi, sqrt
import subprocess
import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr

S, R, Q, VOL, MU, SD = 100.0, 0.06, 0.06, 0.20, -0.12, 0.18
MARK = expm1(MU + SD**2 / 2)
FRONT = (4.0, 4.0, 0.3)
BACK = (0.2, 4.0, 1.5359212946980743)


def mass(t, p):
    init, speed, long_run = p
    return long_run * t + (init - long_run) * (-expm1(-speed * t)) / speed


def law(dt, a):
    n = np.arange(24)
    return (exp(-a) * np.array([a**k / factorial(k) for k in n]),
            (R - Q - VOL**2 / 2) * dt - a * MARK + n * MU,
            np.sqrt(VOL**2 * dt + n * SD**2))


def european(side, spot, strike, dt, transition):
    weight, center, std = transition
    fwd = spot * np.exp(center + std**2 / 2)
    d2 = (log(spot / strike) + center) / std
    return exp(-R * dt) * np.dot(
        weight, side * (fwd * ndtr(side * (d2 + std)) - strike * ndtr(side * d2)))


def prices(side, strike, profile):
    total, first = mass(1, profile), mass(0.5, profile)
    after = law(0.5, total - first)
    euro = european(side, S, strike, 1, law(1, total))
    extra = 0.0
    for p, u, v in zip(*law(0.5, first)):
        if p < 1e-18:
            break

        def improvement(z):
            spot = S * exp(u + v * z)
            continuation = european(side, spot, strike, 0.5, after)
            advantage = max(0.0, side * (spot - strike) - continuation)
            return advantage * exp(-z*z/2) / sqrt(2*pi)

        extra += p * quad(improvement, -11, 11, points=np.linspace(-10, 10, 81),
                          epsabs=2e-10, limit=512)[0]
    return euro, euro + exp(-R * 0.5) * extra


def mc(exe, side, strike, profile, exercise):
    init, speed, long_run = profile
    args = [exe, "C" if side == 1 else "P", str(S), str(strike), "1", str(R), str(Q),
            str(VOL**2), "1.3", str(VOL**2), "0", "-.65", str(init), str(MU), str(SD)]
    if exercise:
        args += ["0.5"]
    args += [f"--jump-intensity={speed}:{long_run}", "--train=65536", "--price=262144",
             "--stock-control", "--seed=42"]
    row = next(csv.DictReader(io.StringIO(subprocess.check_output(args, text=True))))
    return float(row["price"]), float(row["standard_error"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable")
    parser.add_argument("--csv")
    args = parser.parse_args()
    rows = []
    for side in [-1, 1]:
        for strike in [90, 100, 110]:
            left, right = (mc(args.executable, side, strike, p, False) for p in (FRONT, BACK))
            assert abs(left[0] - right[0]) < 1e-11 and abs(left[1] - right[1]) < 1e-11
            for profile_name, profile in [("front", FRONT), ("back", BACK)]:
                euro, berm = prices(side, strike, profile)
                estimate, se = mc(args.executable, side, strike, profile, True)
                assert berm >= euro
                # Conditional pricing noise plus a separate allowance for LSM policy error.
                assert abs(estimate-berm) <= 4*se + 0.025, (estimate, se, berm)
                assert abs(left[0]-euro) <= 4*left[1], (left, euro)
                rows.append(dict(side="call" if side == 1 else "put", strike=strike, profile=profile_name,
                                 midyear_mass=mass(.5,profile), total_mass=mass(1,profile),
                                 european=euro, bermudan=berm, exercise_premium=berm-euro,
                                 lsm_price=estimate, lsm_price_se=se,
                                 lsm_difference=estimate-berm,
                                 european_mc=left[0], european_mc_se=left[1]))
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    print(buf.getvalue(), end="")
    if args.csv:
        with open(args.csv, "w", newline="") as f:
            f.write(buf.getvalue())


if __name__ == "__main__":
    main()
