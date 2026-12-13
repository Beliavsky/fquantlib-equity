#!/usr/bin/env python3
"""Independent single-date Black–Scholes/normal-integral witnesses for LSM."""
import csv
import math
import subprocess
import sys

from scipy.integrate import quad
from scipy.special import ndtr


def exact(side, spot, strike, expiry, rate, div_yield, vol, when, cash, timing):
    """Price with at most one early decision, on the cash date."""
    discount = math.exp(-rate * (expiry - when))
    width = vol * math.sqrt(expiry - when)
    drift_ex = (rate - div_yield - 0.5 * vol**2) * when
    width_ex = vol * math.sqrt(when)
    sign = 1 if side == "C" else -1

    def before_jump(z):
        return spot * math.exp(drift_ex + width_ex * z)

    def to_normal(s):
        return (math.log(s / spot) - drift_ex) / width_ex

    def continuation(s):
        if s <= 0:
            return strike * discount if side == "P" else 0
        forward = s * math.exp((rate - div_yield) * (expiry - when))
        a = math.log(forward / strike) / width
        return discount * sign * (
            forward * ndtr(sign * (a + 0.5 * width)) - strike * ndtr(sign * (a - 0.5 * width))
        )

    def integrand(z):
        pre = before_jump(z)
        post = max(0.0, pre - cash)
        c = continuation(post)
        if timing is not None:
            c = max(c, sign * ((pre if timing else post) - strike))
        return c * math.exp(-0.5 * z * z) / math.sqrt(2 * math.pi)

    splits = sorted({-12, 12, *(z for s in (cash, strike, cash + strike) if s > 0
                                if -12 < (z := to_normal(s)) < 12)})
    return math.exp(-rate * when) * sum(
        quad(integrand, a, b, epsabs=1e-11, epsrel=1e-11, limit=200)[0]
        for a, b in zip(splits, splits[1:])
    )


def run(binary, market, when, cash, timing, seed):
    args = [*map(str, market), f"--cash={when}:{cash}", "--train=131072", "--price=524288", f"--seed={seed}"]
    if timing is not None:
        args.extend([str(when), "--exercise-before-cash" if timing else "--exercise-after-cash"])
    row = next(csv.DictReader(subprocess.check_output([binary, *args], text=True).splitlines()))
    return tuple(float(row[k]) for k in ("price", "standard_error", "early_exercise_fraction"))


def main(binary):
    cases = [
        (("C", 108.0, 100.0, 0.72, 0.04, 0.00, 0.25), 0.32, 7.0),
        (("C", 98.0, 100.0, 0.50, 0.02, 0.01, 0.22), 0.20, 4.0),
        (("P", 93.0, 100.0, 0.72, 0.07, 0.01, 0.25), 0.25, 8.0),
        (("P", 12.0, 13.0, 0.65, -0.02, 0.00, 0.33), 0.30, 10.0),
    ]
    print("side,spot,cash,timing,mc,integral,standard_error,exercise_fraction")
    for i, (market, when, cash) in enumerate(cases):
        refs = []
        for timing in (None, True, False):
            p, se, exercise = run(binary, market, when, cash, timing, 710 + i)
            ref = exact(*market, when, cash, timing)
            refs.append(ref)
            print(f"{market[0]},{market[1]},{cash},{timing},{p:.8f},{ref:.8f},{se:.8f},{exercise:.6f}")
            assert se > 0 and p - ref < 4 * se and ref - p < 4 * se + 0.05
            if timing is None:
                assert exercise == 0
        assert min(refs[1:]) >= refs[0] - 1e-10
        if market[0] == "C":
            assert refs[1] > refs[2] + 0.3
        else:
            assert refs[2] >= refs[1] - 1e-10

    for bad in ("--cash=:3", "--cash=.2:", "--cash=.1:3:4", "--cash=.2:-1", "--cash=.6:3", "--cash=.5:3"):
        o = subprocess.run([binary, "P", "100", "100", ".5", ".04", "0", ".2", bad], capture_output=True)
        assert o.returncode != 0, bad


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: test_bermudan_lsm_cash.py path/to/bermudan_lsm")
    main(sys.argv[1])
