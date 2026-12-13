#!/usr/bin/env python3
"""Check the Bermudan CLI and a deterministic term-variance integral."""
import csv
import math
import subprocess
import sys


def run(binary, args):
    out = subprocess.check_output([binary, *map(str, args)], text=True)
    return [{k: float(v) for k, v in row.items()} for row in csv.DictReader(out.splitlines())]


def exact_one_decision(spot, strike, expiry, when, rate, yield_, v0, kappa, theta):
    def integrated(a, b):
        return theta * (b - a) + (v0 - theta) * math.exp(-kappa * a) * (-math.expm1(-kappa * (b - a))) / kappa

    iv0, iv1 = integrated(0, when), integrated(when, expiry)
    t1 = expiry - when

    def cdf(x):
        return 0.5 * math.erfc(-x / math.sqrt(2))

    def integrand(z):
        s = spot * math.exp((rate - yield_) * when - 0.5 * iv0 + math.sqrt(iv0) * z)
        f = s * math.exp((rate - yield_) * t1)
        d1 = (math.log(f / strike) + 0.5 * iv1) / math.sqrt(iv1)
        d2 = d1 - math.sqrt(iv1)
        continuation = math.exp(-rate * t1) * (strike * cdf(-d2) - f * cdf(-d1))
        return math.exp(-z * z / 2) / math.sqrt(2 * math.pi) * max(strike - s, continuation)

    # Composite Simpson integration; rerun finer to control quadrature error.
    def integrate(n):
        h = 24 / n
        odd = sum(integrand(-12 + i * h) for i in range(1, n, 2))
        even = sum(integrand(-12 + i * h) for i in range(2, n, 2))
        return math.exp(-rate * when) * h / 3 * (4 * odd + 2 * even + integrand(-12) + integrand(12))

    a, b = integrate(8192), integrate(16384)
    assert abs(a - b) < 1e-5
    return b


def main(binary):
    market = ["P", 100, 100, 1, .055, .005, .032, 1.4, .045, .55, -.72]
    args = [*market, .23, .5, .74, "--train=4096", "--price=8192", "--steps=32", "--seed=43"]
    a, b = run(binary, [*args, "--refine"])
    assert a["actual_heston_steps"] >= 32 and b["actual_heston_steps"] >= 64
    assert b["requested_steps"] == 2 * a["requested_steps"]
    assert abs(b["price"] - a["price"] - b["change_from_base"]) < 1e-12
    assert abs(math.hypot(b["standard_error"], a["standard_error"]) - b["conditional_change_se"]) < 1e-12
    assert run(binary, args) == [a]
    for bad in ([".7", ".3"], ["1"], ["--steps=0"], ["--price=1"], ["--seed=-1"], ["--train=/"]):
        proc = subprocess.run([binary, *map(str, [*market, *bad])], capture_output=True)
        assert proc.returncode != 0, bad

    spot, strike, t, e, r, q, v0, kap, th = (100, 103, .9, .42, .05, .01, .025, 2, .08)
    ref = exact_one_decision(spot, strike, t, e, r, q, v0, kap, th)
    [price] = run(binary, ["P", spot, strike, t, r, q, v0, kap, th, 0, -.72, e,
                           "--train=32768", "--price=131072", "--steps=24", "--seed=88"])
    assert price["reduced_rank_dates"] == 1
    assert abs(price["price"] - ref) < 4 * price["standard_error"] + .025
    print(f"Deterministic term variance: MC {price['price']:.8f}; independent integral {ref:.8f}; "
          f"SE {price['standard_error']:.8f}")
    cash_market = ["C", 107, 100, 1, .04, .015, .032, 1.4, .045, .55, -.72]
    inputs = [*cash_market, .23, .50, .74, "--train=8192", "--price=32768"]
    cash = ["--cash=.23:7", "--cash=.60:2"]
    pre, fine = run(binary, [*inputs, *cash, "--exercise-before-cash", "--refine"])
    [post] = run(binary, [*inputs, *cash, "--exercise-after-cash"])
    assert run(binary, [*inputs, *cash]) == [post]
    assert pre["price"] > post["price"] + .20
    assert abs(fine["price"] - pre["price"] - fine["change_from_base"]) < 1e-12
    assert run(binary, [*inputs, "--cash=.60:0", "--exercise-before-cash"]) == run(binary, inputs)
    [euro] = run(binary, [*cash_market, *cash, "--train=8192", "--price=32768"])
    assert euro["training_paths"] == 0 and euro["early_exercise_fraction"] == 0
    for bad in ("--cash=:2", "--cash=.2:", "--cash=.2:3:4", "--cash=.2:-1", "--cash=1:2"):
        proc = subprocess.run([binary, *map(str, [*cash_market, bad])], capture_output=True)
        assert proc.returncode != 0, bad
    print(f"Two-dividend example: pre {pre['price']:.8f}; post {post['price']:.8f}; expiry-only {euro['price']:.8f}")
    print("Refinement, zero-cash equality and eleven invalid CLI cases passed")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: test_heston_bermudan_cli.py path/to/heston_bermudan")
    main(sys.argv[1])
