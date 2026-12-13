#!/usr/bin/env python3
"""Test the Bates Bermudan executable against the two related CLI limits."""
import csv
import math
import subprocess
import sys


def output(binary, args):
    return subprocess.check_output([binary, *map(str, args)], text=True)


def rows(binary, args):
    return list(csv.DictReader(output(binary, args).splitlines()))


def main(bermudan, heston_bermudan, european):
    market = ["P", 100, 100, 1, .065, .005, .032, 1.4, .045, .55, -.72]
    fit = ["--train=8192", "--price=32768", "--steps=32", "--seed=50"]
    jumps = [.8, -.14, .23]
    decision = [.23, .5, .74]
    expected = output(heston_bermudan, [*market, *decision, *fit])
    assert expected == output(bermudan, [*market, 0, -.14, .23, *decision, *fit])
    assert expected == output(bermudan, [*market, 3, 0, 0, *decision, *fit])

    [eu] = rows(european, [*market, *jumps, "--paths=32768", "--steps=32", "--seed=50"])
    [no_early] = rows(bermudan, [*market, *jumps, *fit])
    for name in ["price", "standard_error", "ci95_lower", "ci95_upper"]:
        assert eu[name] == no_early[name]
    assert no_early["training_paths"] == "0"

    args = [*market, *jumps, *decision, *fit]
    [base, fine] = rows(bermudan, [*args, "--refine"])
    assert rows(bermudan, args) == [base]
    assert int(base["actual_heston_steps"]) >= 32
    assert int(fine["actual_heston_steps"]) >= 64
    assert .01 < float(base["early_exercise_fraction"]) < .95
    diff = float(fine["price"]) - float(base["price"])
    assert abs(float(fine["change_from_base"]) - diff) < 1e-12
    se = math.hypot(float(fine["standard_error"]), float(base["standard_error"]))
    assert abs(float(fine["conditional_change_se"]) - se) < 1e-12
    cash = ["--cash=.20:8", "--cash=.50:6"]
    pure_jump = ["C", 100, 100, .75, .04, 0, 0, 1, 0, .25, -.5, .9, math.log(.75), 0]
    optional = ["--train=8192", "--price=65536", "--seed=51", "--steps=16"]
    cash_args = [*pure_jump, .35, .50, *cash, *optional]
    [pre] = rows(bermudan, [*cash_args, "--exercise-before-cash"])
    [post] = rows(bermudan, cash_args)
    assert rows(bermudan, [*cash_args, "--exercise-after-cash"]) == [post]
    assert float(pre["price"]) - float(post["price"]) > .20
    assert pre["actual_heston_steps"] == "4"
    [cash_euro] = rows(bermudan, [*pure_jump, *cash, *optional])
    assert cash_euro["training_paths"] == "0" and cash_euro["actual_heston_steps"] == "3"
    assert rows(bermudan, [*args, "--cash=.20:0", "--exercise-before-cash"]) == [base]
    assert output(bermudan, [*market, 0, -.14, .23, *decision, *fit, *cash, "--exercise-before-cash"]) == output(
        heston_bermudan, [*market, *decision, *fit, *cash, "--exercise-before-cash"])
    print(f"Cash witness: before-drop call {float(pre['price']):.8f}, after-drop call {float(post['price']):.8f}")

    for bad in ([*market, .8, -.14], [*market,-.8,-.14,.23], [*market, *jumps, .7, .4],
                [*market, *jumps, 1], [*market, *jumps, "--steps=0"],
                [*market, *jumps, "--cash=.5:-1"], [*market, *jumps, "--cash=.5:"],
                [*market, *jumps, "--cash=1:1"]):
        result = subprocess.run([bermudan, *map(str, bad)], capture_output=True)
        assert result.returncode != 0, bad
    print(f"Bates Bermudan: price {float(base['price']):.8f}; SE {float(base['standard_error']):.8f}; "
          f"early-exercise fraction {float(base['early_exercise_fraction']):.4f}")


if __name__ == "__main__":
    main(*sys.argv[1:])
