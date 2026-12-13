#!/usr/bin/env python3
"""Check Bermudan multiple-expiry CSV, leg schedules, dates and European limit."""
import csv
import math
from pathlib import Path
import subprocess
import sys


def read(exe, args):
    output = subprocess.check_output([exe, *args], text=True)
    result = list(csv.DictReader(output.splitlines()))
    assert all(None not in row and None not in row.values() for row in result)
    return result


def main(bermudan, european):
    core = "100 .09 .01 0 1 0 .3 -.5".split()
    legs = ["--leg=P:100:.50:-1", "--leg=P:102:.75:1.25"]
    opts = ["--bates=.9:-.2876820724517809:0", "--paths=16384", "--seed=51"]
    args = [*core, *legs, *opts]
    new = read(bermudan, args)
    old = read(european, args)
    for n, o in zip(new, old):
        for key in o:
            assert n[key] == o[key], key
        assert n["training_paths"] == "0"
    a, b, total = read(bermudan, [*args, "--exercise=2:.40", "--exercise=1:.25", "--train=8192"])
    assert total["right"] == "TOTAL" and total["pricing_paths"] == "16384"
    assert float(a["early_fraction"]) > .03 and float(b["early_fraction"]) > .03
    assert abs(float(total["price"]) + float(a["price"]) - 1.25 * float(b["price"])) < 1e-12
    fixtures = Path(__file__).resolve().parents[1] / "fixtures"
    flags = ["--valuation-date=2024-01-01", f"--curve={fixtures/'sv_rate_path.csv'}",
             f"--dividend-curve={fixtures/'sv_yield_path.csv'}"]
    dated = [*core, "--leg=P:100:2024-12-30:1", "--leg=C:100:2024-07-01:-.5",
             "--exercise=2:2024-05-01", "--exercise=1:2024-10-01", *flags, *opts, "--train=4096"]
    assert len(read(bermudan, dated)) == 3
    cash_market = "120 .04 0 0 1 0 0 0".split()
    cash_legs = ["--leg=C:100:.50:1", "--leg=C:100:.75:1", "--paths=2048"]
    before = read(bermudan, [*cash_market, *cash_legs, "--cash=.50:8", "--cash=.60:6", "--expiry-before-cash"])
    after = read(bermudan, [*cash_market, *cash_legs, "--cash=.50:8", "--cash=.60:6"])
    assert after == read(bermudan, [*cash_market, *cash_legs, "--cash=.50:8", "--cash=.60:6", "--expiry-after-cash"])
    first_div_only = read(bermudan, [*cash_market, *cash_legs, "--cash=.50:8"])
    assert abs(float(before[0]["price"]) - float(after[0]["price"]) - 8 * math.exp(-.02)) < 1e-11
    assert before[1]["price"] == after[1]["price"] and first_div_only[0]["price"] == after[0]["price"]
    assert float(first_div_only[1]["price"]) > float(after[1]["price"])
    assert len(read(bermudan, [*dated, "--cash=2024-07-01:3", "--expiry-before-cash"])) == 3
    for bad in ("--exercise=3:.25", "--exercise=0:.25", "--exercise=1:.50", "--exercise=1:.51",
                "--exercise=1:", "--cash=.90:1"):
        fail = subprocess.run([bermudan, *args, bad], capture_output=True)
        assert fail.returncode != 0, bad
    print("Bermudan calendar CLI: separate schedules, European limit, ISO curves, coincident cash and invalid dates passed.")


if __name__ == "__main__":
    main(*sys.argv[1:])
