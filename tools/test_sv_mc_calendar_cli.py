#!/usr/bin/env python3
"""Smoke-check prices, covariance, ISO expiries and errors in the calendar CLI."""
import csv
import math
from pathlib import Path
import subprocess
import sys


def check(binary, args):
    output = subprocess.check_output([binary, *args], text=True)
    rows = list(csv.DictReader(output.splitlines()))
    assert all(None not in r and None not in r.values() for r in rows)
    return rows


def main(binary):
    market = "100 .03 .012 .0484 1 .0484 0 -.6".split()
    short, long, total = check(binary, [*market, "--leg=C:100:.25:-1", "--leg=C:100:.75:1",
                                       "--paths=65536", "--seed=54"])
    assert total["right"] == "TOTAL" and total["expiry"] == ""
    assert abs(float(total["price"]) + float(short["price"]) - float(long["price"])) < 1e-11
    naive = math.hypot(float(short["standard_error"]), float(long["standard_error"]))
    assert float(total["standard_error"]) < .85 * naive
    fixtures = Path(__file__).resolve().parents[1] / "fixtures"
    flags = ["--valuation-date=2024-01-01", f"--curve={fixtures/'sv_rate_path.csv'}",
             f"--dividend-curve={fixtures/'sv_yield_path.csv'}"]
    legs = ["--leg=P:100:2024-12-30:1", "--leg=C:100:2024-07-01:-.5"]
    short, long, bates = check(binary, [*market, *legs, *flags, "--bates=.9:-.14:.2", "--paths=8192"])
    assert short["expiry"] == "2024-12-30" and long["expiry"] == "2024-07-01"
    assert float(bates["standard_error"]) > 0
    for bad in (["--leg=C:100:.25"], ["--leg=C:100:.25:1:2"], ["--leg=C:100:2024-07-01:1"],
                ["--leg=C:100:.25:1", "--cash=.1:5"],
                ["--leg=C:100:2025-01-01:1", *flags]):
        failed = subprocess.run([binary, *market, *bad], capture_output=True)
        assert failed.returncode != 0, bad
    print("Calendar CLI: paired spread, mixed rights, ISO expiry ordering, curves, Bates and invalid-input checks passed.")


if __name__ == "__main__":
    main(sys.argv[1])
