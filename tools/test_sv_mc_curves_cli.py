#!/usr/bin/env python3
"""Dated rate and yield inputs across all four Monte Carlo executables."""
import csv
from pathlib import Path
import subprocess
import sys


def process(binary, tail, dated, check=True):
    market = ["P", 100, 100, "2024-12-31" if dated else 1, .04, .012, .035, 1.4, .05, .5, -.65]
    return subprocess.run([binary, *map(str, [*market, *tail])], text=True, capture_output=True, check=check)


def row(result):
    [value] = csv.DictReader(result.stdout.splitlines())
    return value


def main(heston_european, bates_european, heston_bermudan, bates_bermudan):
    fixtures = Path(__file__).resolve().parents[1] / "fixtures"
    rate = f"--curve={fixtures / 'sv_rate_path.csv'}"
    yield_ = f"--dividend-curve={fixtures / 'sv_yield_path.csv'}"
    asof = "--valuation-date=2024-01-01"
    curve_flags = [asof, rate, yield_, "--extrapolate", "--dividend-extrapolate"]
    for binary, jump, scheduled in [
        (heston_european, [], False), (bates_european, [.85, -.11, .20], False),
        (heston_bermudan, [], True), (bates_bermudan, [.85, -.11, .20], True)
    ]:
        controls = ["--train=4096", "--price=8192"] if scheduled else ["--paths=8192"]
        args = [*jump, *controls, "--steps=20", "--seed=19"]
        if scheduled:
            args += [.23, .50, .74, "--cash=.2:3", "--cash=.5:5", "--exercise-before-cash"]
        flat = process(binary, args, False)
        dated_flat = process(binary, [*args, asof], True)
        assert flat.stdout == dated_flat.stdout, binary
        curved = row(process(binary, [*args, *curve_flags], True))
        assert float(curved["price"]) > 0 and curved["price"] != row(flat)["price"]
        for bad in ([rate], [asof,rate], [asof,rate,rate,"--extrapolate"], [asof,"--extrapolate"],
                    [asof,"--curve="], [asof,yield_,"--extrapolate"]):
            assert process(binary, [*args,*bad], True, check=False).returncode != 0
        print(f"{Path(binary).name}: flat {float(row(flat)['price']):.8f}, curved {float(curved['price']):.8f}")


if __name__ == "__main__":
    main(*sys.argv[1:])
