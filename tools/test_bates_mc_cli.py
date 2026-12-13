#!/usr/bin/env python3
"""Test Bates MC and the existing Heston executable against release fixtures."""
import csv
from pathlib import Path
import subprocess
import sys


def output(binary, args):
    return subprocess.check_output([binary, *map(str, args)], text=True)


def main(bates, heston):
    market = ["C", 100, 100, .8, .03, .015, .032, 1.4, .045, .55, -.72]
    opts = ["--paths=4096", "--steps=16", "--seed=7"]
    expected = output(heston, [*market, *opts])
    assert output(bates, [*market, 0, -.14, .23, *opts]) == expected
    assert output(bates, [*market, 7, 0, 0, *opts]) == expected
    for bad in ([*market, .8, -.14], [*market, -1, -.14, .23], [*market, 1, -.14, -.23],
                [*market, 1, -.14, .23, "--paths=1"], [*market, 1, -.14, .23, "--steps=0"],
                [*market, 1, -.14, .23, "--seed=-1"], [*market, 1, -.14, .23, "--cash=.4:1"]):
        failed = subprocess.run([bates, *map(str, bad)], capture_output=True)
        assert failed.returncode != 0, bad
    reference = Path(__file__).resolve().parent.parent / "fixtures" / "bates_quantlib_141.csv"
    with reference.open(newline="") as f:
        rows = list(csv.DictReader(f))
    keys = ["spot", "strike", "maturity", "rate", "yield", "v0", "kappa", "theta", "sigma", "rho",
            "lambda", "nu", "delta"]
    scenario = [row for row in rows if float(row["maturity"]) == 2.]
    calls = [row for row in scenario if row["side"] == "1"][::2]
    puts = [row for row in scenario if row["side"] == "-1"][::2]
    assert len(calls) == len(puts) == 6
    for i, row in enumerate([p if i % 2 else c for i, (c, p) in enumerate(zip(calls, puts))]):
        side = "C" if row["side"] == "1" else "P"
        args = [side, *(row[key] for key in keys), "--paths=131072", "--steps=48", f"--seed={42+i}"]
        [value] = csv.DictReader(output(bates, args).splitlines())
        price, se, spot, spot_se = [float(value[key]) for key in
                                    ["price", "standard_error", "normalized_spot_mean", "normalized_spot_se"]]
        ref = float(row["price"])
        assert se > 0 and abs(price - ref) < 4 * se, (price, ref, se)
        assert spot_se > 0 and abs(spot - 1) < 4 * spot_se, (spot, spot_se)
        print(f"{side} {i+1}: MC {price:.8f}, QuantLib {ref:.8f}, SE {se:.8f}, gap {abs(price-ref)/se:.3f} SE")


if __name__ == "__main__":
    main(*sys.argv[1:])
