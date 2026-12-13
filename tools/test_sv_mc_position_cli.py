#!/usr/bin/env python3
"""Check signed quantities and status/diagnostic columns in the strip CLI."""
import csv
import subprocess
import sys


def rows(binary, args):
    output = subprocess.check_output([binary, *args], text=True)
    result = list(csv.DictReader(output.splitlines()))
    assert all(None not in row and None not in row.values() for row in result), output
    return result


def main(binary):
    market = "100 .5 .03 .012 .0484 1 .0484 0 0".split()
    calls = ["--contract=C:100:1", "--contract=C:101:-1", "--price=131072", "--seed=49"]
    first, second, total = rows(binary, [*market, *calls])
    assert [x["side"] for x in (first, second, total)] == ["C", "C", "TOTAL"]
    assert [float(first["quantity"]), float(second["quantity"])] == [1, -1]
    assert total["status"] == "ok" and total["pricing_paths"] == "131072"
    assert total["quantity"] == "" and total["strike"] == ""
    assert abs(float(total["price"]) - float(first["price"]) + float(second["price"])) < 1e-11
    se = float(total["standard_error"])
    assert .00125 < se < .00145
    [_, _, invalid] = rows(binary, [*market, "--contract=C:100:1", "--contract=C:-1:-1", "--price=8192"])
    assert invalid["status"] == "invalid" and invalid["price"] == ""
    [_, _, controlled] = rows(binary, [*market, "--contract=C:100", "--contract=P:100:-1",
                                       "--stock-control", "--price=8192", "--train=4096"])
    assert abs(float(controlled["stock_beta"]) - 1) < 1e-12
    assert float(controlled["standard_error"]) < 1e-12
    [short, total] = rows(binary, [*market, "--contract=C:100:-.5", "--price=8192"])
    assert float(total["ci95_upper"]) < 0 and float(total["ci95_lower"]) <= float(total["ci95_upper"])
    assert abs(float(total["price"]) + .5 * float(short["price"])) < 1e-12
    plain = rows(binary, [*market, "--contract=C:100", "--contract=P:101", "--price=8192"])
    assert len(plain) == 2 and all("quantity" not in row for row in plain)
    print("Weighted CSV: signed legs, paired error, parity control, negative interval, invalid total, legacy output.")


if __name__ == "__main__":
    main(sys.argv[1])
