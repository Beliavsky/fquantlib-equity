"""End-to-end check with a standard-library-only independent Black-Scholes oracle."""
import csv
from datetime import date
import io
import math
from pathlib import Path
import subprocess
import sys
import tempfile

EXE = Path(sys.argv[1]).resolve()
ROOT = Path(__file__).resolve().parents[1]


def close(a, b, tol=2e-10):
    assert abs(float(a) - float(b)) <= tol, (a, b)


def run(position, shocks, *extra):
    return subprocess.run(
        [str(EXE), str(position), str(shocks), "2027-01-01", "108", "0.04", "0.01", *map(str, extra)],
        check=False, capture_output=True, text=True,
    )


def bs(side, s, k, days, vol):
    t = days / 365
    w = vol * math.sqrt(t)
    d1 = (math.log(s / k) + (0.04 - 0.01) * t) / w + w / 2
    d2 = d1 - w
    n = lambda x: math.erfc(-x / math.sqrt(2)) / 2
    return side * (s * math.exp(-0.01 * t) * n(side*d1) - k * math.exp(-0.04 * t) * n(side*d2))


def rows(p):
    assert p.returncode == 0, p.stderr
    return {(x["scenario"], x["id"]): x for x in csv.DictReader(io.StringIO(p.stdout))}


with tempfile.TemporaryDirectory() as tmp:
    position, shocks, cash = (Path(tmp) / file for file in ("pos.csv", "shocks.csv", "cash.csv"))
    inputs = [("short", "C", -2, 100, 110, "2027-03-31", .24),
              ("long", "P", 3, 50, 101, "2027-08-20", .31)]
    position.write_bytes(("id,side,exercise,strike,expiry,volatility,quantity,multiplier\r\n" + "\r\n".join(
        f"{name},{side},E,{strike},{expiry},{vol},{qty},{mult}"
        for name, side, qty, mult, strike, expiry, vol in inputs)).encode())
    shocks.write_text("id,spot_pct,vol_points\nU,7,3\nD,-11,-4\n")
    result = rows(run(position, shocks))
    for tag, spot_pct, vol_points in [("BASE", 0, 0), ("U", 7, 3), ("D", -11, -4)]:
        total = 0
        for name, side, qty, mult, strike, expiry, vol in inputs:
            x = result[tag, name]
            days = (date.fromisoformat(expiry) - date(2027, 1, 1)).days
            side = 1 if side == "C" else -1
            p0 = bs(side, 108, strike, days, vol)
            p = bs(side, 108 * (1 + spot_pct / 100), strike, days, vol + vol_points / 100)
            close(x["base_unit_price"], p0)
            close(x["scenario_unit_price"], p)
            close(x["base_value"], qty * mult * p0)
            close(x["scenario_value"], qty * mult * p)
            close(x["pnl"], qty * mult * (p - p0))
            total += qty * mult * (p - p0)
        close(result[tag, "TOTAL"]["pnl"], total)
    shocks.write_text("id,spot_pct,vol_points\nbad,0,-40\n")
    p = run(position, shocks)
    assert p.returncode != 0 and not p.stdout and "scenario bad leg short" in p.stderr, p
    shocks.write_text("id,spot_pct,vol_points\nbase2,0,0\n")
    cash.write_text("ex_date,amount\n2027-03-31,1\n")
    p = run(position, shocks, cash)
    assert p.returncode != 0 and not p.stdout and "dividend on leg expiry" in p.stderr, p

fixture = ROOT / "fixtures"
example = rows(run(fixture / "scenario_positions.csv", fixture / "scenario_shocks.csv",
                   fixture / "scenario_dividends.csv", 240, 240))
for tag in ("BASE", "spot_down", "vol_up", "down_and_vol_up", "spot_up"):
    legs = [row for (key, name), row in example.items() if key == tag and name != "TOTAL"]
    total = example[tag, "TOTAL"]
    for column in ("base_value", "scenario_value", "pnl"):
        close(total[column], sum(float(row[column]) for row in legs))
assert float(example["down_and_vol_up", "TOTAL"]["pnl"]) != 0
print("Scenario CSV passed independent Black-Scholes and cash-book reconciliation checks.")
