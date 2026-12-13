"""CLI checks; optional arguments are passed to fpm run (e.g. --flag=...)."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
FIX = ROOT / "fixtures"
ASOF = "--valuation-date=2024-02-28"
CURVE = "date,discount\n"
HEADER = "id,side,spot,strike,expiry,dividend_yield,price\n"


def run(*args, fatal=None):
    command = ["fpm", "run", "european_curve_chain", *sys.argv[1:], "--", *map(str, args)]
    result = subprocess.run(command, cwd=ROOT, text=True, capture_output=True, timeout=90)
    if fatal:
        assert result.returncode != 0 and fatal in result.stderr and not result.stdout, result
        return
    assert result.returncode == 0, result.stderr
    rows = list(csv.DictReader(result.stdout.splitlines()))
    assert all(None not in r and None not in r.values() for r in rows), result.stdout
    return rows


def main():
    marks, vols, discounts = (FIX / name for name in
                              ("example_curve_marks.csv", "example_curve_vols.csv", "example_discount_factors.csv"))
    prices = run(vols, discounts, ASOF, "--price", "--extrapolate")
    fits = run(marks, discounts, "--extrapolate", ASOF)
    assert len(prices) == len(fits) == 4
    with marks.open() as f:
        quotes = list(csv.DictReader(f))
    with vols.open() as f:
        vol_inputs = list(csv.DictReader(f))
    for p, i, q, v in zip(prices, fits, quotes, vol_inputs):
        assert p["status"] == i["status"] == "ok"
        assert p["discount"] == i["discount"] and p["years"] == i["years"]
        assert abs(float(p["model_price"])-float(q["price"])) < 1e-11
        assert abs(float(i["volatility"])-float(v["volatility"])) < 1e-11
        assert abs(float(i["price_error"])) < 1e-11 and not p["price_error"]
    assert float(prices[0]["discount"]) > 1
    no_extrap = run(marks, discounts, ASOF)
    assert no_extrap[-1]["status"] == "beyond_curve_last_pillar" and not no_extrap[-1]["volatility"]

    with tempfile.TemporaryDirectory() as folder:
        c = Path(folder) / "discount inputs.csv"
        a = Path(folder) / "chain inputs.csv"
        c.write_text(CURVE + "2025-02-28,.96\n", encoding="utf-8")
        a.write_text(HEADER + "past,C,100,100,2024-02-27,0,0\n" +
                     "today,P,100,105,2024-02-28,0,5\n" +
                     "invalid,C,100,100,2023-02-29,0,1\n" +
                     "unusable,P,100,100,2025-02-28,0,105\n" +
                     "badval,P,100,100,2025-02-28,0,1e999\n" +
                     "junk," + "x"*4200 + "\n" +
                     "fine,C,100,100,2025-02-28,0,8", encoding="utf-8")
        got = run(a, c, ASOF)
        assert [r["status"] for r in got] == [
            "before_curve_valuation", "expired", "bad_expiry_date", "outside_bounds", "bad_number", "bad_csv", "ok"
        ], got
        assert float(got[1]["model_price"]) == 5 and not got[1]["volatility"]
        assert float(got[-1]["discount"]) == .96
        c.write_text(CURVE + "2025-02-28,.96\n2025-02-28,.95\n", encoding="utf-8")
        run(a, c, ASOF, fatal=":3: pillar dates must strictly increase")
        c.write_text(CURVE + "2024-02-28,.99\n2025-02-28,.96\n", encoding="utf-8")
        run(a, c, ASOF, fatal="valuation discount must equal 1")
        c.write_text(CURVE + "2024-02-28,1\n", encoding="utf-8")
        run(a, c, ASOF, fatal="requires at least one future pillar")
        c.write_text(CURVE + "2025-02-28,0\n", encoding="utf-8")
        run(a, c, ASOF, fatal="invalid discount factor")
        run(a, c, "--valuation-date=2023-02-29", fatal="requires a valid YYYY-MM-DD")
    div = f"--dividend-curve={FIX / 'example_dividend_factors.csv'}"
    marks = FIX / "example_yield_curve_marks.csv"
    vols = FIX / "example_yield_curve_vols.csv"
    prices = run(vols, discounts, ASOF, "--price", div, "--dividend-extrapolate")
    fits = run(marks, discounts, ASOF, div, "--dividend-extrapolate")
    with marks.open() as f:
        quotes = list(csv.DictReader(f))
    assert len(prices) == len(fits) == len(quotes) == 4
    for p, i, q in zip(prices, fits, quotes):
        assert p["status"] == i["status"] == "ok"
        assert p["id"] == i["id"] == q["id"]
        assert abs(float(p["model_price"])-float(q["price"])) < 1e-11
        assert abs(float(i["volatility"])-.33) < 1e-11
    no_div_extrap = run(marks, discounts, ASOF, "--extrapolate", div)
    assert [r["status"] for r in no_div_extrap] == ["ok"]*2 + ["dividend_beyond_curve_last_pillar"]*2
    with tempfile.TemporaryDirectory() as folder:
        c = Path(folder) / "short_rates.csv"
        c.write_text(CURVE + "2025-02-28,.96\n", encoding="utf-8")
        no_rate_extrap = run(marks, c, ASOF, div, "--dividend-extrapolate")
        assert [r["status"] for r in no_rate_extrap] == ["ok"]*2 + ["beyond_curve_last_pillar"]*2
    run(marks, discounts, ASOF, "--dividend-extrapolate", fatal="requires --dividend-curve")
    run(marks, discounts, ASOF, div, div, fatal="duplicate --dividend-curve flag")
    run(FIX / "example_curve_marks.csv", discounts, ASOF, div,
        fatal="expected header id,side,spot,strike,expiry,price")
    print("European curve CLI: pricing, IV, extrapolation, and input validation passed.")


if __name__ == "__main__":
    main()
