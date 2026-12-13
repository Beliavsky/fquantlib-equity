"""Check parity diagnostics, safe curve export and downstream European IV."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
FIX = ROOT / "fixtures"
ARGS = ("--valuation-date=2024-02-28", "--spot=100")
HEAD = "expiry,exercise,strike,call_bid,call_ask,put_bid,put_ask\n"


def invoke(app, *args, fatal=None):
    run = subprocess.run(["fpm", "run", app, *sys.argv[1:], "--", *map(str, args)],
                         cwd=ROOT, text=True, capture_output=True, timeout=60)
    if fatal:
        assert run.returncode and fatal in run.stderr and not run.stdout, run
        return
    assert run.returncode == 0, run.stderr
    data = list(csv.DictReader(run.stdout.splitlines()))
    assert all(None not in r and None not in r.values() for r in data), run.stdout
    return data, run.stdout


def main():
    quotes = FIX / "example_parity_quotes.csv"
    rates = FIX / "example_discount_factors.csv"
    rows, _ = invoke("european_parity_chain", quotes, rates, *ARGS)
    assert len(rows) == 6
    with (FIX / "dividend_curve_quantlib_1_41.csv").open(newline="") as f:
        expected = {r["expiry"]: (float(r["discount"]), float(r["dividend_factor"])) for r in csv.DictReader(f)}
    worst = 0
    for r in rows:
        discount, factor = expected[r["expiry"]]
        forward = 100*factor/discount
        assert r["status"] == "ok" and r["pairs"] == "4" and float(r["pv_slack"]) == 0, r
        worst = max(worst, abs(float(r["forward"])-forward))
        assert abs(float(r["dividend_factor"])-factor) < 2e-14, r
    assert worst < 3e-12
    _, exported = invoke("european_parity_chain", quotes, rates, *ARGS, "--factors")
    with tempfile.TemporaryDirectory() as folder:
        y = Path(folder) / "fitted dividend factors.csv"
        y.write_text(exported)
        fitted, _ = invoke("european_curve_chain", FIX/"example_yield_curve_marks.csv", rates, ARGS[0],
                           f"--dividend-curve={y}")
        assert len(fitted) == 4
        assert all(r["status"] == "ok" and abs(float(r["volatility"])-.33) < 2e-13 for r in fitted), fitted
        p = Path(folder) / "bad_quotes.csv"
        flat = Path(folder) / "flat_rate.csv"
        flat.write_text("date,discount\n2025-02-28,1\n")
        row1 = "2025-02-28,E,100,12,14,9,11\n"
        row2 = "2025-02-28,E,105,7,9,11,13\n"
        p.write_text(HEAD+row1+row2)
        result, _ = invoke("european_parity_chain", p, flat, *ARGS)
        assert float(result[0]["forward"]) == 102 and result[0]["status"] == "ok"
        p.write_text(HEAD+row1+row2.replace("11,13", "16,18"))
        result, _ = invoke("european_parity_chain", p, flat, *ARGS)
        assert result[0]["status"] == "no_parity_overlap" and not result[0]["forward"]
        assert float(result[0]["pv_slack"]) == 1.5
        assert float(result[0]["lower_strike"]) == 100 and float(result[0]["upper_strike"]) == 105
        invoke("european_parity_chain", p, flat, *ARGS, "--factors", fatal="no_parity_overlap")
        p.write_text(HEAD+row1.replace(",E,", ",A,"))
        invoke("european_parity_chain", p, flat, *ARGS, fatal="only European exercise")
        p.write_text(HEAD+row1+row1)
        invoke("european_parity_chain", p, flat, *ARGS, fatal="strikes must strictly increase")
        p.write_text(HEAD+row1.replace("2025-02-28", "2025-03-01"))
        invoke("european_parity_chain", p, flat, *ARGS, "--factors", fatal="beyond_curve_last_pillar")
        result, _ = invoke("european_parity_chain", p, flat, *ARGS, "--extrapolate")
        assert result[0]["status"] == "ok"
    print(f"Parity CLI: six nonflat forwards, max error {worst:.3g}; curve export and IV round trip passed.")


if __name__ == "__main__":
    main()
