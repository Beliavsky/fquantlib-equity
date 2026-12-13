"""End-to-end fixed-point engine routing and IV band tests."""
import argparse
import csv
import io
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
FILES = ROOT / "fixtures"


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--exe", type=Path)
    exe = cli.parse_args().exe
    command = [str(exe.resolve())] if exe else ["fpm", "run", "american_chain", "--"]

    def run(chain, div, *args, error=None):
        got = subprocess.run(command + [str(chain), str(div), *args], cwd=ROOT,
                             capture_output=True, text=True, timeout=90)
        if error:
            assert got.returncode and error in got.stderr and not got.stdout, got
            return
        assert got.returncode == 0, got.stderr
        rows = list(csv.DictReader(io.StringIO(got.stdout)))
        assert rows and all(None not in row and None not in row.values() for row in rows), got.stdout
        return got.stdout, {row["id"]: row for row in rows}

    chain, div = FILES / "american_chain_qdfp.csv", FILES / "example_cash_schedules.csv"
    fixed = "--engine=qdfp"
    default, fd = run(chain, div, "--bid-ask")
    explicit, _ = run(chain, div, "--bid-ask", "--engine=fd")
    assert explicit == default, "Explicit FD should not change the default schema or output."
    _, od = run(chain, div, "--bid-ask", fixed)
    for name, reason in [("signed-carry", "signed_carry"), ("active-cash", "cash_schedule"),
                         ("european", "european")]:
        row = od[name]
        assert row["iv_engine"] == "fd" and row["iv_engine_reason"] == reason, row
        assert {k: row[k] for k in fd[name]} == fd[name], row
        assert not row["iv_num_lo"]
    assert {k: od["crossed"][k] for k in fd["crossed"]} == fd["crossed"]
    assert not od["crossed"]["iv_engine"]
    atm = od["zero-rate-atm"]
    assert atm["status"] == atm["iv_band_status"] == "ok" and atm["iv_engine"] == "qdfp", atm
    assert atm["iv_num_band_status"] == "separated", atm
    for label, target in (("bid_", .19), ("ask_", .21)):
        assert float(atm[label + "iv_num_lo"]) <= target <= float(atm[label + "iv_num_hi"]), atm
        assert abs(float(atm[label + "iv"]) - target) <= .00025, atm
    intr = od["intrinsic-bid"]
    assert intr["bid_status"] == "flat_at_zero_vol_price" and not intr["bid_iv"], intr
    assert intr["iv_band_status"] == "one_iv_available" and abs(float(intr["ask_iv"]) - .20) < .00025, intr
    put = od["early-exercise-put"]
    assert put["status"] == "ok" and abs(float(put["implied_vol"]) - .20) < .00025, put
    assert float(put["bid_iv"]) < .2 < float(put["ask_iv"]), put
    locked = od["locked-atm"]
    assert locked["iv_num_band_status"] == "locked" and int(locked["bid_ask_evaluations"]) == 0, locked
    assert float(locked["iv_band_width"]) == 0 and locked["bid_iv"] == locked["ask_iv"], locked
    floor = od["unresolved-floor"]
    assert floor["iv_engine"] == "qdfp" and floor["status"] == "ill_conditioned" and not floor["implied_vol"], floor
    _, plain = run(chain, div, fixed)
    assert {k: atm[k] for k in plain["zero-rate-atm"]} == plain["zero-rate-atm"], plain
    _, refined = run(chain, div,  "96", "128", fixed, "--refine")
    assert refined["zero-rate-atm"]["iv_engine_reason"] == "grid_refinement", refined["zero-rate-atm"]
    run(chain, div, fixed, fixed, error="duplicate --engine flag")
    run(chain, div, "--engine=other", error="--engine must be fd or qdfp")

    with tempfile.TemporaryDirectory() as d:
        path = Path(d)
        dated, cash = path / "dated.csv", path / "dates.csv"
        dated.write_text("id,exercise,side,spot,strike,expiry,rate,dividend_yield,bid,ask,schedule\n"
                         "too-soon,A,C,100,100,2026-07-02,0,0,3,4,zero\n"
                         "late-only,A,C,100,100,2026-10-02,0,0,3.8,4.2,late\n",
                         encoding="utf-8")
        cash.write_text("schedule,ex_date,cash\nzero,2026-07-02,0\nlate,2026-10-03,1\n",
                        encoding="utf-8")
        _, dy = run(dated, cash, "--valuation-date=2026-07-02", fixed)
        assert dy["too-soon"]["status"] == "dividend_on_valuation_date", dy["too-soon"]
        assert dy["late-only"]["iv_engine"] == "qdfp", dy["late-only"]
        _, daily = run(dated, cash, "--valuation-date=2026-07-02", fixed, "--daily-exercise")
        assert daily["late-only"]["iv_engine_reason"] == "calendar", daily["late-only"]
    print("Chain QdFp: analytic bid/ask, American put, intrinsic, locked and rejected books, dates and unchanged FD routes passed.")


if __name__ == "__main__":
    main()
