"""End-to-end CSV tests for the compiled american_chain executable.

Usage: python tools/test_american_chain.py [--fpm-flag="-fcheck=all ..."]
       python tools/test_american_chain.py --exe path/to/american_chain
"""
import argparse
import csv
from datetime import date
import io
import math
from pathlib import Path
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[1]
FIXTURES = ROOT / "fixtures"
HEADER = "id,exercise,side,spot,strike,years,rate,dividend_yield,bid,ask,schedule\n"
SCHEDULE = "schedule,years,cash\n"


def compare_price(row, expected_vol, tolerance=1e-4):
    assert row["status"] == "ok", row
    assert abs(float(row["implied_vol"]) - expected_vol) < tolerance, row
    assert abs(float(row["reprice_error"])) < 1e-8, row
    assert float(row["vega"]) > 0, row
    assert int(row["evaluations"]) > 10, row
    assert float(row["vol_uncertainty"]) > 0, row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path)
    parser.add_argument("--fpm-flag")
    args = parser.parse_args()
    if args.exe:
        command = [str(args.exe.resolve())]
    else:
        command = ["fpm", "run", "american_chain"]
        if args.fpm_flag:
            command += ["--flag", args.fpm_flag]
        command += ["--"]

    def run(*params, fatal=None):
        got = subprocess.run(command + list(map(str, params)), cwd=ROOT,
                             check=False, text=True, capture_output=True, timeout=90)
        if fatal:
            assert got.returncode != 0 and fatal in got.stderr and not got.stdout, got
            return
        assert got.returncode == 0, got.stderr
        rows = list(csv.DictReader(io.StringIO(got.stdout)))
        assert all(None not in row and all(v is not None for v in row.values()) for row in rows), got.stdout
        return rows

    example, div = (FIXTURES / name for name in ("example_american_chain.csv", "example_cash_schedules.csv"))
    results = run(example, div)
    assert [row["line"] for row in results] == list(map(str, range(2, 10))), results
    for row, vol in zip(results[:4], (.22, .22, .22, .20)):
        compare_price(row, vol)
        assert abs(float(row["half_spread"])-.01) < 1e-12
        assert abs(float(row["vol_uncertainty"])*float(row["vega"])-.01) < 1e-12
    assert [r["status"] for r in results[4:7]] == ["flat_at_zero_vol_price", "bad_quote", "unknown_schedule"]
    assert all(not r["implied_vol"] for r in results[4:7]), results

    refined = run(example, div, "--refine")
    fine = run(example, div, 640, 960)
    assert len(results) == len(fine) == len(refined)
    for base_row, fine_row, new_row in zip(results, fine, refined):
        assert {k: new_row[k] for k in base_row} == base_row
        if base_row["status"] == "ok":
            assert new_row["grid_status"] == "compared"
            assert new_row["fine_status"] == fine_row["status"]
            assert new_row["fine_implied_vol"] == fine_row["implied_vol"]
            shift = float(fine_row["implied_vol"])-float(base_row["implied_vol"])
            assert abs(shift-float(new_row["grid_iv_shift"])) < 1e-15
            assert shift*float(new_row["grid_price_shift"]) < 0
            assert int(new_row["fine_evaluations"]) == int(fine_row["evaluations"])+1
        elif base_row["id"] == "at-intrinsic":
            assert new_row["grid_status"] == "both_ivs_unavailable"
            assert new_row["fine_status"] == base_row["status"]
            assert not new_row["grid_iv_shift"] and not new_row["grid_price_shift"]
        elif base_row["status"] in {"bad_quote", "unknown_schedule"}:
            assert not new_row["grid_status"] and not new_row["fine_status"]
    run(example, div, 2050, 480, "--refine", fatal="--refine requires")
    explicit = run(example, div, 128, 192, "--refine")
    assert explicit[0]["grid_status"] == "compared"

    quoted = run(example, div, "--bid-ask")
    assert len(quoted) == len(results)
    for old, row in zip(results, quoted):
        assert {k: row[k] for k in old} == old
        if row["id"] in {"cash-call", "cash-put", "cash-european", "no-cash"}:
            assert row["bid_status"] == row["ask_status"] == row["iv_band_status"] == "ok"
            bid, mid, ask = (float(row[k]) for k in ("bid_iv", "implied_vol", "ask_iv"))
            assert bid < mid < ask
            assert abs(ask-bid-float(row["iv_band_width"])) < 1e-15
        elif row["id"] == "at-intrinsic":
            assert row["bid_status"] == row["ask_status"] == "flat_at_zero_vol_price"
            assert row["iv_band_status"] == "both_ivs_unavailable"
            assert not row["bid_iv"] and not row["ask_iv"] and not row["iv_band_width"]
            assert int(row["bid_ask_evaluations"]) == 0  # locked, shares midpoint prices
        elif row["id"] == "at-intrinsic-bid":
            assert row["bid_status"] == "flat_at_zero_vol_price" and row["ask_status"] == "ok", row
            assert row["iv_band_status"] == "one_iv_available" and not row["iv_band_width"]
            assert not row["bid_iv"] and float(row["ask_iv"]) > 0
        else:
            assert not row["iv_band_status"] and not row["bid_ask_evaluations"]
    both = run(example, div, 128, 192, "--bid-ask", "--refine")
    assert both[0]["grid_status"] == "compared" and both[0]["iv_band_status"] == "ok"
    assert not both[5]["grid_status"] and not both[5]["bid_iv"]  # crossed quote
    base_small = run(example, div, 128, 192, "--refine")
    for base_row, both_row in zip(base_small, both):
        assert {k: both_row[k] for k in base_row} == base_row
    run(example, div, "--bid-ask", "--bid-ask", fatal="duplicate --bid-ask flag")
    clustered = run(example, div, "--concentrated", "--refine", "--bid-ask")
    assert len(clustered) == len(results)
    for base_row, row, vol in zip(results[:4], clustered[:4], (.22, .22, .22, .20)):
        compare_price(row, vol, tolerance=2e-4)
        assert row["implied_vol"] != base_row["implied_vol"]
        assert row["grid_status"] == "compared" and row["iv_band_status"] == "ok"
    assert clustered[-1]["iv_band_status"] == "one_iv_available"
    run(example, div, "--concentrated", "--concentrated", fatal="duplicate --concentrated flag")

    with tempfile.TemporaryDirectory() as directory:
        chain, dividends = (Path(directory) / name for name in ("test quotes.csv", "cash events.csv"))
        with (FIXTURES / "cash_quantlib_1_41.csv").open() as stream:
            case = next(r for r in csv.DictReader(stream) if r["n"] == "2" and
                        r["side"] == "1" and r["american"] == "1")
        price = float(case["price"])
        dividend_input = SCHEDULE + f"twice,{case['time1']},{case['cash1']}\n"
        dividend_input += "".join(f"unused{i},.1,1\n" for i in range(12))
        dividend_input += f"twice,{case['time2']},{case['cash2']}\nlate,1.25,3\n"
        dividends.write_bytes(("\ufeff" + dividend_input.replace("\n", "\r\n")).encode("utf-8"))
        market = ",".join(case[key] for key in ("spot", "strike", "t", "r", "q"))
        # Include a valid row with no terminating newline after overlong/malformed input.
        chain.write_bytes(("\ufeff" + HEADER + "\n" +
                           f"twocash,a,c,{market},{price-.005},{price+.005},twice\n" +
                           "late,A,C,100,100,1,0,0,8,9,late\n" +
                           "badexp,A,C,1e9999,100,1,0,0,8,9,-\n" +
                           "bare-exp,A,C,100,100,1,0,0,.e8,9,-\n" +
                           "missing,A,C,100,100,1,0,0,,9,-\n" +
                           "extra,A,C,100,100,1,0,0,8,9,-,extra\n" +
                           "x" * 4200 + "\n" +
                           "badexercise,X,C,100,100,1,0,0,8,9,-\n" +
                           "badside,A,K,100,100,1,0,0,8,9,-\n" +
                           "final,E,C,1d2,+100,1.,0,0,7.96,7.97,-").replace("\n", "\r\n").encode("utf-8"))
        results = run(chain, dividends, 480, 600)
        assert [r["line"] for r in results] == list(map(str, range(3, 13))), results
        assert [r["status"] for r in results] == [
            "ok", "schedule_at_or_after_expiry", "bad_market", "bad_quote", "bad_quote",
            "bad_csv", "bad_csv", "bad_exercise", "bad_side", "ok",
        ], results
        compare_price(results[0], float(case["vol"]), tolerance=3e-4)
        compare_price(results[-1], .20)
        assert run(chain, "-")[-1]["status"] == "ok"
        run(chain, dividends, 241, 300, fatal="SPACE_STEPS must be even")
        run(chain, dividends, 240, 0, fatal="grid size outside supported limits")
        dividends.write_text(SCHEDULE + "late,.2,3\nlate,.2,1\n", encoding="utf-8")
        run(chain, dividends, fatal=":3: ex-dates must strictly increase")
        dividends.write_text(SCHEDULE + "late,.2,-1\n", encoding="utf-8")
        run(chain, dividends, fatal=":2: invalid cash amount")
        chain.write_text("wrong header\n", encoding="utf-8")
        run(chain, "-", fatal="expected header")
    dated_checks(run)
    curve_checks(run)
    print("American chain CSV checks passed (example, QuantLib marks, date equivalence, and input errors).")


def dated_checks(run):
    dated_header = HEADER.replace(",years,", ",expiry,")
    dated_schedule_header = SCHEDULE.replace(",years,", ",ex_date,")
    asof = date(2024, 2, 28)
    flag = f"--valuation-date={asof}"
    options = [
        ("short", "2024-03-30", "8.0", "8.02"),
        ("long", "2025-02-28", "10.0", "10.02"),
    ]

    def fraction(text):
        return repr((date.fromisoformat(text)-asof).days/365)

    demo = run(FIXTURES / "example_dated_chain.csv", FIXTURES / "example_dated_cash.csv", flag)
    compare_price(demo[0], .20)
    compare_price(demo[1], .22)
    assert demo[2]["status"] == "dividend_on_expiry_date", demo
    assert not demo[2]["implied_vol"]

    with tempfile.TemporaryDirectory() as directory:
        chain, schedule, legacy, legacy_schedule = (
            Path(directory) / name for name in ("dated.csv", "div dates.csv", "years.csv", "div years.csv")
        )
        schedule.write_text(dated_schedule_header +
                            "shared,2024-02-20,99\nshared,2024-02-29,1\n" +
                            "shared,2024-05-11,3\nshared,2025-06-01,99\n" +
                            "valuation,2024-02-28,0\n", encoding="utf-8")
        legacy_schedule.write_text(SCHEDULE + f"short,{fraction('2024-02-29')},1\n"
                                   f"long,{fraction('2024-02-29')},1\nlong,{fraction('2024-05-11')},3\n",
                                   encoding="utf-8")
        chain.write_text(dated_header + "".join(f"{key},A,P,100,105,{expiry},.04,0,{bid},{ask},shared\n"
                                                for key, expiry, bid, ask in options) +
                         "valuation,A,P,100,105,2025-02-28,.04,0,8,9,valuation\n" +
                         "expiry,A,P,100,105,2024-02-29,.04,0,8,9,shared\n" +
                         "bad-date,A,P,100,105,2023-02-29,.04,0,8,9,shared\n" +
                         "past,A,P,100,105,2024-02-27,.04,0,8,9,-\n" +
                         "same-day,A,P,100,105,2024-02-28,.04,0,5,5,shared\n" +
                         "unknown,A,P,100,105,2025-02-28,.04,0,8,9,missing\n",
                         encoding="utf-8")
        legacy.write_text(HEADER + "".join(
            f"{key},A,P,100,105,{fraction(expiry)},.04,0,{bid},{ask},{key}\n"
            for key, expiry, bid, ask in options), encoding="utf-8")
        grid_and_flags = [160, 240, "--concentrated", "--bid-ask", "--refine"]
        dated = run(chain, schedule, *grid_and_flags, flag)
        dated_ref = run(legacy, legacy_schedule, *grid_and_flags)
        assert dated[:2] == dated_ref, (dated[:2], dated_ref)
        assert all(r["status"] == "ok" and r["grid_status"] == "compared" and r["iv_band_status"] == "ok"
                   for r in dated_ref), dated_ref
        assert [r["status"] for r in dated[2:]] == ["dividend_on_valuation_date",
               "dividend_on_expiry_date", "bad_expiry_date", "expiry_before_valuation",
               "expired", "unknown_schedule"], dated

        run(chain, "-", flag, "--valuation-date=2023-02-29", fatal="requires a valid YYYY-MM-DD")
        run(chain, "-", flag, flag, fatal="duplicate --valuation-date flag")
        run(legacy, "-", flag, fatal="expected header")
        run(chain, "-", "--valuation-date=", fatal="requires a valid YYYY-MM-DD")
        schedule.write_text(dated_schedule_header + "shared,2023-02-29,3\n", encoding="utf-8")
        run(chain, schedule, flag, fatal=":2: invalid ex-date")
        schedule.write_text(dated_schedule_header + "shared,2024-02-29,3\nshared,2024-02-29,4\n", encoding="utf-8")
        run(chain, schedule, flag, fatal=":3: ex-dates must strictly increase")
        no_div = run(chain, "-", flag)
        assert no_div[0]["status"] == "unknown_schedule"


def curve_checks(run):
    chain = FIXTURES / "example_american_curve_chain.csv"
    cash = FIXTURES / "example_american_curve_cash.csv"
    curve = FIXTURES / "american_curve_discounts.csv"
    asof = "--valuation-date=2024-02-28"
    flags = [asof, f"--curve={curve}", "--concentrated", "--bid-ask", "--refine"]
    compared = run(chain, cash, 320, 480, *flags)
    fine = run(chain, cash, 640, 960, *flags[:-1])
    assert len(compared) == len(fine) == 3
    for r, independently_refined, vol in zip(compared[:2], fine[:2], (.28, .23)):
        compare_price(r, vol, tolerance=.0002)
        assert r["grid_status"] == "compared" and r["fine_status"] == "ok"
        assert r["fine_implied_vol"] == independently_refined["implied_vol"]
        assert r["bid_status"] == r["ask_status"] == r["iv_band_status"] == "ok"
        assert float(r["bid_iv"]) < float(r["implied_vol"]) < float(r["ask_iv"])
        assert math.isclose(float(r["grid_iv_shift"]), float(r["fine_implied_vol"])-float(r["implied_vol"]), abs_tol=1e-15)
    assert compared[-1]["status"] == "beyond_curve_last_pillar"
    assert not compared[-1]["iv_band_status"] and not compared[-1]["grid_status"]
    extended = run(chain, cash, 320, 480, *flags, "--extrapolate")
    assert extended[:2] == compared[:2], "extrapolation changed in-range results"
    assert extended[-1]["status"] == "ok" and extended[-1]["iv_band_status"] == "ok", extended[-1]

    # Read the same quoted contract in both formats with an equivalent flat curve.
    with tempfile.TemporaryDirectory() as directory:
        flat, rows, legacy = (Path(directory) / name for name in ("flat discount.csv", "curve rows.csv", "rate rows.csv"))
        flat.write_text(f"date,discount\n2025-02-27,{math.exp(-.04):.17g}\n", encoding="utf-8")
        no_rate = HEADER.replace(",years,rate,", ",expiry,")
        old_header = HEADER.replace(",years,", ",expiry,")
        rows.write_text(no_rate + "test,A,P,100,105,2025-02-27,0,14.81,14.83,ACME\n", encoding="utf-8")
        legacy.write_text(old_header + "test,A,P,100,105,2025-02-27,.04,0,14.81,14.83,ACME\n", encoding="utf-8")
        compare_flags = [160, 240, asof, "--bid-ask", "--refine", "--concentrated"]
        new, old = (run(path, cash, *compare_flags, *extra)[0]
                    for path, extra in ((rows, [f"--curve={flat}"]), (legacy, [])))
        assert new["status"] == old["status"] == "ok", (new, old)
        for k in old:
            if k.endswith("evaluations"):
                continue  # minute floating-point differences can alter the final solver step
            if k in {"line", "id", "status"} or k.endswith("status") or not old[k]:
                assert new[k] == old[k], (k,new,old)
            else:
                assert math.isclose(float(new[k]), float(old[k]), rel_tol=1e-9, abs_tol=2e-10), (k,new,old)
        run(rows, cash, f"--curve={flat}", fatal="--curve requires --valuation-date")
        run(rows, cash, asof, "--extrapolate", fatal="--extrapolate requires --curve")
        run(rows, cash, asof, "--curve=", fatal="--curve requires a CSV file path")
        run(rows, cash, asof, f"--curve={flat}", f"--curve={flat}", fatal="duplicate --curve")
        run(legacy, cash, asof, f"--curve={flat}", fatal="expected header")
        flat.write_text("date,discount\n2025-02-27,.97\n2025-02-27,.96\n", encoding="utf-8")
        run(rows, cash, asof, f"--curve={flat}", fatal="pillar dates must strictly increase")


    # Staggered interest and yield knots, including cash on a shared knot.
    rows, cash, rates, yields = (FIXTURES / name for name in (
        "example_american_yield_curve_chain.csv", "example_american_yield_curve_cash.csv",
        "american_curve_discounts.csv", "american_yield_curve_factors.csv"))
    curve_arg = f"--curve={rates}"
    yield_arg = f"--dividend-curve={yields}"
    flags = (asof, curve_arg, yield_arg, "--concentrated")
    got = run(rows, cash, 320, 480, *flags, "--dividend-extrapolate", "--refine", "--bid-ask")
    fine = run(rows, cash, 640, 960, *flags, "--dividend-extrapolate")
    assert len(got) == len(fine) == 4
    for row, reference, vol in zip(got, fine, (.23, .28, .26, .32)):
        compare_price(row, vol, tolerance=4e-4)
        assert row["fine_implied_vol"] == reference["implied_vol"]
        assert row["bid_status"] == row["ask_status"] == row["iv_band_status"] == "ok", row
        assert float(row["bid_iv"]) < float(row["implied_vol"]) < float(row["ask_iv"])
    limited = run(rows, cash, 320, 480, *flags, "--extrapolate")
    assert [r["status"] for r in limited] == ["ok"]*3 + ["dividend_beyond_curve_last_pillar"]
    run(rows, cash, curve_arg, yield_arg, fatal="--dividend-curve requires --valuation-date")
    run(rows, cash, asof, "--dividend-extrapolate", fatal="--dividend-extrapolate requires --dividend-curve")
    run(rows, cash, asof, yield_arg, yield_arg, fatal="duplicate --dividend-curve")
    with tempfile.TemporaryDirectory() as directory:
        folder = Path(directory)
        short = folder / "short rates.csv"
        short.write_text("date,discount\n2025-02-27,0.96\n", encoding="utf-8")
        limited = run(rows, cash, 320, 480, asof, f"--curve={short}", yield_arg, "--dividend-extrapolate")
        assert [r["status"] for r in limited] == ["ok"]*3 + ["beyond_curve_last_pillar"]
        zero = folder / "zero yield.csv"
        a = folder / "yield only.csv"
        b = folder / "flat yield.csv"
        zero.write_text("date,discount\n2025-02-27,1\n", encoding="utf-8")
        header = HEADER.replace(",years,", ",expiry,")
        a.write_text(header.replace("dividend_yield,", "")+"test,A,P,100,105,2025-02-27,.04,14.81,14.83,-\n",
                     encoding="utf-8")
        b.write_text(header+"test,A,P,100,105,2025-02-27,.04,0,14.81,14.83,-\n", encoding="utf-8")
        settings = (asof, "--concentrated", "--refine", "--bid-ask")
        opts = run(a, "-", 160, 240, *settings, f"--dividend-curve={zero}")
        assert opts[0]["status"] == "ok" and opts == run(b, "-", 160, 240, *settings)
        run(b, "-", asof, f"--dividend-curve={zero}", fatal="expected header")


if __name__ == "__main__":
    main()
