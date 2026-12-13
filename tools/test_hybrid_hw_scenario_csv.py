"""Run after building the CLI: python tools/test_hybrid_hw_scenario_csv.py csv_executable demo_executable"""
import csv
import io
import math
import time
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

EXE = str(Path(sys.argv[1]).resolve())
FIXTURE = Path(__file__).resolve().parents[1] / "fixtures" / "hybrid_scenario_csv"
NAMES = ["positions", "scenarios", "model", "exercise", "curves", "dividends"]


def invoke(paths, ok=True):
    result = subprocess.run([EXE, *map(str, paths)], text=True, capture_output=True, check=False)
    assert (result.returncode == 0) == ok, result.stderr
    if not result.stdout:
        return {}, result
    rows = list(csv.DictReader(io.StringIO(result.stdout)))
    assert all(None not in row and None not in row.values() for row in rows), result.stdout
    keys = {(row["scenario"], row["id"]): row for row in rows}
    assert len(keys) == len(rows), "duplicate scenario / position output"
    return keys, result


def numeric(row, field):
    return float(row[field])


def near(x, y, tol=6e-6):
    assert abs(x - y) <= tol, (x, y, tol)


def check_totals(rows):
    scenarios = {s for s, _ in rows}
    for scenario in scenarios:
        total = rows[scenario, "TOTAL"]
        if total["status"] != "ok" or not total["pnl"]:
            continue
        detail = [r for (s, leg), r in rows.items() if s == scenario and leg != "TOTAL"]
        assert all(r["status"] == "ok" for r in detail)
        near(sum(numeric(r, "position_value") for r in detail), numeric(total, "position_value"), 1e-10)
        near(sum(numeric(r, "pnl") for r in detail), numeric(total, "pnl"), 1e-10)


with tempfile.TemporaryDirectory(prefix="qf calendar ") as folder:
    path = Path(folder)
    files = [path / f"{name}.csv" for name in NAMES]
    for filename in files:
        shutil.copyfile(FIXTURE / filename.name, filename)

    rows, _ = invoke(files)
    assert len(rows) == 15 and all(r["status"] == "ok" for r in rows.values())
    check_totals(rows)
    demo = str(Path(sys.argv[2]).resolve())
    reference = subprocess.run([demo], text=True, capture_output=True, check=True).stdout.splitlines()[-4:]
    for scen, line in zip(["BASE","rate_up","yield_up","larger_cash"],reference):
        price, pnl, se, short, long = map(float,line.split()[-5:])
        near(numeric(rows[scen, "TOTAL"], "position_value"), price)
        near(numeric(rows[scen, "TOTAL"], "pnl"), pnl)
        near(numeric(rows[scen, "TOTAL"], "paired_pnl_se"), se)
        near(numeric(rows[scen, "short_call"], "pnl"), short)
        near(numeric(rows[scen, "long_call"], "pnl"), long)
    assert numeric(rows["larger_cash", "short_call"], "pnl") == 0
    assert numeric(rows["remove_cash", "short_call"], "pnl") == 0
    assert numeric(rows["remove_cash", "TOTAL"], "pnl") > 0

    # The old and extended headers yield identical rows when equity
    # shocks are zero. A combined shock equals directly rebasing S and v0.
    legacy_scenarios = files[1]
    files[1] = FIXTURE / "scenarios_equity.csv"
    extra, _ = invoke(files)
    assert all(extra[k] == row for k, row in rows.items())
    check_totals(extra)
    assert numeric(extra["spot_up", "TOTAL"], "paired_pnl_se") > 0
    assert numeric(extra["initial_vol_up", "TOTAL"], "paired_pnl_se") > 0
    files[1] = legacy_scenarios
    original_model = files[2].read_text()
    header, record = original_model.splitlines()
    data = record.split(",")
    data[1], data[4] = "105", "0.09"  # 100 * 1.05, (sqrt(0.0625) + 0.05)**2
    files[2].write_text(header + "\n" + ",".join(data) + "\n")
    rebased, _ = invoke(files)
    for leg in ("short_call", "long_call", "TOTAL"):
        near(numeric(extra["equity_joint", leg], "position_value"),
             numeric(rebased["BASE", leg], "position_value"), 2e-12)
    files[2].write_text(original_model)

    bad_equity = path / "bad equity.csv"
    bad_equity.write_text((FIXTURE / "scenarios_equity.csv").read_text() + "bad_vol,0,0,0,-26\n")
    files[1] = bad_equity
    partial, result = invoke(files, ok=False)
    assert partial["bad_vol", "TOTAL"]["status"] == "invalid", result.stderr
    assert all(partial[k] == row for k, row in extra.items())
    files[1] = legacy_scenarios

    # Greek mode must use the same baseline grid/policies as an ordinary
    # scenario table containing the eight explicit perturbations.
    greeks = path / "greek contrasts.csv"
    baseline = (FIXTURE / "scenarios_equity.csv").read_text()
    bumps = []
    for name, spot_axis in [("d", True), ("v", False)]:
        for direction, magnitude in [("dc", -1), ("uc", 1), ("df", -.5), ("uf", .5)]:
            spot, vol = (magnitude, 0) if spot_axis else (0, magnitude)
            bumps.append(f"{name}_{direction},0,0,{spot},{vol}")
    greeks.write_text(baseline + "\n".join(bumps) + "\n")
    files[1] = greeks
    contrast_rows, _ = invoke(files)
    files[1] = legacy_scenarios
    result = subprocess.run([EXE, *map(str, files), "--greeks=1,1"],
                            text=True, capture_output=True, check=True)
    metrics = {row["risk"]: row for row in csv.DictReader(io.StringIO(result.stdout))}
    assert set(metrics) == {"delta", "initial_vega"}
    for key, prefix in [("delta", "d"), ("initial_vega", "v")]:
        def value(suffix):
            return numeric(contrast_rows[f"{prefix}_{suffix}", "TOTAL"], "position_value")

        row = metrics[key]
        fine = value("uf") - value("df")
        coarse = .5 * (value("uc") - value("dc"))
        assert row["status"] == "ok" and numeric(row, "se") > 0
        assert numeric(row, "half_minus_full_se") > 0
        near(numeric(row, "estimate"), fine, 2e-12)
        near(numeric(row, "coarse_estimate"), coarse, 2e-12)
        near(numeric(row, "half_minus_full"), fine-coarse, 2e-12)

    invalid_risk = subprocess.run([EXE, *map(str, files[:3]), "--greeks=1,30"],
                                  text=True, capture_output=True, check=False)
    assert invalid_risk.returncode != 0
    risk_rows = {row["risk"]: row for row in csv.DictReader(io.StringIO(invalid_risk.stdout))}
    assert risk_rows["delta"]["status"] == "ok" and risk_rows["initial_vega"]["status"] == "invalid"
    assert not risk_rows["initial_vega"]["estimate"]

    # Benchmark-only skips Monte Carlo. A frozen-volatility Heston
    # reference is labeled differently from its exact constant-vol limit.
    bench_args = files[:3] + ["-", files[4], "-"]
    frozen, _ = invoke([*bench_args, "--bsm-hw=only"])
    assert frozen["BASE", "TOTAL"]["bsm_model"] == "frozen_initial_vol"
    model0 = files[2].read_text()
    header, record = model0.splitlines()
    m = record.split(",")
    m[7] = "0"  # vol-of-vol
    m[6] = m[4]  # theta = v0
    m[12] = "0"  # expiry-only
    files[2].write_text(header + "\n" + ",".join(m) + "\n")
    started = time.perf_counter()
    analytic, _ = invoke([*bench_args, "--bsm-hw=only"])
    only_seconds = time.perf_counter() - started
    started = time.perf_counter()
    compare, _ = invoke([*bench_args, "--bsm-hw=compare"])
    compare_seconds = time.perf_counter() - started
    for k, row in analytic.items():
        assert row["bsm_status"] == "ok" and row["bsm_model"] == "same_model"
        assert all(compare[k][key] == value for key, value in row.items())
        if k[1] != "TOTAL":
            near(numeric(compare[k], "mc_minus_bsm_unit_price"),
                 numeric(compare[k], "unit_price") - numeric(row, "bsm_unit_price"), 1e-13)
            assert abs(numeric(compare[k], "mc_minus_bsm_unit_price")) < .4
    assert "portfolio_se" not in analytic["BASE", "TOTAL"]

    # Independent integrated-variance benchmark: Simpson integration of
    # the combined equity/rate diffusion, then discounted Black.
    def black_hw_call(t, r_integral, q_integral):
        spot, vol, a, eta, rho = map(float, (m[1], math.sqrt(float(m[4])), m[9], m[10], m[11]))
        n = 2048
        def integrand(s):
            b = -math.expm1(-a*s)/a
            return vol*vol + (eta*b)**2 + 2*rho*vol*eta*b
        w = sum((1 if k in (0, n) else 4 if k % 2 else 2)
                * integrand(t*k/n) for k in range(n+1))*t/(3*n)
        f = spot*math.exp(r_integral-q_integral)
        d1 = math.log(f/100)/math.sqrt(w) + math.sqrt(w)/2
        cdf = lambda x: math.erfc(-x / math.sqrt(2))/2
        return math.exp(-r_integral)*(f*cdf(d1)-100*cdf(d1-math.sqrt(w)))

    for leg, t, rate, carry in [("short_call",1,.04,.02),("long_call",2,.095,.045)]:
        near(numeric(analytic["BASE",leg],"bsm_unit_price"),black_hw_call(t,rate,carry),2e-11)
        near(numeric(analytic["rate_up",leg],"bsm_unit_price"),black_hw_call(t,rate+.01*t,carry),2e-11)
    print(f"BSM-HW fixture timing: analytic only {only_seconds:.4f}s; comparison {compare_seconds:.4f}s.")

    # A short expiry before its cash payment remains eligible. Restoring
    # Bermudan dates gives explicit ineligibility rather than a fallback.
    with_cash, _ = invoke([*bench_args[:5], files[5], "--bsm-hw=only"],ok=False)
    assert with_cash["BASE", "short_call"]["bsm_status"] == "ok"
    assert with_cash["BASE", "long_call"]["bsm_status"] == "cash_dividend_not_analytic"
    assert with_cash["BASE", "TOTAL"]["bsm_status"] == "incomplete_portfolio"
    assert with_cash["remove_cash", "TOTAL"]["bsm_status"] == "ok"
    assert not with_cash["remove_cash", "TOTAL"]["bsm_pnl"]
    unavailable, _ = invoke([*files, "--bsm-hw=only"],ok=False)
    assert unavailable["BASE", "short_call"]["bsm_status"] == "early_exercise_not_analytic"
    files[2].write_text(model0)

    # CSV exported with Windows-style newlines and a UTF-8 BOM.
    raw = files[0].read_bytes()
    files[0].write_bytes(b"\xef\xbb\xbf" + raw.replace(b"\n", b"\r\n"))
    bom_rows, _ = invoke(files)
    assert rows == bom_rows
    files[0].write_bytes(raw)

    # Only the specified chart is replaced. A thin override that lacks
    # the final expiry fails without hiding the other scenarios' output.
    raw = files[4].read_text()
    near_date = raw.splitlines()[1].split(",")[2]
    files[4].write_text(raw + f"rate_up,rate,{near_date},0.94\n")
    partial, result = invoke(files, ok=False)
    assert partial["rate_up", "TOTAL"]["status"] == "beyond_curve_last_pillar", (partial, result.stderr)
    assert not partial["rate_up", "short_call"]["unit_price"]
    assert partial["yield_up", "TOTAL"] == rows["yield_up", "TOTAL"]
    assert partial["larger_cash", "TOTAL"] == rows["larger_cash", "TOTAL"]
    files[4].write_text(raw)

    # A short baseline makes comparisons unreportable, but complete
    # overrides still give absolute stressed values.
    last_date = raw.splitlines()[2].split(",")[2]
    keep = [line for line in raw.splitlines() if not line.startswith(f"BASE,rate,{last_date},")]
    keep.append(f"rate_up,rate,{last_date},0.90")
    files[4].write_text("\n".join(keep) + "\n")
    partial, _ = invoke(files, ok=False)
    assert partial["BASE", "TOTAL"]["status"] == "beyond_curve_last_pillar"
    assert partial["rate_up", "TOTAL"]["status"] == "ok"
    assert partial["rate_up", "TOTAL"]["position_value"] and not partial["rate_up", "TOTAL"]["pnl"]
    files[4].write_text(raw)

    # Each invalid input gets a contextual diagnostic, not partial data.
    for idx, add, diagnostic in [
        (1, "BASE,0,0\n", "duplicate or reserved scenario ID"),
        (2, "extra\n", "Wrong number of fields"),
        (3, "unknown,2027-02-03\n", "Unknown position ID"),
        (5, "unknown,2027-02-03,1\n", "Unknown scenario"),
    ]:
        data = files[idx].read_text()
        files[idx].write_text(data + add)
        invalid, result = invoke(files, ok=False)
        assert not invalid and diagnostic in result.stderr and f"{files[idx]}:" in result.stderr, result.stderr
        files[idx].write_text(data)
    bad, result = invoke(files[:3], ok=True)  # no exercise, no custom curves or cash
    assert all(r["status"] == "ok" for r in bad.values())
    assert numeric(bad["remove_cash", "TOTAL"], "pnl") == 0
    check_totals(bad)

print("Hybrid CSV: analytic pricing, demo parity, Greek contrasts, BOM/CRLF and status isolation passed.")
