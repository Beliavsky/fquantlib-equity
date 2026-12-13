"""Compare complete CLI runtime and coverage on a 297-contract synthetic book."""
import argparse
from collections import Counter
import csv
import io
import json
from pathlib import Path
from statistics import median
import subprocess
import tempfile
from time import perf_counter

ROOT = Path(__file__).resolve().parents[1]


def measure(exe, quotes, repeated=3):
    elapsed = {}
    results = {}
    args = [exe, quotes, "-", "320", "480", "--concentrated", "--bid-ask"]
    for mode in ["fd", "qdfp"]:
        seconds = []
        for _ in range(repeated):
            start = perf_counter()
            p = subprocess.run(args + [f"--engine={mode}"], check=True, capture_output=True, text=True, timeout=180)
            seconds.append(perf_counter() - start)
        elapsed[mode] = median(seconds)
        results[mode] = {r["id"]: r for r in csv.DictReader(io.StringIO(p.stdout))}
    a, b = (results[m] for m in ["fd", "qdfp"])
    assert set(a) == set(b) and len(a) == 297
    assert {r["iv_engine"] for r in b.values()} == {"qdfp"}
    check = lambda r, metric: r["status" if metric == "mid" else "iv_band_status"] == "ok"
    values = {}
    for metric in ["mid", "band"]:
        aa = {k for k, v in a.items() if check(v, metric)}
        bb = {k for k, v in b.items() if check(v, metric)}
        common = aa & bb
        cols = ["implied_vol"] if metric == "mid" else ["bid_iv", "ask_iv"]
        diffs = [100 * abs(float(a[k][col]) - float(b[k][col])) for k in common for col in cols]
        values[metric] = dict(fd_ok=len(aa), qdfp_ok=len(bb), common=len(common),
                              fd_only=len(aa-bb), qdfp_only=len(bb-aa),
                              median_abs_iv_difference_points=median(diffs),
                              max_abs_iv_difference_points=max(diffs))
        if metric == "band":
            values[metric]["disjoint_printed_bands"] = sum(
                max(float(a[k]["bid_iv"]), float(b[k]["bid_iv"]))
                > min(float(a[k]["ask_iv"]), float(b[k]["ask_iv"])) for k in common)
    price_errors = [abs(float(r["reprice_error"])) for r in b.values() if r["status"] == "ok"]
    return dict(panel="QuantLib 1.44 QdFp price targets with synthetic +/-0.01 quotes, floored at zero",
                rows=len(a), mesh=[320, 480], repetitions=repeated, median_elapsed_seconds=elapsed,
                speedup=elapsed["fd"]/elapsed["qdfp"], status={
                    x: dict(mid=Counter(r["status"] for r in table.values()),
                            band=Counter(r["iv_band_status"] for r in table.values()))
                    for x, table in results.items()},
                comparisons=values, qdfp_max_midpoint_reprice_error=max(price_errors))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("executable", type=Path)
    args = ap.parse_args()
    with tempfile.TemporaryDirectory() as d:
        quotes = Path(d) / "chain.csv"
        source = ROOT / "fixtures" / "american_ju_zhong_quantlib_144.csv"
        with source.open(newline="") as f, quotes.open("w", newline="") as out:
            w = csv.writer(out, lineterminator="\n")
            w.writerow("id,exercise,side,spot,strike,years,rate,dividend_yield,bid,ask,schedule".split(","))
            for i, row in enumerate(csv.DictReader(f), 1):
                p = max(0., float(row["qdfp"]))
                w.writerow((f"option-{i}", "A", "C" if row["side"] == "1" else "P",
                            row["spot"], row["strike"], int(row["days"])/365, row["rate"], row["yield"],
                            max(0., p-.01), p+.01, "-"))
        print(json.dumps(measure(args.executable.resolve(), quotes), indent=2))


if __name__ == "__main__":
    main()
