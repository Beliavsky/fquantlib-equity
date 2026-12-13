#!/usr/bin/env python3
"""Benchmark shared vs sequential scalar calls at equal seeds and sample sizes."""
import argparse
import csv
from pathlib import Path
from statistics import median
import subprocess
import tempfile
import sys
from time import perf_counter, sleep


def run(binary, args):
    command = [binary, *map(str, args)]
    rss = None
    start = perf_counter()
    if sys.platform.startswith("linux"):
        with tempfile.TemporaryFile() as stdout_file:
            with subprocess.Popen(command, stdout=stdout_file) as proc:
                rss = 0
                status_file = Path(f"/proc/{proc.pid}/status")
                while proc.poll() is None:
                    try:
                        fields = status_file.read_text()
                    except (FileNotFoundError, ProcessLookupError):
                        break
                    for line in fields.splitlines():
                        if line.startswith("VmHWM:"):
                            rss = max(rss, int(line.split()[1]))
                            break
                    sleep(.003)
                if proc.wait() != 0:
                    raise subprocess.CalledProcessError(proc.returncode, command)
            stdout_file.seek(0)
            stdout = stdout_file.read().decode("utf-8")
    else:
        stdout = subprocess.check_output(command, text=True)
    elapsed = perf_counter() - start
    return list(csv.DictReader(stdout.splitlines())), elapsed, rss


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("strip", type=Path)
    parser.add_argument("heston", type=Path)
    parser.add_argument("bates", type=Path)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    market = [100, 1, .05, .06, .035, 1.4, .05, .5, -.65]
    dates = [.23, .50, .74]
    controls = ["--train=4096", "--price=8192", "--steps=64", "--seed=21", "--stock-control"]
    keys = ["price", "standard_error", "ci95_lower", "ci95_upper", "early_exercise_fraction",
            "training_paths", "pricing_paths", "positive_payoffs", "sparse_dates", "reduced_rank_dates",
            "actual_heston_steps", "raw_price", "raw_standard_error", "stock_beta", "stock_control_used"]
    print("model,contracts,scalar_seconds,strip_seconds,speedup,scalar_peak_kib,strip_peak_kib", flush=True)
    for label, scalar, jump in [("Heston", args.heston, []), ("Bates", args.bates, [.85, -.11, .20])]:
        opt_jump = ["--bates=" + ":".join(map(str, jump))] if jump else []
        for n in [20, 50]:
            contracts = [(right, 80 + 40 * i / (n // 2 - 1)) for i in range(n // 2) for right in ["C", "P"]]
            seq, batch, seq_rss, batch_rss = [], [], [], []
            for _ in range(args.repeats):
                out, elapsed, rss = run(args.strip, [*market, *opt_jump, *controls, *[f"--exercise={x}" for x in dates],
                                                    *[f"--contract={side}:{strike}" for side, strike in contracts]])
                batch.append(elapsed)
                batch_rss.append(rss or 0)
                assert len(out) == n
                total = 0
                peak = 0
                for (side, strike), row in zip(contracts, out):
                    assert row["side"] == side and abs(float(row["strike"]) - strike) < 1e-11
                    assert row["status"] == "ok"
                    [price], elapsed, rss = run(scalar, [side, market[0], strike, *market[1:], *jump, *dates, *controls])
                    assert all(row[key] == price[key] for key in keys), (label, side, strike)
                    total += elapsed
                    peak = max(peak, rss or 0)
                seq.append(total)
                seq_rss.append(peak)
            a, b = median(seq), median(batch)
            print(f"{label},{n},{a:.5f},{b:.5f},{a/b:.2f},{median(seq_rss):g},{median(batch_rss):g}", flush=True)


if __name__ == "__main__":
    main()
