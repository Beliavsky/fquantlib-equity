#!/usr/bin/env python3
"""Compare for identical seeds and path counts, with an optional prior build."""
import argparse
import csv
from pathlib import Path
from statistics import median
import subprocess
from time import perf_counter
try:
    from resource import getrusage, RUSAGE_CHILDREN
except ImportError:  # Windows: wall time is still available.
    getrusage = None


def child_cpu():
    if getrusage is None:
        return float("nan")
    usage = getrusage(RUSAGE_CHILDREN)
    return usage.ru_utime + usage.ru_stime


def run(binary, args, control=False):
    start = perf_counter()
    cpu_start = child_cpu()
    output = subprocess.check_output([binary, *map(str, args), *(["--stock-control"] if control else [])], text=True)
    wall = perf_counter() - start
    [row] = csv.DictReader(output.splitlines())
    return output, row, wall, child_cpu() - cpu_start


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("heston", type=Path)
    parser.add_argument("bates", type=Path)
    parser.add_argument("--prior-dir", type=Path)
    parser.add_argument("--repeats", type=int, default=3)
    args = parser.parse_args()
    if args.repeats < 1:
        parser.error("--repeats must be positive")
    print("model,side,raw_se,controlled_se,se_reduction_pct,beta,raw_wall_s,controlled_wall_s,raw_cpu_s,controlled_cpu_s")
    for name, binary, jump in [("Heston", args.heston, []), ("Bates", args.bates, [.85, -.11, .20])]:
        for side, yield_ in [("P", .005), ("C", .095)]:
            inputs = [side, 100, 100, 1, .04, yield_, .035, 1.8, .045, .35, -.60,
                      *jump, .25, .50, .75, "--train=8192", "--price=65536", "--steps=32", "--seed=23"]
            raw_time, control_time, raw_cpu, control_cpu = [], [], [], []
            for i in range(args.repeats):
                if i % 2 == 0:
                    old, raw, tr, cr = run(binary, inputs)
                    _, cv, tc, cc = run(binary, inputs, True)
                else:
                    _, cv, tc, cc = run(binary, inputs, True)
                    old, raw, tr, cr = run(binary, inputs)
                raw_time.append(tr)
                control_time.append(tc)
                raw_cpu.append(cr)
                control_cpu.append(cc)
                assert cv["stock_control_used"] == "1"
                assert raw["price"] == cv["raw_price"] and raw["standard_error"] == cv["raw_standard_error"]
                for key in ["training_paths", "pricing_paths", "early_exercise_fraction", "positive_payoffs"]:
                    assert raw[key] == cv[key]
            if args.prior_dir:
                baseline, _, _, _ = run(args.prior_dir / binary.name, inputs)
                assert baseline == old, binary
            fail = subprocess.run([binary, *map(str, inputs), "--stock-control", "--cash=.5:1"],
                                  capture_output=True, text=True)
            assert fail.returncode != 0
            a, b = float(raw["standard_error"]), float(cv["standard_error"])
            assert 0 < b < a
            print(f"{name},{side},{a:.8f},{b:.8f},{100 * (1 - b / a):.2f},{float(cv['stock_beta']):.5f},"
                  f"{median(raw_time):.6f},{median(control_time):.6f},{median(raw_cpu):.6f},{median(control_cpu):.6f}",
                  flush=True)


if __name__ == "__main__":
    main()
