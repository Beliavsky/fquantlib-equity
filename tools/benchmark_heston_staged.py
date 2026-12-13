#!/usr/bin/env python3
"""Generate deterministic multi-expiry panels with Fourier and benchmark all three starts/modes."""
import argparse
import csv
import io
from math import exp, sin
from pathlib import Path
from statistics import median
import subprocess

PANELS = {
    "clean": ((.034, 1.65, .050, .32, -.60), 0.0),
    "noisy_skew": ((.045, 1.15, .065, .60, -.79), .009),
}
STARTS = ((.06, 2.5, .025, .38, -.45), (.018, .7, .10, .82, -.2), (.048, 1.9, .06, .65, .2))
BOUNDS = ((.003,.2,.008,.08,-.95),(.15,4.5,.16,1.3,.65))
EXPIRIES = (.06, .12, .23, .72, 1.5, 2.25, 4.0)
RATIOS = (.78,.87,.925,.96,.98,1.,1.02,1.04,1.075,1.14,1.23)


def run_csv(cmd, body=None):
    return list(csv.DictReader(io.StringIO(subprocess.check_output(cmd, input=body, text=True))))


def make_fixture(pricer, model, noise):
    grid, inputs = [], []
    for i, t in enumerate(EXPIRIES):
        r, q = .022 + .002*t, .007 + .001*t
        forward = 100 * exp((r-q)*t)
        grid.append((len(RATIOS),100,t,r,q))
        inputs.append(" ".join(map(str, (*grid[-1],*model))))
        for ratio in RATIOS:
            side = -1 if ratio <= 1. else 1
            inputs.append(f"{side} {forward*ratio:.17g}")
    prices = run_csv([pricer], "\n".join(inputs)+"\n")
    assert len(prices) == len(EXPIRIES)*len(RATIOS)
    panel = ["5 2 3"] + [" ".join(map(str,row)) for row in (*BOUNDS,*STARTS)]
    for i, meta in enumerate(grid):
        panel.append(" ".join(map(str,meta)))
        for j,ratio in enumerate(RATIOS):
            record = prices[i*len(RATIOS)+j]
            assert int(record["fourier_status"]) == 0, record
            price = float(record["fourier"])
            # Train-only deterministic perturbation, preserving positive OTM quotes.
            if i<5:
                price += min(.05*price,noise)*sin((i+1)*1.37+(j+1)*2.11)
            weight = 1.0 if .925 <= ratio <= 1.075 else .50
            panel.append(f"{record['side']} {float(record['strike']):.17g} {price:.17g} {weight}")
    return "\n".join(panel)+"\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("staged_executable")
    parser.add_argument("--fixture-dir", type=Path, default=Path("fixtures"))
    parser.add_argument("--pricer", help="regenerate fixtures using heston_expansion_strip")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--csv", type=Path)
    args = parser.parse_args()
    summary = []
    for name,(model,noise) in PANELS.items():
        path = args.fixture_dir/f"heston_staged_{name}.txt"
        if args.pricer:
            path.write_text(make_fixture(args.pricer,model,noise))
        rows = run_csv([args.staged_executable,str(path),str(args.repeats)])
        assert len(rows) == 9 and all(int(r["heldout_count"]) == 22 for r in rows), rows
        assert all(int(r["status"]) == 0 and int(r["rank"]) == 5 for r in rows), rows
        reference = {r["start"]:r for r in rows if r["method"] == "cos"}
        for row in rows:
            base = reference[row["start"]]
            row["speed_vs_cos"] = float(base["cpusec"])/float(row["cpusec"])
            row["heldout_rmse_delta"] = float(row["fourier_heldout_rmse"])-float(base["fourier_heldout_rmse"])
            # Pin numerical results without asserting a machine-dependent speedup.
            assert abs(row["heldout_rmse_delta"]) <= 1.e-6, row
            assert abs(float(row["cos_train_norm_rmse"])-float(base["cos_train_norm_rmse"])) <= 1.e-8, row
            if row["method"] == "short":
                assert int(row["warm_rows"]) == 15 and int(row["warm_used"]) == 1, row
            summary.append(dict(panel=name,**row))
        for mode in ("cos","mixed","short"):
            results=[r for r in rows if r["method"]==mode]
            print(name,mode,"median seconds",round(median(float(r["cpusec"]) for r in results),4),
                  "median speed",round(median(r["speed_vs_cos"] for r in results),2),
                  "largest absolute held-out RMSE change",max(abs(r["heldout_rmse_delta"]) for r in results),
                  "warm used",sum(int(r["warm_used"]) for r in results),
                  "warm COS strips",sum(int(r["warm_cos_strips"]) for r in results))
    if args.csv:
        with args.csv.open("w",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=list(summary[0]),lineterminator="\n")
            writer.writeheader()
            writer.writerows(summary)


if __name__ == "__main__":
    main()
