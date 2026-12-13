"""Recalibrate SLV to the same target at each correlation; report USD/share."""
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import sys

import QuantLib as ql

from check_slv_exercise_compare import refs, run


CORRELATIONS = (-0.6, 0.0, 0.5)
COARSE = (288, 96, 400, 288)
FINE = (480, 144, 640, 480)
VARIANTS = ((71, COARSE), (71, FINE), (111, FINE))


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: python check_slv_correlation.py SLV_EXERCISE_COMPARE")
    if ql.__version__ != "1.41":
        raise SystemExit("This benchmark uses QuantLib 1.41.")
    exe = str(Path(sys.argv[1]).resolve())
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(("panel", "side", "strike", "rho", "ref_euro", "slv_euro", "euro_error",
                  "ref_lv_premium", "slv_premium", "premium_vs_lv", "premium_vs_rho_minus_06",
                  "grid_move", "seed_move", "paired_grid_move", "paired_seed_move",
                  "coarse_euro_error", "alternate_seed_euro_error"))
    for name, r, q, side in (("put_carry", .08, .02, "P"), ("call_carry", .02, .08, "C")):
        contracts = [(side, k) for k in (93, 100, 107)]
        reference = refs(r, q, contracts)
        with ThreadPoolExecutor(max_workers=3) as pool:
            jobs = {(rho, i): pool.submit(run, exe, r, q, contracts, seed, grid, rho)
                    for rho in CORRELATIONS for i, (seed, grid) in enumerate(VARIANTS)}
            runs = {key: job.result() for key, job in jobs.items()}
        for rho in CORRELATIONS:
            for j, ((_, k), (e, b)) in enumerate(zip(contracts, reference, strict=True)):
                coarse, fine, alternate = [runs[rho, i][j] for i in range(3)]
                base = [runs[CORRELATIONS[0], i][j] for i in range(3)]
                change = [v["slv_premium"] - u["slv_premium"]
                          for v, u in zip((coarse, fine, alternate), base, strict=True)]
                euro_error = fine["slv_european"] - e
                grid_move = abs(fine["slv_premium"] - coarse["slv_premium"])
                seed_move = abs(fine["slv_premium"] - alternate["slv_premium"])
                assert abs(fine["local_european"] - e) < .003
                assert abs(fine["local_bermudan"] - b) < .004
                assert all(abs(z["slv_european"] - e) < .045 for z in
                           (coarse, fine, alternate)), (name, rho, k, euro_error)
                assert grid_move < .008 and seed_move < .015, (name, rho, k, grid_move, seed_move)
                out.writerow((name, side, k, rho, *(f"{v:.7f}" for v in (
                    e, fine["slv_european"], euro_error, b-e, fine["slv_premium"],
                    fine["slv_premium"]-(b-e), change[1], grid_move, seed_move,
                    abs(change[1]-change[0]), abs(change[1]-change[2]),
                    coarse["slv_european"]-e, alternate["slv_european"]-e))))
        sys.stdout.flush()


if __name__ == "__main__":
    main()
