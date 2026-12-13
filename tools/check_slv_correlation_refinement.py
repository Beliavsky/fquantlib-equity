"""Repeat the endpoint fits with twice as many steps and 25% more particles."""
from concurrent.futures import ThreadPoolExecutor
import csv
from pathlib import Path
import sys

import QuantLib as ql

from check_slv_correlation import CORRELATIONS, FINE
from check_slv_exercise_compare import refs, run


def main():
    if len(sys.argv) != 2:
        raise SystemExit("usage: python check_slv_correlation_refinement.py SLV_EXERCISE_COMPARE")
    if ql.__version__ != "1.41":
        raise SystemExit("This benchmark uses QuantLib 1.41.")
    exe = str(Path(sys.argv[1]).resolve())
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("panel","side","strike","ref_euro","error_rho_minus_06","error_rho_plus_05",
                     "base_endpoint_change","refined_endpoint_change","change_drift"))
    for panel,r,q,side in (("put_carry",.08,.02,"P"),("call_carry",.02,.08,"C")):
        contracts = [(side,k) for k in (93,100,107)]
        reference = refs(r,q,contracts)
        endpoints = (CORRELATIONS[0], CORRELATIONS[-1])
        with ThreadPoolExecutor(max_workers=2) as pool:
            jobs = {(rho, n): pool.submit(run,exe,r,q,contracts,71,FINE,rho,steps=120*n,paths=65536+16384*(n-1))
                    for n in (1,2) for rho in endpoints}
            data = {key: job.result() for key, job in jobs.items()}
        for j, ((_,k),(e,_)) in enumerate(zip(contracts,reference,strict=True)):
            lo,hi = [data[rho,2][j] for rho in endpoints]
            lo_error,hi_error = lo["slv_european"]-e,hi["slv_european"]-e
            base = data[endpoints[-1],1][j]["slv_premium"] - data[endpoints[0],1][j]["slv_premium"]
            refined = hi["slv_premium"] - lo["slv_premium"]
            drift = refined-base
            assert max(abs(lo_error),abs(hi_error)) < .045, (panel,k,lo_error,hi_error)
            assert abs(drift) < .015, (panel,k,drift)
            writer.writerow((panel,side,k,*(f"{x:.7f}" for x in (e,lo_error,hi_error,base,refined,drift))))
        sys.stdout.flush()


if __name__ == "__main__":
    main()
