"""Optional independent LP and least-squares validation (requires NumPy and SciPy)."""
import csv
from datetime import date,timedelta
from pathlib import Path
import tempfile

import numpy as np
from scipy.optimize import LinearConstraint, linprog, minimize
from test_european_parity_chain import ARGS, FIX, invoke


def matrices(k):
    kn = np.r_[0,k]
    d = np.diff(kn)
    difference = np.diff(np.eye(len(kn)),axis=0)
    slope = difference/d[:,None]
    a = np.vstack([difference,-difference,-np.diff(slope,axis=0)])
    limit = np.r_[np.zeros(len(k)),d,np.zeros(len(k)-1)]-a[:,0]
    return a[:,1:], limit


def main():
    rng = np.random.default_rng(20261204)
    rows, samples = [], []
    for i in range(36):
        expiry = date(2024,3,1)+timedelta(days=i)
        k = np.sort(rng.uniform(.82,1.19,5+i%9))
        # Mixture of two terminal stock prices, mean one, gives feasible prices.
        good = .4*np.maximum(.8-k,0)+.6*np.maximum(1+(.2*2/3)-k,0)
        bias = rng.normal(0,.012,len(k))
        half = np.abs(bias)+.002 if i%2 == 0 else rng.uniform(.0004,.008,len(k))
        lo = np.maximum(np.maximum(1-k,0),good+bias-half)
        up = np.maximum(lo,good+bias+half)
        for x,a,b in zip(k,lo,up):
            rows.append((expiry,"E",100*x,100*a,100*b,max(0,100*(a+x-1)),max(0,100*(b+x-1))))
        samples.append((k,lo,up))
    with tempfile.TemporaryDirectory() as d:
        file = Path(d)/"oracle.csv"
        with file.open("w",newline="") as f:
            w = csv.writer(f)
            w.writerow(("expiry","exercise","strike","call_bid","call_ask","put_bid","put_ask"))
            w.writerows(rows)
        got, _ = invoke("european_parity_chain",file,FIX/"example_repair_rates.csv",*ARGS,"--repair")
    begin = 0
    worst_fit = worst_relax = 0.
    feasible = infeasible = 0
    for k,lo,up in samples:
        n = len(k)
        batch = got[begin:begin+n]
        begin += n
        a,b = matrices(k)
        eye = np.eye(n)
        lp = linprog(np.r_[np.zeros(n),1],
                     A_ub=np.vstack([np.c_[a,np.zeros(len(a))],np.c_[eye,-np.ones(n)],np.c_[-eye,-np.ones(n)]]),
                     b_ub=np.r_[b,up,-lo],bounds=list(zip(np.maximum(1-k,0),np.ones(n)))+[(0,None)],method="highs")
        assert lp.success, lp
        statuses = {r["status"] for r in batch}
        assert len(statuses) == 1, batch
        if lp.fun > 1e-8:
            infeasible += 1
            assert statuses == {"strike_fit_infeasible"}, batch
            err = abs(float(batch[0]["min_spread_relaxation"])/100-lp.fun)
            worst_relax = max(worst_relax,err)
            assert err < 1e-10, (batch,lp)
            continue
        feasible += 1
        assert statuses == {"ok"}, batch
        mid = (lo+up)/2
        oracle = minimize(lambda z: np.sum((z-mid)**2)/2, lp.x[:-1],
                          jac=lambda z: z-mid,constraints=[LinearConstraint(a,-np.inf,b)],
                          bounds=list(zip(lo,up)), method="SLSQP",options={"ftol":1e-14,"maxiter":500})
        assert oracle.success, oracle
        z = np.array([float(r["fitted_call"])/100 for r in batch])
        worst_fit = max(worst_fit,np.max(np.abs(z-oracle.x)))
        assert np.max(np.abs(z-oracle.x)) < 1e-7, (z,oracle.x)
        assert np.max(a@z-b) < 2e-10 and np.all(z>=lo-1e-11) and np.all(z<=up+1e-11)
    assert min(feasible,infeasible) > 5
    print(f"SciPy oracle: {feasible} feasible, {infeasible} infeasible; "
          f"max normalized price error {worst_fit:.3g}, relaxation error {worst_relax:.3g}.")


if __name__ == "__main__":
    main()
