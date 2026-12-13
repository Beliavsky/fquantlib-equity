"""Optional independent joint-fit validation with SciPy and NumPy."""
import csv
from itertools import combinations
from pathlib import Path
import tempfile

import numpy as np
from scipy.optimize import LinearConstraint, linprog, minimize
from check_call_fit_scipy import matrices
from test_european_parity_chain import ARGS, FIX, invoke


def system(grids):
    offsets = np.r_[0,np.cumsum([len(k) for k in grids])]
    n = offsets[-1]
    a, b = [], []
    for i,k in enumerate(grids):
        block,rhs = matrices(k)
        part = np.zeros((len(rhs),n))
        part[:,offsets[i]:offsets[i+1]] = block
        a.extend(part)
        b.extend(rhs)
    for i,j in combinations(range(len(grids)),2):
        g,h = grids[i],grids[j]
        left,right = max(g[0],h[0]),min(g[-1],h[-1])
        for x in np.union1d(g,h):
            if not left <= x <= right:
                continue
            row = np.zeros(n)
            row[offsets[i]:offsets[i+1]] = [np.interp(x,g,v) for v in np.eye(len(g))]
            row[offsets[j]:offsets[j+1]] = [-np.interp(x,h,v) for v in np.eye(len(h))]
            a.append(row)
            b.append(0)
    return np.array(a),np.array(b)


def main():
    rate_csv = FIX/"example_surface_rates.csv"
    with rate_csv.open(newline="") as f:
        rates = list(csv.DictReader(f))
    rng = np.random.default_rng(54321)
    success = conflicts = 0
    max_qp = max_lp = 0.
    with tempfile.TemporaryDirectory() as d:
        path = Path(d)/"ragged_quotes.csv"
        for trial in range(100):
            quotes, grids, lb, ub, pvs = [], [], [], [], []
            for i,(r,forward) in enumerate(zip(rates,(100.,105.,101.))):
                pv = float(r["discount"])*forward
                k = np.sort(rng.uniform(.85,1.15,4+trial%4))
                grids.append(k)
                intrinsic = np.maximum(1-k,0)
                base = .5*np.maximum(.77-k,0)+.5*np.maximum(1.23-k,0)
                bias = rng.normal(0,.014,len(k))
                half = np.abs(bias)+.02 if trial%2 == 0 else np.full(len(k),.004)
                lo = np.maximum(intrinsic,base+bias-half)
                hi = np.maximum(lo,base+bias+half)
                for x,a,b in zip(k,lo,hi):
                    quotes.append([r["date"],"E",x*forward,a*pv,b*pv,
                                   max(0.,a+x-1)*pv,max(0.,b+x-1)*pv])
                lb.extend(lo)
                ub.extend(hi)
                pvs.extend([pv]*len(k))
            with path.open("w",newline="") as f:
                writer = csv.writer(f)
                writer.writerow("expiry,exercise,strike,call_bid,call_ask,put_bid,put_ask".split(","))
                writer.writerows(quotes)
            data, _ = invoke("european_parity_chain",path,rate_csv,*ARGS,"--calendar-repair")
            a,b = system(grids)
            lo,hi,pv = np.array(lb),np.array(ub),np.array(pvs)
            n = len(lo)
            eye = np.eye(n)
            lp = linprog(np.r_[np.zeros(n),1],A_ub=np.vstack([np.c_[a,np.zeros(len(b))],
                         np.c_[eye,-1/pv],np.c_[-eye,-1/pv]]),b_ub=np.r_[b,hi,-lo],
                         bounds=list(zip(np.maximum(1-np.concatenate(grids),0),np.ones(n)))+[(0,None)],
                         method="highs")
            assert lp.success,lp
            statuses = {r["status"] for r in data}
            if lp.fun > 1e-7:
                conflicts += 1
                assert statuses == {"joint_fit_infeasible"},(trial,statuses)
                err = abs(float(data[0]["min_spread_relaxation"])-lp.fun)
                max_lp = max(max_lp,err)
                assert err < 1e-8
            else:
                success += 1
                assert statuses == {"ok"},(trial,statuses)
                mid = (lo+hi)/2
                qp = minimize(lambda z: np.sum((z-mid)**2)/2,lp.x[:-1],jac=lambda z: z-mid,
                              constraints=[LinearConstraint(a,-np.inf,b)],bounds=list(zip(lo,hi)),
                              method="SLSQP",options={"ftol":1e-14,"maxiter":500})
                assert qp.success,qp
                z = np.array([float(q["fitted_call"]) for q in data])/pv
                err = np.max(np.abs(z-qp.x))
                max_qp = max(max_qp,err)
                assert err < 1e-7 and np.max(a@z-b) < 2e-9,(trial,err)
    assert min(success,conflicts) >= 6
    print(f"Calendar SciPy oracle: {success} feasible, {conflicts} infeasible; "
          f"max normalized price error {max_qp:.3g}, currency relaxation error {max_lp:.3g}.")


if __name__ == "__main__":
    main()
