"""Independent optional SciPy/HiGHS comparisons in undiscounted cash units."""
import csv
from datetime import date, timedelta
from pathlib import Path
import tempfile
import numpy as np
from scipy.optimize import linprog
from test_european_parity_chain import ARGS, HEAD, invoke


def oracle(k, discount, cb, ca, pb, pa):
    # Variables are F, undiscounted calls, and undiscounted puts.
    n = len(k)
    eq = np.zeros((n,1+2*n))
    a, b = [], []
    def constrain(coeff, bound):
        row = np.zeros(1+2*n)
        for j,v in coeff:
            row[j] += v
        a.append(row)
        b.append(bound)
    for j in range(n):
        c, p = j+1, j+1+n
        eq[j,[0,c,p]] = (-1,1,-1)
        # Explicit upper bounds for both payoffs, not via equivalence.
        constrain([(c,1),(0,-1)],0)
        constrain([(p,1)],k[j])
    for j in range(n-1):
        gap = k[j+1]-k[j]
        constrain([(j+2,1),(j+1,-1)],0)
        constrain([(j+2,-1),(j+1,1)],gap)
        prev = k[j]-(k[j-1] if j else 0.)
        constrain([(j+1,1/prev+1/gap),(j,-1/prev),(j+2,-1/gap)],0)
    bounds = [(0,None)]+list(zip(cb/discount,ca/discount))+list(zip(pb/discount,pa/discount))
    obj = np.zeros(1+2*n)
    obj[0] = 1.
    args = dict(A_ub=a,b_ub=b,A_eq=eq,b_eq=-k,bounds=bounds,method="highs")
    low = linprog(obj,**args)
    if low.status == 2:
        return None
    high = linprog(-obj,**args)
    assert low.success and high.success, (low.message,high.message)
    return low.x[0], high.x[0]


def main():
    rng = np.random.default_rng(20261204)
    inputs, discounts, expected = [], [], []
    for i in range(120):
        n = int(rng.integers(1,17))
        f = rng.uniform(60,150)
        scale = 10**rng.uniform(-2,2)
        d = rng.uniform(.76,1.23)
        k = np.sort(rng.uniform(.55*f,1.45*f,n))*scale
        # Convex, decreasing payoff prices from a finite support martingale.
        states = f*scale*np.array([.4,.72,1.,1.28,1.6])
        call = d*np.maximum(states[None,:]-k[:,None],0).mean(axis=1)
        put = d*np.maximum(k[:,None]-states[None,:],0).mean(axis=1)
        if i % 2:
            j = n//2
            call[j] += .10*f*d*scale
            put[j] += .10*f*d*scale
        width = rng.uniform(.0001,.007,(4,n))*f*d*scale
        cb,ca,pb,pa = np.maximum(0,call-width[0]),call+width[1],np.maximum(0,put-width[2]),put+width[3]
        if i % 5 == 0:
            cb[0] = ca[0] = call[0]
            pb[0] = pa[0] = put[0]
        day = str(date(2024,3,1)+timedelta(days=i))
        discounts.append([day,d])
        expected.append(oracle(k,d,cb,ca,pb,pa))
        inputs.extend([[day,"E",*r] for r in zip(k,cb,ca,pb,pa)])
    for i in range(24):
        scale,d = 10**rng.uniform(-2,2),rng.uniform(.76,1.23)
        k = np.array([90.,100.,110.])*scale+rng.uniform(-10.,30.)*scale
        quote = np.array([[15.,15.,3.,7.],[9.,13.,11.,11.],[5.,5.,13.,17.]])
        if i%2:
            quote = quote[::-1, [2,3,0,1]]
        cb,ca,pb,pa = quote.T*d*scale
        day = str(date(2024,8,1)+timedelta(days=i))
        discounts.append([day,d])
        expected.append(oracle(k,d,cb,ca,pb,pa))
        inputs.extend([[day,"E",*r] for r in zip(k,cb,ca,pb,pa)])
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp)/"pair.csv"
        rates = Path(temp)/"rates.csv"
        with path.open("w",newline="") as stream:
            stream.write(HEAD)
            csv.writer(stream).writerows(inputs)
        with rates.open("w",newline="") as stream:
            stream.write("date,discount\n")
            csv.writer(stream).writerows(discounts)
        # Independently check the opt-in repair against the same LP endpoints.
        adjusted, _ = invoke("european_parity_chain",path,rates,*ARGS,"--repair","--adjust-forward")
        actual, _ = invoke("european_parity_chain",path,rates,*ARGS,"--forward-range")
    by_date = {}
    for r,quote in zip(adjusted,inputs,strict=True):
        assert r["expiry"] == quote[0] and float(r["strike"]) == quote[2]
        by_date.setdefault(r["expiry"],[]).append((r,quote[2:]))
    worst = 0.
    count = 0
    assert len(actual) == len(expected)
    moved = 0
    for (day,discount),r,e in zip(discounts,actual,expected,strict=True):
        panel = by_date[day]
        if e is None:
            assert r["status"] in ("no_feasible_forward","no_parity_overlap"), r
            assert all(not row["fitted_call"] for row,_ in panel), panel
            continue
        assert r["status"] == "ok", (r,e)
        count += 1
        for key,value in zip(("feasible_forward_lower","feasible_forward_upper"),e):
            error = abs(float(r[key])-value)/max(1,abs(value))
            worst = max(worst,error)
            assert error < 2e-8, (r,e)
        target = min(e[1],max(e[0],float(r["parity_midpoint"])))
        moved += panel[0][0]["forward_selection"] == "adjusted"
        calls = []
        for row,(k,cb,ca,pb,pa) in panel:
            assert row["status"] == "ok" and float(row["min_spread_relaxation"]) == 0, row
            assert abs(float(row["forward"])-target) <= 2e-8*max(1,abs(target)), (row,e)
            c,p = float(row["fitted_call"]),float(row["fitted_put"])
            tol = 3e-9*max(1,ca,pa,k*discount)
            assert cb-tol <= c <= ca+tol and pb-tol <= p <= pa+tol, (row,cb,ca,pb,pa)
            assert abs(c-p-discount*(target-k)) <= tol, (row,discount,target)
            calls.append(c)
        strikes = [0]+[q[0] for _,q in panel]
        slopes = np.diff([discount*target]+calls)/np.diff(strikes)
        assert min(slopes) >= -discount-2e-7 and max(slopes) <= 2e-7, slopes
        assert np.all(np.diff(slopes) >= -2e-7), slopes
    assert moved >= 24, moved
    print(f"HiGHS forward-range oracle: {count} feasible, {len(expected)-count} infeasible, "
          f"maximum scaled endpoint error {worst:.3g}; {moved} opt-in repairs moved the forward.")


if __name__ == "__main__":
    main()
