"""CLI witnesses and optional independent SciPy LP for fixed-knot calendar bounds."""
from math import log
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
import os

from test_european_parity_chain import ARGS, HEAD, invoke
from test_repaired_bounds import KNOTS, close

DAYS = ("2024-08-28", "2024-11-01", "2025-02-28")
APP = "european_parity_chain"


def panel_run(panel, curve, grid, slices, requests, *flags):
    with panel.open("w") as f:
        f.write(HEAD)
        for day, points in zip(DAYS, slices):
            for k,c in points:
                call, put = 100*c, 100*(c-(1-k))
                f.write(f"{day},E,{100*k:.16g},{call:.16g},{call:.16g},{put:.16g},{put:.16g}\n")
    grid.write_text("date,log_moneyness\n"+"".join(f"{day},{log(k):.17g}\n" for day,k in requests))
    return invoke(APP,panel,curve,*ARGS,"--calendar-repair",f"--grid={grid}",*flags)


def oracle(slices, x, target):
    # Full expanded price vector and generic linear inequalities, including
    # all strike slopes; this does not use the chord-reduction recursion.
    import numpy as np
    from scipy.optimize import linprog

    xs, bounds, idx = [], [], []
    for p in slices:
        s = dict(p)
        if min(s) < x < max(s) and x not in s:
            s[x] = None
        ks = [0.,*sorted(s)]
        ids = list(range(len(bounds),len(bounds)+len(ks)))
        xs.append(ks)
        idx.append(ids)
        bounds.append((1.,1.))
        for k in ks[1:]:
            y = s[k]
            bounds.append((y,y) if y is not None else (max(0.,1-k),1.))
    n = len(bounds)
    a, b = [], []
    eye = np.eye(n)
    for ks, ids in zip(xs, idx):
        slopes = [(eye[v]-eye[u])/(k1-k0) for u,v,k0,k1 in zip(ids,ids[1:],ks,ks[1:])]
        for s in slopes:
            a.extend([s,-s])
            b.extend([0.,1.])
        for s0,s1 in zip(slopes,slopes[1:]):
            a.append(s0-s1)
            b.append(0.)

    def interpolate(j,k):
        ks, ids = xs[j], idx[j]
        if k in ks:
            return eye[ids[ks.index(k)]]
        i = next(i for i,v in enumerate(ks) if v>k)
        w = (k-ks[i-1])/(ks[i]-ks[i-1])
        return (1-w)*eye[ids[i-1]]+w*eye[ids[i]]

    for j in range(len(slices)):
        for l in range(j):
            lo,hi = max(xs[l][1],xs[j][1]),min(xs[l][-1],xs[j][-1])
            for k in set(xs[l]+xs[j]):
                if lo <= k <= hi:
                    a.append(interpolate(l,k)-interpolate(j,k))
                    b.append(0.)
    obj = eye[idx[target][xs[target].index(x)]]
    endpoints = []
    for sign in (1,-1):
        result = linprog(sign*obj,A_ub=a,b_ub=b,bounds=bounds,method="highs")
        assert result.success,result
        endpoints.append(100*sign*result.fun)
    return endpoints


def main():
    with TemporaryDirectory() as tmp:
        panel,curve,grid = (Path(tmp)/(s+".csv") for s in ("panel","rates","grid"))
        curve.write_text("date,discount\n2025-02-28,1\n")
        # Earlier slice ends at .95, short of the query. Calendar order
        # there still caps the reduction: gap=.005, late hat weight=.5.
        ragged = (((.8,.22),(.9,.14),(.95,.1175)),KNOTS,KNOTS)
        requests = [(DAYS[0],.95),(DAYS[1],1.),(DAYS[2],1.),(DAYS[1],.9),
                    ("2025-01-01",1.),(DAYS[1],1.4)]
        flags = ("--bounds","--calendar-bounds","--quadratic")
        rows,_ = panel_run(panel,curve,grid,ragged,requests,*flags)
        old,_ = panel_run(panel,curve,grid,ragged,requests,"--bounds","--quadratic")
        assert [r["calendar_bounds_status"] for r in rows] == ["ok"]*4+["not_exact_expiry","outside_grid"],rows
        for r,v in zip(rows,old,strict=True):
            assert {k:r[k] for k in v} == v
        for j,(low,high) in enumerate(((11.75,11.75),(8.5,9.5),(8.5,9.5),(15.,15.))):
            r = rows[j]
            close(r["calendar_call_lower_bound"],low)
            close(r["calendar_call_upper_bound"],high)
            parity = 100*(1-requests[j][1])
            close(r["calendar_put_lower_bound"],low-parity)
            close(r["calendar_put_upper_bound"],high-parity)
        close(rows[1]["call_lower_bound"],6.5)
        assert not rows[-1]["calendar_call_lower_bound"]
        # Identical slices can all move down together. Treating all other
        # slices as fixed *between* the fitted knots would give a false pin.
        same = (KNOTS,)*3
        rows,_ = panel_run(panel,curve,grid,same,[(d,1.) for d in DAYS],"--calendar-bounds")
        for r in rows:
            close(r["calendar_call_lower_bound"],6.5)
            close(r["calendar_call_upper_bound"],9.5)
        # Earlier expiry has an exact fixed node at the query.
        pinned = (tuple(sorted((*KNOTS,(1.,.085)))),KNOTS,KNOTS)
        rows,_ = panel_run(panel,curve,grid,pinned,[(d,1.) for d in DAYS],"--calendar-bounds")
        for r in rows:
            close(r["calendar_call_lower_bound"],8.5)
        # No overlapping supports: calendar cannot change the strike bounds.
        disjoint = (((.55,.47),(.65,.38),(.7,.34)),KNOTS,KNOTS)
        rows,_ = panel_run(panel,curve,grid,disjoint,[(DAYS[0],.6)],"--bounds","--calendar-bounds")
        for name in ("call_lower_bound","call_upper_bound"):
            close(rows[0]["calendar_"+name],float(rows[0][name]))
        invoke(APP,panel,curve,*ARGS,"--calendar-bounds",fatal="requires --calendar-repair --grid")
        invoke(APP,panel,curve,*ARGS,"--calendar-repair",f"--grid={grid}","--calendar-bounds","--calendar-bounds",
               fatal="duplicate --calendar-bounds")
        if os.environ.get("QF_SCIPY_ORACLE"):
            random = Random(35)
            count = 0
            for s in (ragged,same,pinned,disjoint):
                for x in (.62,.85,.91,.98,1.01,1.16):
                    ids = [j for j,p in enumerate(s) if p[0][0] <= x <= p[-1][0]]
                    q = [(DAYS[j],x) for j in ids]
                    rows,_ = panel_run(panel,curve,grid,s,q,"--calendar-bounds")
                    for j,r in zip(ids,rows,strict=True):
                        lo,hi = oracle(s,x,j)
                        close(r["calendar_call_lower_bound"],lo)
                        close(r["calendar_call_upper_bound"],hi)
                        count += 1
            for _ in range(12):
                # Ragged grids on increasing convex functions. Staggered
                # samples and queries avoid testing only identical grids.
                def points(j):
                    ks = sorted(random.sample(range(830,1170),7))
                    return [(k/1000,.11+(.48-.48*k/1000)+.25*(k/1000-1)**2+.019*j) for k in ks]
                s = tuple(points(j) for j in range(3))
                q = [(DAYS[j],x) for j in range(3) for x in (.92,.99,1.06)
                     if s[j][0][0] < x < s[j][-1][0]]
                rows,_ = panel_run(panel,curve,grid,s,q,"--calendar-bounds")
                for (day,x),r in zip(q,rows,strict=True):
                    lo,hi = oracle(s,x,DAYS.index(day))
                    close(r["calendar_call_lower_bound"],lo)
                    close(r["calendar_call_upper_bound"],hi)
                    count += 1
            print(f"Independent SciPy full-grid LP: {count} ranges matched.")
    print("Calendar bounds: ragged off-query constraint, joint movement, pinning, scope, and legacy columns passed.")


if __name__ == "__main__":
    main()
