"""Compare the native CLI with an interval-moment LP using SciPy/HiGHS.

No Fortran solver or endpoint-mass representation is used by this oracle.
Test quotes come from exact Black prices and openly specified discrete laws.
"""
import argparse
import csv
from io import StringIO
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.optimize import linprog
from scipy.special import ndtr


def lp(forward, df, cut, quotes):
    """Use mass and first moment independently on each interval of X/F."""
    knots = sorted({0.0, cut / forward, *(q[1] / forward for q in quotes)})
    n = len(knots)
    eye = np.eye(n)
    ab = []
    ub = []
    moment = np.concatenate([np.r_[np.ones(n), np.zeros(n)], np.r_[np.zeros(n), np.ones(n)]]).reshape(2, -1)
    for i, lo in enumerate(knots):
        ab.append(np.r_[lo * eye[i], -eye[i]])
        ub.append(0.)
        if i + 1 < n:
            ab.append(np.r_[-knots[i + 1] * eye[i], eye[i]])
            ub.append(0.)
    for side, k, bid, ask in quotes:
        strike = k / forward
        weight = np.where(np.array(knots) >= strike, 1, 0) if side == 1 else (
            np.array(knots) < strike).astype(int)
        value = side * np.r_[-strike * weight, weight]
        ab += [value, -value]
        ub += [ask / (df * forward), -bid / (df * forward)]
    # The limit of the interval just below the cut must be approachable
    # from within that interval. Quantify its maximal shortfall F*mass-moment.
    left = knots.index(cut / forward) - 1 if cut else -1
    bounds = [(0., None)] * (2 * n)

    def solve(c):
        return linprog(c, A_ub=ab, b_ub=ub, A_eq=moment, b_eq=[1, 1], bounds=bounds,
                       method="highs", options={"primal_feasibility_tolerance": 1e-10,
                                                "dual_feasibility_tolerance": 1e-10})

    while True:
        if left >= 0 and bounds[left][1] is None:
            witness = solve(np.r_[-(cut / forward) * eye[left], eye[left]])
            if not witness.success:
                return None
            if -witness.fun < 1e-10:
                bounds[left] = bounds[left + n] = (0., 0.)
                continue
        if bounds[n - 1][1] is None:
            witness = solve(np.r_[-eye[-1], np.zeros(n)])
            if not witness.success:
                return None
            if -witness.fun < 1e-10:
                bounds[n - 1] = bounds[-1] = (0., 0.)
                continue
        break

    indicator = np.r_[np.arange(n) <= left, np.zeros(n)]
    lo, hi = solve(indicator), solve(-indicator)
    if not lo.success or not hi.success:
        return None
    return np.array([lo.fun, -hi.fun])


def black(side, f, k, df, vol):
    d1 = np.log(f / k) / vol + .5 * vol
    d2 = d1 - vol
    return side * df * (f * ndtr(side * d1) - k * ndtr(side * d2))


def cases():
    f, df, vol = 100., .975, .20
    for ks, spread in [([80, 95, 100, 105, 120], .03),
                       (np.arange(80, 121), .002),
                       (np.arange(80, 121), .03)]:
        q = [(s, float(k), max(0, p - spread), p + spread) for k in ks
             for s in [-1 if k < f else 1] for p in [black(s, f, k, df, vol)]]
        yield f, df, [0., 85., 91., 95., 95.5, 99., 100., 106., 117., 135.], q, vol
    yield 100., 1., [0., 5., 50., 100., 200.], [], None
    yield 100., 1., [99., 100., 101.], [(1, 100., 0., 0.)], None
    yield 100., 1., [79., 80., 81., 119., 120., 121.], [
        (1, 80., 20., 20.), (-1, 100., 10., 10.), (1, 120., 0., 0.)], None
    yield 100., 1., [80., 90., 100., 120., 130.], [(1, 100., 10., 10.), (1, 120., 10., 10.)], None
    rng = np.random.default_rng(80118)
    for i in range(44):
        f = float(rng.uniform(25, 8000))
        df = float(rng.uniform(.6, 1.05))
        vol = float(rng.uniform(.11, .6))
        ks = np.sort(f * rng.uniform(.6, 1.6, (7, 16, 24)[i % 3]))
        q = []
        for k in ks:
            for s in ([-1, 1] if i % 5 == 0 else [-1 if k < f else 1]):
                p = black(s, f, k, df, vol)
                spr = rng.uniform(.000007, .00035) * f
                q.append((s, float(k), max(0, p - spr), p + spr))
        if i % 4 == 0:
            rng.shuffle(q)
        cuts = [ks[0] * .7, ks[0], f * .95, f, ks[-1], ks[-1] * 1.12]
        yield f, df, sorted(cuts), q, vol
    # Random spreads from an atomic law with intentionally locked quotes.
    for _ in range(12):
        x = np.sort(rng.uniform(.5, 1.5, 8))
        p = rng.random(8)
        p /= p.sum()
        x *= 100. / (x @ p)
        q = [(s, k, v, v) for k in x for s in [-1 if k < 100 else 1]
             for v in [np.maximum(s * (x - k), 0) @ p]]
        yield 100., 1., sorted([*x, 100.]), q, None


def panel(f, df, cuts, quotes):
    return (f"{f:.17g} {df:.17g} {len(quotes)} {len(cuts)}\n"
            + "".join(f"{s:d} {k:.17g} {b:.17g} {a:.17g}\n" for s, k, b, a in quotes)
            + "".join(f"{v:.17g}\n" for v in cuts))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("exe", type=Path)
    args = ap.parse_args()
    highest = 0.
    n = rejected = 0
    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp) / "input.txt"
        for f, df, cuts, qs, vol in cases():
            path.write_text(panel(f, df, cuts, qs), encoding="ascii")
            res = subprocess.run([args.exe.resolve(), path], capture_output=True, text=True)
            rows = list(csv.DictReader(StringIO(res.stdout)))
            assert len(rows) == len(cuts), res.stderr
            statuses = []
            last = np.zeros(2)
            for row, cut in zip(rows, cuts):
                got = np.array([float(row["lower_probability"]), float(row["upper_probability"])])
                exact = lp(f, df, cut, qs)
                if exact is None:
                    assert row["status"] == "outside_bounds", (row, qs, f, df)
                    rejected += 1
                    statuses.append(False)
                    continue
                assert row["status"] == "ok", (row, qs, f, df)
                statuses.append(True)
                err = np.max(abs(got - exact))
                assert err < 1e-7, (got, exact, f, df, cut, qs)
                assert abs(float(row["width"]) - (got[1] - got[0])) < 1e-12
                if cut == 0:
                    assert max(abs(got)) < 1e-10
                elif vol is not None:
                    true = ndtr((np.log(cut / f) + .5 * vol**2) / vol)
                    assert got[0] - 1e-8 <= true <= got[1] + 1e-8, (got, true)
                assert np.all(got >= last - 1e-8), (got, last, cuts)
                last = got
                highest = max(highest, err)
                n += 1
            assert res.returncode == (0 if all(statuses) else 2), res.stderr
        for malformed in ["100 1 0 1\n/\n", "100 1 1 1\n1 100 0\n90\n", "100 1 0 1\n90\nextra\n"]:
            path.write_text(malformed, encoding="ascii")
            res = subprocess.run([args.exe.resolve(), path], capture_output=True, text=True)
            assert res.returncode != 0 and not res.stdout, res
    print(f"{n} feasible cuts and {rejected} incompatible quote checks; maximum bound difference {highest:.3g}")


if __name__ == "__main__":
    main()
