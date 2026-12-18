"""Does the VIX futures curve price calendar effects, and do they matter for carry?

    python tools/vx_seasonal.py spy_gspc_vix_indices.csv vx_panel.csv

Uses the monthly contracts of vx_panel.csv (tools/vx_panel.py) and spot VIX.

- Annual seasonal of spot VIX: two annual harmonics in the trading-day
  position in the year, (rank - 1/2) / trading days in the year, so the first
  trading day of a year has the same value whatever its date; with weekday and
  holiday dummies; estimated on daily changes of log VIX over 1990-2012, before
  the futures sample.
- Holidays of a contract: weekdays that are not trading days in the 30 days
  after its expiry, the window of the options in its settlement value.
- 1. Curve shape: the curvature residual of each interior contract (its log
  price minus the linear interpolation in maturity of its neighbours), by
  expiry month, and regressed on the same residual of holidays, of an
  election dummy (September and October expiries of presidential years) and
  of the spot seasonal, with maturity-bucket dummies.
- 2. Ex post: log(settlement / future) h days before expiry on the seasonal
  and holiday changes between the two dates.
- 3. Carry: the log change of each contract from one monthly expiry to the
  next, demeaned across contracts on each date (which contract to short), on
  its roll-down (the log change if the curve, spot VIX at maturity 0, stayed
  put) and on its seasonal and holiday steps.
Standard errors are clustered by year.
"""
import bisect
import collections
import csv
import datetime as dt
import math
import sys

import numpy as np

MONTHS = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split()


def clustered(Z, y, g):
    b = np.linalg.lstsq(Z, y, rcond=None)[0]
    e = y - Z @ b
    zzi = np.linalg.pinv(Z.T @ Z)
    m = np.zeros((Z.shape[1],) * 2)
    for k in set(g):
        s = (Z[g == k] * e[g == k, None]).sum(0)
        m += np.outer(s, s)
    return b, np.sqrt(np.abs(np.diag(zzi @ m @ zzi))), e


def show(names, b, se):
    print("  " + ", ".join(f"{n} {b[i]:+.4f} (se {se[i]:.4f})" for i, n in enumerate(names)))


def main(spot_file, panel_file):
    day = dt.date.fromisoformat
    spot = []
    for r in csv.DictReader(open(spot_file)):
        try:
            spot.append((day(r["Date"]), float(r["VIX"])))
        except (ValueError, KeyError):
            pass
    tdays = [a for a, _ in spot]
    tset = set(tdays)
    spot_at = dict(spot)
    count = collections.Counter(a.year for a in tdays)
    last = tdays[-1]                                    # fill out a partial last year
    count[last.year] += sum(1 for k in range(1, (dt.date(last.year, 12, 31) - last).days + 1)
                            if (last + dt.timedelta(k)).weekday() < 5) - 1
    pos, rank = {}, collections.Counter()
    for a in tdays:
        rank[a.year] += 1
        pos[a] = (rank[a.year] - 0.5) / count[a.year]

    def u_of(d):
        return pos[tdays[max(bisect.bisect_right(tdays, d) - 1, 0)]]

    # spot seasonal, 1990-2012
    d = [(a, v) for a, v in spot if a.year <= 2012]
    n = len(d)
    y = np.log([v for _, v in d])
    u = np.array([pos[a] for a, _ in d])
    wd = np.array([a.weekday() for a, _ in d])
    gin = np.array([0] + [(d[i][0] - d[i - 1][0]).days for i in range(1, n)])
    gout = np.array([(d[i + 1][0] - d[i][0]).days for i in range(n - 1)] + [1])
    cols = [f(2 * np.pi * k * u) for k in (1, 2) for f in (np.cos, np.sin)]
    cols += [(wd == k).astype(float) for k in range(4)] + [(gout >= 4) * 1.0, (gin >= 4) * 1.0]
    dx = np.diff(np.column_stack(cols), axis=0)
    c = np.linalg.lstsq(np.column_stack([np.ones(n - 1), dx]), np.diff(y), rcond=None)[0][1:5]

    def seasonal(x):
        return sum(c[2 * k] * math.cos(2 * math.pi * (k + 1) * x) + c[2 * k + 1] * math.sin(2 * math.pi * (k + 1) * x)
                   for k in range(2))

    def s_of(d):
        return seasonal(u_of(d))

    def hol(T):
        return sum(1 for k in range(1, 31) if (T + dt.timedelta(k)).weekday() < 5 and T + dt.timedelta(k) not in tset)

    def elect(T):
        return float(T.year % 4 == 0 and T.month in (9, 10))

    print("spot seasonal (1990-2012) by month, %:", " ".join(f"{m} {100 * seasonal((i + .5) / 12):+.1f}"
                                                         for i, m in enumerate(MONTHS)))
    curve, settle = collections.defaultdict(dict), {}
    for r in csv.DictReader(open(panel_file)):
        if r["monthly"] != "1" or float(r["price"]) <= 0:
            continue
        t, T = day(r["date"]), day(r["expiry"])
        if t == T:
            settle[T] = float(r["price"])
        else:
            curve[t][T] = float(r["price"])
    print("holidays in the settlement window, mean by expiry month:",
          " ".join(f"{m} {np.mean([hol(T) for T in settle if T.month == i + 1]):.1f}" for i, m in enumerate(MONTHS)))

    # 1. curvature residuals
    rows = []
    for t, cv in curve.items():
        Ts = sorted(cv)
        for j in range(1, len(Ts) - 1):
            T0, T1, T2 = Ts[j - 1:j + 2]
            tau = [(x - t).days for x in (T0, T1, T2)]
            if tau[0] < 8 or tau[2] > 260:
                continue
            w = (tau[1] - tau[0]) / (tau[2] - tau[0])

            def curv(f):
                return f(T1) - ((1 - w) * f(T0) + w * f(T2))
            rows.append((t, T1, min(tau[1] // 30, 8), curv(lambda T: math.log(cv[T])), curv(hol), curv(elect),
                         curv(s_of)))
    g = np.array([r[0].year for r in rows])
    yy = np.array([r[3] for r in rows])
    B = np.array([[r[2] == k for k in range(9)] for r in rows], float)
    print(f"\n1. curvature residuals, {len(rows)} (date, contract) pairs")
    print(" by expiry month, %, maturity-bucket means removed (t across years):")
    raw = yy - B @ np.linalg.lstsq(B, yy, rcond=None)[0]
    line = []
    for m in range(1, 13):
        ym = [np.mean(raw[(g == k) & np.array([r[1].month == m for r in rows])])
              for k in sorted(set(g)) if any((g == k) & np.array([r[1].month == m for r in rows]))]
        line.append(f"{MONTHS[m - 1]} {100 * np.mean(ym):+.2f} (t {np.mean(ym) / (np.std(ym, ddof=1) / math.sqrt(len(ym))):+.1f})")
    print("  " + ", ".join(line))
    X = np.array([[r[4], r[5], r[6]] for r in rows])
    for k in (1, 2, 3):
        b, se, _ = clustered(np.column_stack([X[:, :k], B]), yy, g)
        show(["holidays", "election", "spot seasonal"][:k], b, se)
    oct_ = collections.defaultdict(list)
    for r, x in zip(rows, yy):
        if r[1].month == 10:
            oct_[r[1].year].append(100 * x)
    print(" October contract curvature residual by year, %:", " ".join(f"{k} {np.mean(v):+.1f}" for k, v in sorted(oct_.items())))

    # 2. ex post
    print("\n2. log(settlement / future) h days before expiry (coefficient 0: priced, 1: seasonal not priced)")
    for h in (30, 60, 120):
        Z, y2, g2 = [], [], []
        for T, s in settle.items():
            cand = [t for t in curve if T in curve[t] and abs((T - t).days - h) <= 3]
            if not cand:
                continue
            t = min(cand, key=lambda t: abs((T - t).days - h))
            Z.append([1, s_of(T) - s_of(t), hol(T)])
            y2.append(math.log(s / curve[t][T]))
            g2.append(T.year)
        b, se, _ = clustered(np.array(Z), np.array(y2), np.array(g2))
        show([f"h={h}: mean", "seasonal step", "holidays"], b, se)

    # 3. carry
    exps = sorted(settle)
    recs = []
    for t0, t1 in zip(exps, exps[1:]):
        c0 = curve.get(t0)
        if not c0 or t0 not in spot_at:
            continue
        Ts = sorted(c0)
        taus = np.array([0] + [(T - t0).days for T in Ts])
        lf = np.array([math.log(spot_at[t0])] + [math.log(c0[T]) for T in Ts])
        dl = (t1 - t0).days
        for T in Ts:
            p1 = curve.get(t1, {}).get(T)
            if T <= t1 or (T - t0).days > 260 or p1 is None:
                continue
            back = T - dt.timedelta(dl)
            recs.append((t0, math.log(p1 / c0[T]), np.interp((T - t0).days - dl, taus, lf) - math.log(c0[T]),
                         s_of(T) - s_of(back), hol(T) - hol(back)))
    A = np.array([r[1:] for r in recs])
    dates = np.array([r[0].toordinal() for r in recs])
    for k in set(dates):
        A[dates == k] -= A[dates == k].mean(0)
    g3 = np.array([r[0].year for r in recs])
    print(f"\n3. one-month log change of each contract, demeaned by date, {len(recs)} contract-months")
    for k in (1, 2, 3):
        b, se, _ = clustered(A[:, 1:1 + k], A[:, 0], g3)
        show(["roll-down", "seasonal step", "holiday step"][:k], b, se)


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
