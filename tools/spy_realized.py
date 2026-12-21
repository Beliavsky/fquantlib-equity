"""Daily realized measures of SPY variance from 1-minute bars (regular hours).

    python tools/spy_realized.py bars.csv spy_rv.csv

bars.csv: Databento 1-minute OHLCV with columns ts_event (UTC), open, high,
low, close, volume; bars may be missing (no trades in that minute).
For each New York trading day with bars between 09:30 and 16:00, the price
path is the 09:30 bar's open, then each minute's close carried forward to a
full 1-minute grid (390 points on a full day, fewer on half days). Output
columns, all on the open-to-close session (overnight excluded):

    date      YYYY-MM-DD
    nbar      bars present in the session
    maxgap    longest stretch without a bar, minutes
    rv1       sum of squared 1-minute log returns
    rv5       5-minute realized variance, averaged over the 5 grid offsets
    rk        realized kernel, Parzen weights, on 1-minute returns, with
              the bandwidth of Barndorff-Nielsen, Hansen, Lunde and Shephard
              (2009, "Realized kernels in practice"): H = c xi^(4/5) n^(3/5),
              c = 3.5134, xi^2 = omega^2 / IV, omega^2 = rv1 / (2 n) and IV
              from the 20-minute subsampled RV
    oc        open-to-close log return

Variances are daily, in decimals (not annualized).
"""
import sys

import numpy as np
import pandas as pd


def parzen(x):
    x = np.abs(x)
    return np.where(x <= 0.5, 1 - 6 * x**2 + 6 * x**3, np.where(x <= 1, 2 * (1 - x) ** 3, 0.0))


def subsampled_rv(p, k):
    """Average over the k offsets of the RV on a k-minute grid."""
    vals = []
    for s in range(k):
        q = p[s::k]
        if s > 0:
            q = np.concatenate(([p[0]], q))
        if q[-1] != p[-1]:
            q = np.concatenate((q, [p[-1]]))
        vals.append(np.sum(np.diff(np.log(q)) ** 2))
    return float(np.mean(vals))


def kernel(r, iv):
    n = len(r)
    rv1 = float(np.sum(r**2))
    omega2 = rv1 / (2 * n)
    xi = np.sqrt(omega2 / iv) if iv > 0 else 0.0
    h = max(1, int(np.ceil(3.5134 * xi**0.8 * n**0.6)))
    k = rv1
    for j in range(1, h + 1):
        k += 2 * parzen(j / (h + 1)) * float(np.dot(r[j:], r[:-j]))
    return k, h


def main(src, dst):
    d = pd.read_csv(src, usecols=["ts_event", "open", "close"])
    t = pd.to_datetime(d["ts_event"], utc=True).dt.tz_convert("America/New_York")
    d["t"] = t
    d["date"] = t.dt.strftime("%Y-%m-%d")
    d["minute"] = t.dt.hour * 60 + t.dt.minute - (9 * 60 + 30)
    d = d[(d["minute"] >= 0) & (d["minute"] < 390)].sort_values("t")
    rows = []
    for day, g in d.groupby("date"):
        # half days close at 13:00 (minute 210); later bars are extended hours
        last = 210 if (g["minute"] >= 210).sum() < 100 else 390
        g = g[g["minute"] < last]
        grid = np.full(last + 1, np.nan)
        grid[0] = g["open"].iloc[0] if g["minute"].iloc[0] == 0 else g["close"].iloc[0]
        for m, c in zip(g["minute"].to_numpy(), g["close"].to_numpy()):
            if m + 1 <= last:
                grid[m + 1] = c
        p = pd.Series(grid).ffill().to_numpy()
        r = np.diff(np.log(p))
        iv = subsampled_rv(p, 20)
        rk, _ = kernel(r, iv)
        mins = np.sort(g["minute"].to_numpy())
        maxgap = int(np.max(np.diff(np.concatenate(([-1], mins, [last])))) - 1)
        rows.append((day, len(g), maxgap, float(np.sum(r**2)), subsampled_rv(p, 5), max(rk, 1e-12),
                     float(np.log(p[-1] / p[0]))))
    with open(dst, "w", encoding="utf-8", newline="\n") as f:
        f.write("date,nbar,maxgap,rv1,rv5,rk,oc\n")
        for row in rows:
            f.write("%s,%d,%d,%.6e,%.6e,%.6e,%.6e\n" % row)
    print(f"{len(rows)} days {rows[0][0]} to {rows[-1][0]} -> {dst}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], sys.argv[2])
