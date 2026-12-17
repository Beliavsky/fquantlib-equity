"""Build one daily panel of Cboe VIX futures (VX) from the per-contract CSV
files Cboe publishes (VX_YYYY-MM-DD.csv, the date being the final settlement
date), for vix_futures_history.

Usage: python tools/vx_panel.py DIRECTORY [OUTPUT]   (default vx_panel.csv)

Output columns:
  date, expiry, monthly, days, price, open, high, low, close, volume,
  open_interest
- price is Settle, or Close where Settle is 0 (Cboe's 2013 files);
  rows with neither are dropped.
- days counts calendar days from date to expiry.
- monthly is 1 for the standard monthly contract: its expiry is 30 days
  (29 to 31 for holidays) before the third Friday of the next month;
  otherwise 0 (weeklies).
- open, high, low, close and volume are kept as given (0 when there was no
  trade; Settle is then a Cboe mark).
"""
import csv
import datetime as dt
import glob
import os
import sys


def third_friday(year, month):
    d = dt.date(year, month, 15)
    return d + dt.timedelta(days=(4 - d.weekday()) % 7)


def is_monthly(expiry):
    nxt = expiry + dt.timedelta(days=30)
    for y, m in ((nxt.year, nxt.month), (expiry.year, expiry.month)):
        if 29 <= (third_friday(y, m) - expiry).days <= 31:
            return 1
    return 0


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    out = sys.argv[2] if len(sys.argv) > 2 else "vx_panel.csv"
    rows = []
    for path in sorted(glob.glob(os.path.join(sys.argv[1], "VX_*.csv"))):
        expiry = dt.date.fromisoformat(os.path.basename(path)[3:13])
        monthly = is_monthly(expiry)
        with open(path, newline="") as f:
            for r in csv.DictReader(f):
                try:
                    date = dt.date.fromisoformat(r["Trade Date"].strip())
                    settle = float(r["Settle"])
                    o, h, l, c = (float(r[k]) for k in ("Open", "High", "Low", "Close"))
                    vol = int(float(r["Total Volume"]))
                    oi = int(float(r["Open Interest"]))
                except (KeyError, ValueError):
                    continue
                price = settle if settle > 0 else c
                if price <= 0 or date > expiry:
                    continue
                rows.append((date, expiry, monthly, (expiry - date).days, price, o, h, l, c, vol, oi))
    rows.sort()
    with open(out, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["date", "expiry", "monthly", "days", "price", "open", "high", "low", "close", "volume",
                    "open_interest"])
        for r in rows:
            w.writerow([r[0].isoformat(), r[1].isoformat(), r[2], r[3], f"{r[4]:.4f}"]
                       + [f"{x:.4f}" for x in r[5:9]] + [r[9], r[10]])
    print(f"{len(rows)} rows, {len({r[1] for r in rows})} contracts "
          f"({len({r[1] for r in rows if r[2]})} monthly), {rows[0][0]} to {rows[-1][0]} -> {out}")


if __name__ == "__main__":
    main()
