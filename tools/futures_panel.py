"""Build a futures panel for schwartz97_fit from a file of prices by tenor.

usage:
  python tools/futures_panel.py c:/python/liquids/contracts/unadjusted/CL.csv out.txt
      [--tenors 1,3,5,7,9] [--weekly | --daily] [--rates irx.csv] [--start 1990-01-01]

The input has a Date column, prices SYM1..SYMn (n-th nearby contract) and
contract symbols sym1..symn (e.g. CLH26 or C_H26: root, month code, 2-digit
year).
For each contract the script computes
  tau  years from the date to the last trading day (calendar days / 365.25),
  tdel the middle of the delivery month as a decimal year (for seasonality).
Last trading days follow the exchange rules below on a weekday calendar (no
holidays, so they can be a day or two off):
  CL  3 business days before the 25th of the prior month (from the business
      day before the 25th if the 25th is not one);
  NG  3 business days before the first day of the delivery month;
  CO  last business day of the second month before delivery (from the
      March 2016 contract; before, the business day before the 15th day
      prior to the delivery month);
  HO, HU, XB  last business day of the prior month;
  GC, SI, HG, PL, PA  third-to-last business day of the delivery month;
  C, S, W, KW, BO, SM  business day before the 15th of the delivery month;
  CC  11 business days before the last business day of the delivery month;
  KC  8 business days before the last business day of the delivery month;
  CT  17 business days before the end of the delivery month;
  SB  last business day of the prior month;
  QS  2 business days before the 14th of the delivery month;
  LC  last business day of the delivery month;
  LH  10th business day of the delivery month;
  FC  last Thursday of the delivery month;
  other roots  the 20th of the prior month (approximate; a warning is printed).
Non-positive prices (CL in April 2020) and contracts at or past their last
trading day are written as nan.

Output, one line per date (weekly: Wednesdays, or the last trading day of
the week before Thursday if Wednesday is missing):
  date  t  r  tau_1 tdel_1 F_1  ...  tau_m tdel_m F_m
t is the date as a decimal year and r the short rate (continuously
compounded) from --rates, or nan. --rates is a CSV of date,close of the
13-week T-bill discount yield in percent (Yahoo ^IRX); --fetch-irx PATH
downloads it with yfinance and saves it to PATH.

--ohlc DIR PATH also writes PATH, aligned line by line with the panel:
  date  O_1 H_1 L_1 C_1  ...  O_m H_m L_m C_m
from the per-contract files DIR/SYM.csv (columns date, PX_OPEN, PX_HIGH,
PX_LOW, PX_LAST; one-letter roots padded, e.g. C_Z10.csv), nan where the
file, the date or a field is missing, or where PX_LAST differs from the
panel price by more than 0.5% (a different contract under a reused
two-digit year).

The panel is derived from the input; keep it outside the repository when the
input is licensed data.
"""
import argparse
import os
import datetime as dt
import math
import re
import sys

import numpy as np
import pandas as pd

MONTHS = {c: i + 1 for i, c in enumerate("FGHJKMNQUVXZ")}


def is_bd(d):
    return d.weekday() < 5


def back_bd(d, n):
    """n business days before d."""
    while n > 0:
        d -= dt.timedelta(days=1)
        if is_bd(d):
            n -= 1
    return d


def last_bd(year, month):
    d = dt.date(year + month // 12, month % 12 + 1, 1) - dt.timedelta(days=1)
    while not is_bd(d):
        d -= dt.timedelta(days=1)
    return d


def prior(year, month, k=1):
    m = month - k
    while m < 1:
        m += 12
        year -= 1
    return year, m


def last_trade(root, year, month):
    if root == "CL":
        y, m = prior(year, month)
        d = dt.date(y, m, 25)
        while not is_bd(d):
            d -= dt.timedelta(days=1)
        return back_bd(d, 3)
    if root == "NG":
        return back_bd(dt.date(year, month, 1), 3)
    if root == "CO":
        if year*12 + month < 2016*12 + 3:
            # before the March 2016 contract: the business day before the
            # 15th day prior to the first day of the delivery month
            return back_bd(dt.date(year, month, 1) - dt.timedelta(days=15), 1)
        return last_bd(*prior(year, month, 2))
    if root in ("HO", "HU", "XB"):
        return last_bd(*prior(year, month))
    if root in ("GC", "SI", "HG", "PL", "PA"):
        return back_bd(last_bd(year, month) + dt.timedelta(days=1), 3)
    if root in ("C", "S", "W", "KW", "BO", "SM"):
        return back_bd(dt.date(year, month, 15), 1)
    if root == "CC":
        return back_bd(last_bd(year, month), 11)
    if root == "KC":
        return back_bd(last_bd(year, month), 8)
    if root == "CT":
        return back_bd(last_bd(year, month) + dt.timedelta(days=1), 17)
    if root == "SB":
        return last_bd(*prior(year, month))
    if root == "QS":
        return back_bd(dt.date(year, month, 14), 2)
    if root == "LC":
        return last_bd(year, month)
    if root == "LH":
        d = dt.date(year, month, 1) - dt.timedelta(days=1)
        n = 10
        while n > 0:
            d += dt.timedelta(days=1)
            if is_bd(d):
                n -= 1
        return d
    if root == "FC":
        d = dt.date(year + month // 12, month % 12 + 1, 1) - dt.timedelta(days=1)
        while d.weekday() != 3:
            d -= dt.timedelta(days=1)
        return d
    y, m = prior(year, month)
    return dt.date(y, m, 20)


def parse_symbol(s):
    """CLH26 or C_H26 (one-letter roots are padded) -> ('CL', 26, 3)."""
    m = re.fullmatch(r"([A-Z]+?)_?([FGHJKMNQUVXZ])(\d{2})", s)
    if not m:
        return None
    return m.group(1), int(m.group(3)), MONTHS[m.group(2)]


def decimal_year(d):
    y0 = dt.date(d.year, 1, 1)
    return d.year + (d - y0).days / ((dt.date(d.year + 1, 1, 1) - y0).days)


def load_rates(path):
    r = pd.read_csv(path, parse_dates=["date"]).set_index("date")["close"].astype(float)
    d = r / 100.0
    # 13-week discount yield -> continuously compounded rate over 91 days
    cc = -np.log(1.0 - d * 91.0 / 360.0) / (91.0 / 365.0)
    return cc.dropna()


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("prices")
    ap.add_argument("out")
    ap.add_argument("--tenors", default="1,3,5,7,9", help="comma-separated nearby numbers")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--weekly", action="store_true", default=True)
    g.add_argument("--daily", action="store_true")
    ap.add_argument("--start", default=None, help="first date YYYY-MM-DD")
    ap.add_argument("--end", default=None, help="last date YYYY-MM-DD")
    ap.add_argument("--rates", default=None, help="CSV date,close of ^IRX (percent)")
    ap.add_argument("--fetch-irx", default=None, metavar="PATH", help="download ^IRX history to PATH and use it")
    ap.add_argument("--ohlc", nargs=2, default=None, metavar=("DIR", "PATH"),
                    help="per-contract OHLC files and the aligned OHLC output")
    a = ap.parse_args()

    tenors = [int(x) for x in a.tenors.split(",")]
    df = pd.read_csv(a.prices, parse_dates=["Date"])
    df = df.sort_values("Date").reset_index(drop=True)
    if a.start:
        df = df[df.Date >= pd.Timestamp(a.start)]
    if a.end:
        df = df[df.Date <= pd.Timestamp(a.end)]
    pcols = [c for c in df.columns if re.fullmatch(r"[A-Z]+\d+", c) and not c.startswith("sym")]
    root = re.match(r"[A-Z]+", pcols[0]).group(0)
    if root not in ("CL", "NG", "CO", "HO", "HU", "XB", "GC", "SI", "HG", "PL", "PA", "C", "S", "W", "KW", "BO", "SM",
                    "CC", "KC", "CT", "SB", "QS", "LC", "LH", "FC"):
        print(f"warning: no last-trading-day rule for {root}; using the 20th of the prior month", file=sys.stderr)

    if not a.daily:
        wk = df.Date.dt.isocalendar()
        df = df.assign(_y=wk.year.values, _w=wk.week.values, _d=df.Date.dt.weekday.values)
        df = df[df._d <= 2].groupby(["_y", "_w"], as_index=False).last()

    rates = None
    if a.fetch_irx:
        import yfinance as yf
        h = yf.Ticker("^IRX").history(period="max", auto_adjust=False)
        h.index = h.index.tz_localize(None).normalize()
        pd.DataFrame({"date": h.index.date, "close": h["Close"].values}).to_csv(
            a.fetch_irx, index=False, lineterminator="\n")
        a.rates = a.fetch_irx
    if a.rates:
        rates = load_rates(a.rates)

    cache = {}
    nbad = 0
    lines = []
    olines = []
    ofiles = {}
    nmis = nchk = 0

    def ohlc_row(sym, d, f):
        """O, H, L, C of contract sym on date d from its Bloomberg file, or nans."""
        nonlocal nmis, nchk
        if sym not in ofiles:
            fn = os.path.join(a.ohlc[0], sym + ".csv")
            if os.path.exists(fn):
                t = pd.read_csv(fn, na_values=["NA"])
                t.index = pd.to_datetime(t["date"]).dt.date
                ofiles[sym] = t[~t.index.duplicated()]
            else:
                ofiles[sym] = None
        t = ofiles[sym]
        if t is None or d not in t.index:
            return [math.nan] * 4
        r = t.loc[d]
        v = [float(r[c]) for c in ("PX_OPEN", "PX_HIGH", "PX_LOW", "PX_LAST")]
        if v[3] == v[3]:
            nchk += 1
            if abs(v[3] - f) > 0.005 * abs(f):
                nmis += 1
                return [math.nan] * 4
        return v
    for _, row in df.iterrows():
        d = row.Date.date()
        fields = [d.isoformat(), f"{decimal_year(d):.6f}"]
        if rates is not None:
            rr = rates[:row.Date]
            fields.append(f"{rr.iloc[-1]:.6f}" if len(rr) and (row.Date - rr.index[-1]).days <= 10 else "nan")
        else:
            fields.append("nan")
        nok = 0
        ofields = [d.isoformat()]
        for k in tenors:
            p = row.get(f"{root}{k}")
            s = row.get(f"sym{k}")
            tau = tdel = f = math.nan
            if isinstance(s, str) and p == p:
                ps = parse_symbol(s)
                if ps:
                    yy = 2000 + ps[1] if 2000 + ps[1] - d.year < 50 else 1900 + ps[1]
                    if yy - d.year < -50:
                        yy += 100
                    key = (yy, ps[2])
                    if key not in cache:
                        cache[key] = last_trade(root, yy, ps[2])
                    lt = cache[key]
                    tau = (lt - d).days / 365.25
                    tdel = yy + (ps[2] - 0.5) / 12.0
                    f = float(p)
                    if tau <= 0 or f <= 0:
                        nbad += 1
                        tau = tdel = f = math.nan
            if f == f:
                nok += 1
            fields += [f"{tau:.6f}", f"{tdel:.4f}", f"{f:.6g}"]
            if a.ohlc:
                ov = ohlc_row(s, d, f) if f == f else [math.nan] * 4
                ofields += [f"{x:.6g}" for x in ov]
        if nok:
            lines.append(" ".join(fields))
            olines.append(" ".join(ofields))
    with open(a.out, "w", encoding="utf-8", newline="\n") as fo:
        fo.write(f"# {root} tenors {' '.join(map(str, tenors))} {'daily' if a.daily else 'weekly'}"
                 f" rates {'yes' if rates is not None else 'no'}\n")
        fo.write("\n".join(lines) + "\n")
    print(f"wrote {a.out}: {len(lines)} dates, {len(tenors)} tenors, {nbad} contracts dropped (expired or price <= 0)")
    if a.ohlc:
        with open(a.ohlc[1], "w", encoding="utf-8", newline="\n") as fo:
            fo.write(f"# {root} tenors {' '.join(map(str, tenors))} ohlc\n")
            fo.write("\n".join(olines) + "\n")
        print(f"wrote {a.ohlc[1]}: {nchk} closes checked, {nmis} differing from the panel by more than 0.5% (set to nan)")


if __name__ == "__main__":
    main()
