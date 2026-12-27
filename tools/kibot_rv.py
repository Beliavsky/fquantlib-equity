"""Daily realized measures of a futures root from Kibot 15-minute bars.

usage: python tools/kibot_rv.py ROOT [ROOT ...] [--dir c:/data/kibot/15_minute]
                                [--out c:/data/kibot_rv]

Reads the per-contract files ROOT{month letter}{yy}.txt (lines
MM/DD/YYYY,HH:MM,open,high,low,close,volume; times in ET, the bar's start).
A bar at or after 18:00 belongs to the next day's session (CME Globex), so
Sunday evening trades count for Monday. For each date the contract used is
the one with the largest volume on the previous trading date (no look-ahead
in the choice) among the three nearest deliveries that trade on both dates
(a far contract's file can hold another market's prices, as CLZ22 does in
2015). Its bar returns, close to
close, start from the previous date's last close, so they sum to the daily
return and contain no roll jump. Writes ROOT.csv with columns

  date, contract, ret, open, high, low, close, prev_close, volume, nbars,
  rv, bv, rsn, rsp, rq

rv = sum r^2; bv = (pi/2) n/(n-1) sum |r_i| |r_{i-1}| (bipower variation);
rsn, rsp = sum r^2 over negative and positive r (realized semivariances);
rq = (n/3) sum r^4 (realized quarticity), with r the n bar returns of the
day including the first (gap) return. Licensed data: the output belongs
outside the repository.
"""
import argparse
import math
import os
import re
from collections import defaultdict

MONTHS = "FGHJKMNQUVXZ"


def read_contract(path):
    """dict date -> list of (time, o, h, l, c, v) in session order."""
    days = defaultdict(list)
    with open(path, encoding="utf-8") as f:
        for line in f:
            p = line.strip().split(",")
            if len(p) < 7:
                continue
            mm, dd, yy = p[0].split("/")
            hh, mi = p[1].split(":")
            t = int(hh) * 60 + int(mi)
            y, m, d = int(yy), int(mm), int(dd)
            if t >= 18 * 60:              # evening bar: next calendar day's session
                y, m, d = next_day(y, m, d)
                t -= 24 * 60
            try:
                o, h, l, c, v = map(float, p[2:7])
            except ValueError:
                continue
            if min(o, h, l, c) <= 0:
                continue
            days["%04d-%02d-%02d" % (y, m, d)].append((t, o, h, l, c, v))
    for k in days:
        days[k].sort()
    return days


def next_day(y, m, d):
    dim = [31, 29 if (y % 4 == 0 and (y % 100 != 0 or y % 400 == 0)) else 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
    d += 1
    if d > dim[m - 1]:
        d = 1
        m += 1
        if m > 12:
            m = 1
            y += 1
    return y, m, d


def delivery(code):
    """sort key of a contract code ROOT{month}{yy}: (year, month)."""
    yy = int(code[-2:])
    return (1900 + yy if yy >= 90 else 2000 + yy, MONTHS.index(code[-3]))


def measures(bars, prev_close):
    closes = [prev_close] + [b[4] for b in bars]
    r = [math.log(closes[i + 1] / closes[i]) for i in range(len(bars))]
    n = len(r)
    rv = sum(x * x for x in r)
    bv = (math.pi / 2) * (n / (n - 1)) * sum(abs(r[i]) * abs(r[i - 1]) for i in range(1, n)) if n > 1 else rv
    rsn = sum(x * x for x in r if x < 0)
    rsp = rv - rsn
    rq = (n / 3) * sum(x ** 4 for x in r)
    return rv, bv, rsn, rsp, rq


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("roots", nargs="+")
    ap.add_argument("--dir", default="c:/data/kibot/15_minute")
    ap.add_argument("--out", default="c:/data/kibot_rv")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    files = os.listdir(a.dir)
    for root in a.roots:
        pat = re.compile("^" + re.escape(root) + "[" + MONTHS + r"](\d\d)\.txt$")
        con = {}
        for fn in files:
            if pat.match(fn):
                con[fn[:-4]] = read_contract(os.path.join(a.dir, fn))
        if not con:
            print(root, "no contract files")
            continue
        dates = sorted({d for c in con.values() for d in c})
        vol = {c: {d: sum(b[5] for b in bars) for d, bars in days.items()} for c, days in con.items()}
        rows = []
        for i in range(1, len(dates)):
            dp, d = dates[i - 1], dates[i]
            cands = sorted((c for c in con if dp in con[c] and d in con[c]), key=delivery)[:3]
            if not cands:
                continue
            c = max(cands, key=lambda k: vol[k][dp])
            bars = con[c][d]
            pc = con[c][dp][-1][4]
            rv, bv, rsn, rsp, rq = measures(bars, pc)
            cl = bars[-1][4]
            rows.append((d, c, math.log(cl / pc), bars[0][1], max(b[2] for b in bars), min(b[3] for b in bars), cl,
                         pc, vol[c][d], len(bars), rv, bv, rsn, rsp, rq))
        out = os.path.join(a.out, root + ".csv")
        with open(out, "w", encoding="utf-8", newline="\n") as f:
            f.write("date,contract,ret,open,high,low,close,prev_close,volume,nbars,rv,bv,rsn,rsp,rq\n")
            for r in rows:
                f.write("%s,%s,%.10g,%.10g,%.10g,%.10g,%.10g,%.10g,%.0f,%d,%.6e,%.6e,%.6e,%.6e,%.6e\n" % r)
        print(root, len(con), "contracts,", len(rows), "dates", rows[0][0] if rows else "", "to",
              rows[-1][0] if rows else "", "->", out)


if __name__ == "__main__":
    main()
