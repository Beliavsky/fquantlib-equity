"""Build a vix_joint_fit input from Yahoo SPX and VIX option chains.

Prices are last trades made on one day after a cutoff time (UTC). Forwards
come from put-call parity, F = K + (C - P) exp(rT), the median over the four
strikes with the smallest |C - P|:
  - SPX: the dividend yield of each slice is r - log(F/S)/T;
  - VIX: the parity forwards stand in for VIX futures (Yahoo has none).
SPX strikes are placed at F exp(sd z), z from -2.5 to 1.2 in 9 steps,
sd = vol sqrt(T), rounded to 25, and matched to the nearest traded strike
within 30; out-of-the-money sides only. VIX options are the listed strikes
that traded with volume >= 20 and price >= 0.05.
The model lines (start, lower, upper, weights) are copied from --tail.

Example (docs/CALIBRATION_2026_12_18.md):
  python tools/yahoo_vix_joint_input.py fixtures/yahoo_spx_20261218.csv
      fixtures/yahoo_vix_20261218.csv 2026-12-18 out.txt --spot 7301.33 --tail heston_lines.txt
"""
import argparse
import datetime as dt
import math

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("spx_chain")
    ap.add_argument("vix_chain")
    ap.add_argument("day", help="trade date YYYY-MM-DD")
    ap.add_argument("out")
    ap.add_argument("--spot", type=float, required=True, help="SPX close on day")
    ap.add_argument("--rate", type=float, default=0.043)
    ap.add_argument("--cutoff", default="20:00", help="earliest last-trade time, HH:MM UTC")
    ap.add_argument("--spx-expiries", default="2027-01-15,2027-02-19,2027-03-19")
    ap.add_argument("--vix-futures", default="2027-01-20,2027-02-17,2027-03-17,2027-04-21")
    ap.add_argument("--vix-options", default="2027-01-20,2027-02-17", help="subset of --vix-futures")
    ap.add_argument("--vix-strikes", default="16,17,18,19,21,23,26,30,35,40")
    ap.add_argument("--vol", type=float, default=0.15, help="vol that spaces the SPX strikes")
    ap.add_argument("--tail", help="file with start/lower/upper/weights lines to append")
    a = ap.parse_args()

    t0 = dt.date.fromisoformat(a.day)
    rate = a.rate

    def late(f):
        d = pd.read_csv(f)
        return d[(d.lastTradeDate.str[:10] == a.day) & (d.lastTradeDate.str[11:16] >= a.cutoff)]

    def tyears(e, am):
        return ((dt.date.fromisoformat(e) - t0).days - (0.3 if am else 0.0)) / 365

    def forward(x, T):
        c = x[x.option_type == "call"].groupby("strike").lastPrice.last()
        p = x[x.option_type == "put"].groupby("strike").lastPrice.last()
        both = sorted(set(c.index) & set(p.index), key=lambda k: abs(c[k] - p[k]))[:4]
        return float(np.median([k + (c[k] - p[k]) * math.exp(rate * T) for k in both]))

    def pick(x, F, ks, tol):
        rows = []
        for k in ks:
            side = "put" if k < F else "call"
            y = x[(x.option_type == side) & (abs(x.strike - k) <= tol)]
            y = y.iloc[(y.strike - k).abs().argsort()] if len(y) else y
            if len(y) and y.iloc[0].strike not in [r[1] for r in rows]:
                r = y.iloc[0]
                rows.append((1 if side == "call" else -1, r.strike, r.lastPrice))
        return rows

    s, v = late(a.spx_chain), late(a.vix_chain)
    spx_exp = a.spx_expiries.split(",")
    L = [f"spx {len(spx_exp)}"]
    for e in spx_exp:
        x = s[(s.expiration == e) & (s.volume >= 5)]
        T = tyears(e, False)
        F = forward(x, T)
        q = rate - math.log(F / a.spot) / T
        sd = a.vol * math.sqrt(T)
        ks = [round(F * math.exp(sd * z) / 25) * 25 for z in np.linspace(-2.5, 1.2, 9)]
        rows = pick(x, F, ks, 30)
        print(f"SPX {e} T={T:.4f} F={F:.1f} q={q:.4f} {len(rows)} options")
        L.append(f"{a.spot} {T:.5f} {rate} {q:.5f} {len(rows)}")
        L += [f"{c} {k:g} {p:g}" for c, k, p in rows]
    vix_ks = [float(k) for k in a.vix_strikes.split(",")]
    opt_exp = a.vix_options.split(",")
    fut, opt = [], []
    for e in a.vix_futures.split(","):
        x = v[v.expiration == e]
        T = tyears(e, True)  # morning settlement
        F = forward(x, T)
        fut.append(f"{T:.5f} {F:.3f}")
        if e in opt_exp:
            x = x[(x.volume >= 20) & (x.lastPrice >= 0.05)]
            rows = pick(x, F, vix_ks, 0.01)
            opt.append(f"{T:.5f} {rate} {F:.3f} {len(rows)}")
            opt += [f"{c} {k:g} {p:g}" for c, k, p in rows]
        print(f"VIX {e} T={T:.4f} F={F:.3f}")
    L.append(f"vix_futures {len(fut)}")
    L += fut
    L.append(f"vix_options {len(opt_exp)}")
    L += opt
    with open(a.out, "w", newline="\n") as f:
        f.write("\n".join(L) + "\n")
        if a.tail:
            with open(a.tail) as t:
                f.write(t.read())


if __name__ == "__main__":
    main()
