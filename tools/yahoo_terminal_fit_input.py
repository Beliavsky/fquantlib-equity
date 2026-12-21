"""Build a terminal_dist_fit input from a Yahoo option chain.

Prices are last trades made on one day after a cutoff time (UTC). Each
expiry's forward is the put-call parity forward F = K + (C - P) exp(rT), the
median over the four strikes with the smallest |C - P|. Out-of-the-money
options (puts below F, calls at or above) with enough volume and price, and
strikes inside a band around F, are kept.

Examples (docs/TERMINAL_DIST.md):
  python tools/yahoo_terminal_fit_input.py fixtures/yahoo_spx_20261218.csv 2026-12-18 out.txt
      --expiries 2027-01-15,2027-02-19,2027-03-19 --root SPX --am --strike-range 0.7 1.12 --min-volume 5
  python tools/yahoo_terminal_fit_input.py fixtures/yahoo_vix_20261218.csv 2026-12-18 out.txt
      --expiries 2027-01-20,2027-02-17,2027-03-17,2027-04-21 --am
"""
import argparse
import datetime as dt
import math

import numpy as np
import pandas as pd


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("chain")
    ap.add_argument("day", help="trade date YYYY-MM-DD")
    ap.add_argument("out")
    ap.add_argument("--expiries", required=True, help="comma-separated YYYY-MM-DD")
    ap.add_argument("--families", default="all", help="families line of the input")
    ap.add_argument("--root", help="keep contracts whose symbol starts with this root followed by a digit (SPX, SPXW)")
    ap.add_argument("--am", action="store_true", help="morning settlement: maturity (days - 0.3)/365")
    ap.add_argument("--rate", type=float, default=0.043)
    ap.add_argument("--cutoff", default="20:00", help="earliest last-trade time, HH:MM UTC")
    ap.add_argument("--min-volume", type=float, default=20)
    ap.add_argument("--min-price", type=float, default=0.05)
    ap.add_argument("--strike-range", type=float, nargs=2, default=[0.75, 2.5], metavar=("LO", "HI"),
                    help="strikes kept, as multiples of the forward")
    a = ap.parse_args()

    d = pd.read_csv(a.chain)
    d = d[(d.lastTradeDate.str[:10] == a.day) & (d.lastTradeDate.str[11:16] >= a.cutoff)]
    if a.root:
        d = d[d.contractSymbol.str.match(a.root + r"\d")]
    t0 = dt.date.fromisoformat(a.day)
    out = [f"families {a.families}"]
    exps = a.expiries.split(",")
    out.append(f"slices {len(exps)}")
    for e in exps:
        x = d[d.expiration == e]
        T = ((dt.date.fromisoformat(e) - t0).days - (0.3 if a.am else 0.0)) / 365
        c = x[x.option_type == "call"].groupby("strike").lastPrice.last()
        p = x[x.option_type == "put"].groupby("strike").lastPrice.last()
        near = sorted(set(c.index) & set(p.index), key=lambda k: abs(c[k] - p[k]))[:4]
        F = float(np.median([k + (c[k] - p[k]) * math.exp(a.rate * T) for k in near]))
        sel = x[(x.volume >= a.min_volume) & (x.lastPrice >= a.min_price)
                & (x.strike >= a.strike_range[0] * F) & (x.strike <= a.strike_range[1] * F)]
        sel = sel[((sel.option_type == "put") & (sel.strike < F)) | ((sel.option_type == "call") & (sel.strike >= F))]
        sel = sel.sort_values("strike").drop_duplicates(["strike", "option_type"], keep="last")
        print(f"{e} T={T:.5f} forward {F:.3f}; {len(sel)} options")
        out.append(f"{T:.5f} {a.rate} {F:.4f} {len(sel)}")
        out += [f"{1 if r.option_type == 'call' else -1} {r.strike:g} {r.lastPrice:g}" for _, r in sel.iterrows()]
    with open(a.out, "w", newline="\n") as f:
        f.write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
