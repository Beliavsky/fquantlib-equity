"""Build a risvix_vix_options input from a Yahoo VIX option chain.

Prices are last trades made on one day after a cutoff time (UTC). The VIX
future for each expiry is the put-call parity forward
F = K + (C - P) exp(rT), the median over the four strikes with the smallest
|C - P|; it is printed and used to pick out-of-the-money options.

Example (docs/CALIBRATION_2026_12_18.md):
  python tools/yahoo_risvix_input.py fixtures/yahoo_vix_20261218.csv 2026-12-18 out.txt
      --expiries 2027-01-20,2027-02-17,2027-03-17,2027-04-21
      --alpha 0.751 --kappa 2.32 --indices 14.29 17.39 20.29 22.32
"""
import argparse
import datetime as dt
import math

import pandas as pd


def parity_forward(x, T, rate):
    c = x[x.option_type == "call"].set_index("strike").lastPrice
    p = x[x.option_type == "put"].set_index("strike").lastPrice
    both = sorted(set(c.index) & set(p.index))
    near = sorted(both, key=lambda k: abs(c[k] - p[k]))[:4]
    return float(pd.Series([k + (c[k] - p[k]) * math.exp(rate * T) for k in near]).median()), near


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("chain")
    ap.add_argument("day", help="trade date YYYY-MM-DD")
    ap.add_argument("out")
    ap.add_argument("--expiries", required=True, help="comma-separated YYYY-MM-DD")
    ap.add_argument("--alpha", type=float, required=True)
    ap.add_argument("--kappa", type=float, required=True)
    ap.add_argument("--indices", type=float, nargs=4, required=True, metavar=("VIX9D", "VIX", "VIX3M", "VIX6M"))
    ap.add_argument("--rate", type=float, default=0.043)
    ap.add_argument("--cutoff", default="20:00", help="earliest last-trade time, HH:MM UTC")
    ap.add_argument("--min-volume", type=float, default=20)
    ap.add_argument("--min-price", type=float, default=0.05)
    ap.add_argument("--strike-range", type=float, nargs=2, default=[0.75, 2.5], metavar=("LO", "HI"),
                    help="strikes kept, as multiples of the forward")
    ap.add_argument("--start", default="0.4 0.2 1.5 0.025")
    ap.add_argument("--lower", default="0.02 0.005 0.0 0.002")
    ap.add_argument("--upper", default="5.0 3.0 30.0 0.3")
    a = ap.parse_args()

    d = pd.read_csv(a.chain)
    d = d[(d.lastTradeDate.str[:10] == a.day) & (d.lastTradeDate.str[11:16] >= a.cutoff)]
    t0 = dt.date.fromisoformat(a.day)
    lines, nsl = [], 0
    for e in a.expiries.split(","):
        x = d[d.expiration == e]
        T = ((dt.date.fromisoformat(e) - t0).days - 0.3) / 365  # morning settlement
        F, near = parity_forward(x, T, a.rate)
        sel = x[(x.volume >= a.min_volume) & (x.lastPrice >= a.min_price)
                & (x.strike >= a.strike_range[0] * F) & (x.strike <= a.strike_range[1] * F)]
        sel = sel[((sel.option_type == "put") & (sel.strike < F)) | ((sel.option_type == "call") & (sel.strike >= F))]
        sel = sel.sort_values("strike")
        print(f"{e} T={T:.5f} parity forward {F:.3f} from strikes {near}; {len(sel)} options")
        lines.append(f"{T:.5f} {a.rate} {len(sel)}")
        for _, r in sel.iterrows():
            lines.append(f"{1 if r.option_type == 'call' else -1} {r.strike:g} {r.lastPrice:g}")
        nsl += 1
    with open(a.out, "w", newline="\n") as f:
        f.write(f"{a.alpha:g} {a.kappa:g}\nindices " + " ".join(f"{v:g}" for v in a.indices) + "\n")
        f.write(f"start {a.start}\nlower {a.lower}\nupper {a.upper}\n")
        f.write(f"vix_options {nsl}\n" + "\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
