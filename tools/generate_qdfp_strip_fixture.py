"""Generate mixed same-volatility American strips with QuantLib 1.41."""
import argparse
import csv
from pathlib import Path

import QuantLib as ql

from generate_qdfp_fixture import ASOF, make_option

MARKETS = [
    (100., 30, .04, .09, .18),
    (104., 365, .05, .05, .30),
    (98., 730, .025, 0., .45),
    (100., 90, .0496, .05, .25),
    (75., 180, 0., .05, .20),
    (103., 45, .0512, .05, .24),
]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    if ql.__version__ != "1.41":
        p.error("use QuantLib Python 1.41")
    ql.Settings.instance().evaluationDate = ASOF
    scheme = ql.QdFpAmericanEngine.accurateScheme()
    with args.output.open("w", newline="") as out:
        w = csv.writer(out, lineterminator="\n")
        w.writerow(["market","side","spot","strike","years","rate","dividend_yield","vol","qdfp_accurate"])
        for market, (s, days, r, q, vol) in enumerate(MARKETS, 1):
            for ratio in range(50, 160, 5):
                k = s*ratio/100
                for side in (1, -1):
                    row = dict(side=side,spot=s,strike=k,years=days/365,rate=r,dividend_yield=q,vol=vol)
                    ref = make_option(row, scheme).NPV()
                    w.writerow([market, *row.values(), ref])


if __name__ == "__main__":
    main()
