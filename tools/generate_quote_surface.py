"""Generate a three-expiry smile and grid with QuantLib 1.41 Black prices."""
import csv
from datetime import date, timedelta
from math import exp, sqrt
from pathlib import Path

import QuantLib as ql

assert ql.__version__ == "1.41", ql.__version__
fix = Path(__file__).resolve().parents[1] / "fixtures"
asof = date(2024, 2, 28)
days = (91, 182, 365)
coord = (-.12, -.06, -.01, .045, .12)
curve = [(asof+timedelta(d), exp(-(.032+.01*d/365)*d/365)) for d in days]


def write(name, header, rows):
    with (fix / name).open("w", newline="") as file:
        out = csv.writer(file, lineterminator="\n")
        out.writerow(header)
        out.writerows(rows)


write("example_surface_rates.csv", ("date", "discount"), curve)
quotes = []
refs = []
for d, (expiry, discount) in zip(days, curve):
    t = d/365
    forward = 100*exp(-(.012+.009*t)*t)/discount
    for x in coord:
        strike = forward*exp(x)
        sigma = .20+.025*t-.08*x+.09*x*x
        c = ql.blackFormula(ql.Option.Call, strike, forward, sigma*sqrt(t), discount)
        p = ql.blackFormula(ql.Option.Put, strike, forward, sigma*sqrt(t), discount)
        spread = min(.01, .25*min(c,p))
        quotes.append((expiry,"E",strike,c-spread,c+spread,p-spread,p+spread))
        refs.append((expiry,strike,forward,x,sigma))
write("example_surface_quotes.csv", ("expiry","exercise","strike","call_bid","call_ask","put_bid","put_ask"), quotes)
write("quote_surface_quantlib_1_41.csv", ("expiry","strike","forward","x","vol"), refs)
write("example_surface_grid.csv", ("date","log_moneyness"),
      [(asof+timedelta(d), x) for d,x in [(91,-.01),(130,-.01),(182,.02),(250,.025),(30,0),(400,0),(250,.2)]])
