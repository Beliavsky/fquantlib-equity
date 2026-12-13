"""Make paired example quotes from the included QuantLib 1.41 European fixture."""
import csv
from pathlib import Path

fix = Path(__file__).resolve().parents[1] / "fixtures"
with (fix / "dividend_curve_quantlib_1_41.csv").open(newline="") as f:
    prices = {(r["expiry"], float(r["strike"]), int(r["side"])): r["price"]
              for r in csv.DictReader(f) if float(r["vol"]) == .33}
with (fix / "example_parity_quotes.csv").open("w", newline="") as f:
    out = csv.writer(f, lineterminator="\n")
    out.writerow(("expiry", "exercise", "strike", "call_bid", "call_ask", "put_bid", "put_ask"))
    for date, strike, side in sorted(prices):
        if side == 1:
            call, put = prices[date, strike, 1], prices[date, strike, -1]
            out.writerow((date, "E", strike, call, call, put, put))
