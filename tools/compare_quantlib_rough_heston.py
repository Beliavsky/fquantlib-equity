"""Compare native European strips with QuantLib 1.44.

Build tools/rough_heston_oracle_grid.f90 against an FPM build of qf-equity
(or the seven modules listed in docs/ROUGH_HESTON.md), then pass its executable.
Optional verification dependency: pip install QuantLib==1.44.
"""
import argparse
import json
import subprocess

import QuantLib as ql


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable")
    args = parser.parse_args()
    if ql.__version__ != "1.44":
        raise SystemExit(f"expected QuantLib 1.44, found {ql.__version__}")
    date = ql.Date(2, ql.July, 2026)
    ql.Settings.instance().evaluationDate = date
    spot = ql.QuoteHandle(ql.SimpleQuote(100.0))
    dc = ql.Actual365Fixed()
    specs = [
        ((.04, .3, .04, .4, -.7), .1, .03, .0),
        ((.06, 1.1, .05, .28, -.45), .23, .04, .02),
        ((.025, .7, .035, .32, .35), .38, -.01, .015),
    ]
    engines = {}
    for a, (params, h, rate, yld) in enumerate(specs, 1):
        risk = ql.YieldTermStructureHandle(ql.FlatForward(date, rate, dc))
        div = ql.YieldTermStructureHandle(ql.FlatForward(date, yld, dc))
        model = ql.RoughHestonModel(ql.HestonProcess(risk, div, spot, *params), h)
        engines[a] = ql.AnalyticRoughHestonEngine(model, 128, 512)
    rows = subprocess.check_output([args.executable], text=True).splitlines()
    if len(rows) != 120:
        raise AssertionError(len(rows))
    seen, errors, refined = set(), [], []
    tail_nodes = set()
    for row in rows:
        a, days, side, status, status2, truncated, strike, quote, fine = row.split()
        a, days, side, status, status2, truncated = map(int, (a, days, side, status, status2, truncated))
        strike, quote, fine = map(float, (strike, quote, fine))
        key = a, days, side, strike
        if key in seen or status != 0 or status2 != 0:
            raise AssertionError((key, status, status2))
        seen.add(key)
        payoff = ql.PlainVanillaPayoff(ql.Option.Call if side == 1 else ql.Option.Put, strike)
        instrument = ql.VanillaOption(payoff, ql.EuropeanExercise(date + days))
        instrument.setPricingEngine(engines[a])
        errors.append((abs(quote - instrument.NPV()), key))
        refined.append((abs(quote - fine), key))
        tail_nodes.add((a, days, truncated))
    summary = dict(comparisons=len(seen), max_quantlib_price_difference=max(errors),
                   max_512_vs_1024_price_difference=max(refined), truncated_nodes_per_strip=sorted(tail_nodes))
    print(json.dumps(summary, indent=2))
    if max(errors)[0] > 1e-7:
        raise AssertionError(max(errors))


if __name__ == "__main__":
    main()
