"""Optional independent check; install QuantLib-Python 1.41 and put fpm on PATH."""
import argparse
import csv
import io
import math
import os
from pathlib import Path
import subprocess

import QuantLib as ql

# label, spot, risk-free rate, continuous yield, [v0, kappa, theta, sigma, rho]
MODELS = [
    ("typical", 100, .03, .01, (.04, 1.5, .04, .3, -.7)),
    ("non_feller", 95, .03, .05, (.07, .65, .06, .65, -.8)),
    ("positive_rho", 110, -.015, .02, (.055, .6, .11, .55, .83)),
    ("positive_rho_kappa_lt_rho_sigma", 100, .02, 0, (.03, .25, .09, .75, .85)),
    ("zero_rho", 100, .00, .00, (.025, 4.1, .16, .50, 0)),
    ("small_sigma", 100, .03, .01, (.08, 2, .045, 1e-4, -.7)),
    ("short_low_variance", 100, .01, .03, (.007, 2.2, .028, .17, -.40)),
]
FULL_DAYS = (7, 30, 91, 365, 730, 1825)
MONEYNESS = (.55, .75, .90, 1, 1.10, 1.35, 1.75)


def run_cases(cases, args):
    data = "".join(" ".join(str(item) for item in case) + "\n" for case in cases)
    cmd = ([args.executable] if args.executable else
           ["fpm", "run", "--profile", args.profile, "--target", "heston_european"])
    run = subprocess.run(cmd, input=data, text=True, check=True, stdout=subprocess.PIPE)
    header = "price,estimated_error,status,evaluations"
    start = run.stdout.index(header)
    rows = list(csv.DictReader(io.StringIO(run.stdout[start:])))
    assert len(rows) == len(cases), run.stdout
    return rows


def oracle():
    today = ql.Date(4, ql.December, 2026)
    ql.Settings.instance().evaluationDate = today
    dc = ql.Actual365Fixed()
    eng = ql.AnalyticHestonEngine
    integration = ql.AnalyticHestonEngine_Integration
    for label, spot, rate, yield_, params in MODELS:
        risk = ql.YieldTermStructureHandle(ql.FlatForward(today, rate, dc))
        div = ql.YieldTermStructureHandle(ql.FlatForward(today, yield_, dc))
        process = ql.HestonProcess(risk, div, ql.QuoteHandle(ql.SimpleQuote(spot)), *params)
        model = ql.HestonModel(process)
        reference = eng(model, eng.Gatheral, integration.expSinh(2e-11))
        alternate = eng(model, eng.AngledContour, integration.expSinh(2e-11))
        for days in FULL_DAYS:
            maturity = today + days
            t = dc.yearFraction(today, maturity)
            for ratio in MONEYNESS:
                strike = spot * ratio
                for side in (1, -1):
                    opt = ql.VanillaOption(ql.PlainVanillaPayoff(side, strike), ql.EuropeanExercise(maturity))
                    opt.setPricingEngine(reference)
                    ref = opt.NPV()
                    opt.setPricingEngine(alternate)
                    alt = opt.NPV()
                    yield (label, days, ratio), (side, spot, strike, t, rate, yield_, *params), ref, alt


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--profile", default="release")
    parser.add_argument("--executable", default=os.environ.get("HESTON_EXE"))
    parser.add_argument("--write-fixture", type=Path, help="regenerate the native regression snapshot")
    args = parser.parse_args()
    records = list(oracle())
    rows = run_cases([record[1] for record in records], args)
    worst = worst_alt = worst_parity = 0.0
    max_eval = 0
    for i, ((label, days, ratio), case, ref, alt) in enumerate(records):
        side, spot, strike, t, rate, yield_, *_ = case
        row = rows[i]
        price = float(row["price"])
        assert int(row["status"]) == 0 and math.isfinite(price), (label, days, ratio, side, row)
        assert price >= 0
        assert float(row["estimated_error"]) >= 0
        # Allow for loss of precision in the upstream Gatheral reference for small sigma.
        scale = max(spot * math.exp(-yield_*t), strike * math.exp(-rate*t))
        worst = max(worst, abs(price-ref))
        worst_alt = max(worst_alt, abs(price-alt))
        assert abs(price-ref) < 5e-9 * scale, (label, days, ratio, side, price, ref, alt)
        assert abs(price-alt) < 2e-10 * scale, (label, days, ratio, side, price, ref, alt)
        if side == -1:
            parity_error = float(rows[i-1]["price"]) - price - (
                spot*math.exp(-yield_*t)-strike*math.exp(-rate*t))
            worst_parity = max(worst_parity, abs(parity_error))
            assert abs(parity_error) < 3e-15*scale
        max_eval = max(max_eval, int(row["evaluations"]))
    if args.write_fixture:
        # Two dates and two strike ratios from each of the seven model regimes.
        with args.write_fixture.open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow("side spot strike maturity rate yield v0 kappa theta sigma rho price".split())
            writer.writerows((*case, alt) for (_, days, ratio), case, _, alt in records
                             if days in (30, 1825) and ratio in (.9, 1.1))
    print(f"QuantLib {ql.__version__}; {len(rows)} prices; max errors vs Gatheral={worst:.6g}, "
          f"AngledContour={worst_alt:.6g}, parity={worst_parity:.6g}; max evaluations={max_eval}")


if __name__ == "__main__":
    main()
