"""Cross-check dated Heston and Bates prices through the CLI against QuantLib 1.41."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import io
import math
from pathlib import Path
import subprocess

import QuantLib as ql

ROOT = Path(__file__).resolve().parents[1]
PARAMS = (.04, 1.6, .045, .48, -.65)
JUMPS = (.40, -.13, .19)
RISK_CSV = ROOT / "fixtures/sv_rate_path.csv"
YIELD_CSV = ROOT / "fixtures/sv_yield_path.csv"


def curve(file, dc):
    with file.open() as stream:
        rows = list(csv.DictReader(stream))
    dates = [ql.DateParser.parseISO(row["date"]) for row in rows]
    dfs = [float(row["discount"]) for row in rows]
    return ql.YieldTermStructureHandle(ql.DiscountCurve(dates, dfs, dc))


def check(case):
    executable, with_jumps, cash = case
    today = ql.Date(1, 1, 2024)
    knot = ql.Date(1, 7, 2024)
    expiry = ql.Date(30, 12, 2024)
    dc = ql.Actual365Fixed()
    ql.Settings.instance().evaluationDate = today
    r = curve(RISK_CSV, dc)
    q = curve(YIELD_CSV, dc)
    spot = ql.QuoteHandle(ql.SimpleQuote(93.))
    if with_jumps:
        model = ql.BatesModel(ql.BatesProcess(r, q, spot, *PARAMS, *JUMPS))
        analytic = ql.BatesEngine(model, 192)
        solver = ql.FdBatesVanillaEngine
    else:
        model = ql.HestonModel(ql.HestonProcess(r, q, spot, *PARAMS))
        analytic = ql.AnalyticHestonEngine(model, 192)
        solver = ql.FdHestonVanillaEngine
    if cash:
        schedule = ql.DividendVector([knot], [6.])
        fine = solver(model, schedule, 360, 384, 104, 2)
        coarse = solver(model, schedule, 180, 240, 72, 2)
    else:
        fine = coarse = analytic
    when = ql.AmericanExercise(today, expiry) if cash else ql.EuropeanExercise(expiry)

    cmd = [executable, "--greeks", "--valuation-date=2024-01-01",
           f"--curve={RISK_CSV}", f"--dividend-curve={YIELD_CSV}"]
    if with_jumps:
        cmd += ["--bates"]
    if cash:
        cmd += ["--cash"]
    inputs, refs = [], []
    for side in (1, -1):
        for strike in (84., 96., 108.):
            option = ql.VanillaOption(ql.PlainVanillaPayoff(side, strike), when)
            option.setPricingEngine(fine)
            ref = option.NPV()
            option.setPricingEngine(coarse)
            refs.append((ref, option.NPV()))
            row = (side, int(cash), 93., strike, "2024-12-30", 0., 0., *PARAMS, 288, 96, 360)
            if with_jumps:
                row += (*JUMPS, 32)
            if cash:
                row += (1,)
            inputs.append(row)
            if cash:
                inputs.append((dc.yearFraction(today, knot), 6.))
    run = subprocess.run(cmd, input="".join(" ".join(map(str, row))+"\n" for row in inputs),
                         capture_output=True, text=True, check=True)
    rows = list(csv.DictReader(io.StringIO(run.stdout)))
    assert len(rows) == len(refs)
    errors = []
    for row, (ref, _) in zip(rows, refs, strict=True):
        assert int(row["status"]) == 0, row
        price = float(row["price"])
        assert math.isfinite(price)
        errors.append(abs(ref-price))
    peak = max(errors)
    reference_spread = max(abs(a-b) for a, b in refs)
    label = f"{'Bates' if with_jumps else 'Heston'} {'American with cash' if cash else 'European'}"
    return label, len(rows), peak, reference_spread


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("executable")
    p.add_argument("--jobs", type=int, default=1)
    a = p.parse_args()
    cases = [(a.executable, jumps, cash) for jumps in (False, True) for cash in (False, True)]
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        for label, n, error, spread in pool.map(check, cases):
            print(f"{label}: n={n}, max price error={error:.7g}; QuantLib mesh spread={spread:.7g}", flush=True)
            assert error < .035, (label, error)


if __name__ == "__main__":
    main()
