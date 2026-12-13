"""Validate qf-equity's initial-volatility vega against spot-variance bumps in QuantLib 1.41."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import io
import math
import subprocess

import QuantLib as ql

MODEL = (.04, 1.6, .045, .48, -.65)
JUMPS = (.55, -.12, .23)
STRIKES = (92., 100., 108.)
R, Q = .04, .01
# A 0.1 vol-point bump on each side avoids amplifying price-grid noise.
H = .001


def evaluate(executable, bates, american):
    today = ql.Date(4, 12, 2026)
    ql.Settings.instance().evaluationDate = today
    expiry = today + 182
    dc = ql.Actual365Fixed()
    cash_day, cash_amount = (today + 71, 6.)
    t = dc.yearFraction(today, expiry)
    risk = ql.YieldTermStructureHandle(ql.FlatForward(today, R, dc))
    yield_curve = ql.YieldTermStructureHandle(ql.FlatForward(today, Q, dc))
    spot = ql.QuoteHandle(ql.SimpleQuote(100.))
    schedule = ql.DividendVector([cash_day], [cash_amount])
    exercise = ql.AmericanExercise(today, expiry) if american else ql.EuropeanExercise(expiry)
    side = ql.Option.Put if american else ql.Option.Call

    def ql_prices(bump, fine):
        params = ((math.sqrt(MODEL[0])+bump)**2, *MODEL[1:])
        if bates:
            model = ql.BatesModel(ql.BatesProcess(risk, yield_curve, spot, *params, *JUMPS))
            fd = ql.FdBatesVanillaEngine
            analytic = ql.BatesEngine
        else:
            model = ql.HestonModel(ql.HestonProcess(risk, yield_curve, spot, *params))
            fd = ql.FdHestonVanillaEngine
            analytic = ql.AnalyticHestonEngine
        if american:
            grid = (400, 360, 110) if fine else (240, 244, 76)
            engine = fd(model, schedule, *grid, 2)
        else:
            engine = analytic(model, 192)
        out = []
        for strike in STRIKES:
            option = ql.VanillaOption(ql.PlainVanillaPayoff(side, strike), exercise)
            option.setPricingEngine(engine)
            out.append(option.NPV())
        return out

    def bump_quote(h, fine):
        return [.01*(b-a)/(2*h) for a, b in zip(ql_prices(-h, fine), ql_prices(h, fine), strict=True)]

    reference = bump_quote(H, True)
    check = bump_quote(H, False) if american else bump_quote(H/2, True)
    cmd = [executable, "--initial-vega"]
    if bates:
        cmd.append("--bates")
    if american:
        cmd.append("--cash")
    text = []
    for k in STRIKES:
        row = (side, int(american), 100., k, t, R, Q, *MODEL, 320, 100, 360)
        if bates:
            row += (*JUMPS, 32)
        if american:
            row += (1,)
        text.append(row)
        if american:
            text.append((dc.yearFraction(today, cash_day), cash_amount))
    lines = "".join(" ".join(map(str, row))+"\n" for row in text)
    run = subprocess.run(cmd, input=lines, capture_output=True, text=True, check=True)
    rows = list(csv.DictReader(io.StringIO(run.stdout)))
    assert len(rows) == len(reference)
    got = []
    for row in rows:
        assert row["status"] == "0" and row["initial_vega_status"] == "0", row
        got.append(float(row["initial_vega"]))
    assert all(map(math.isfinite, got))
    err = max(abs(x-y) for x,y in zip(got, reference, strict=True))
    uncertainty = max(abs(x-y) for x,y in zip(reference, check, strict=True))
    label = f"{'Bates' if bates else 'Heston'} {'American cash' if american else 'European'}"
    return label, err, uncertainty


def task(args):
    return evaluate(*args)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("executable")
    p.add_argument("--jobs", type=int, default=1)
    a = p.parse_args()
    tasks = [(a.executable, b, e) for b in (False, True) for e in (False, True)]
    with ProcessPoolExecutor(max_workers=a.jobs) as pool:
        for label, err, uncertainty in pool.map(task, tasks):
            print(f"{label}: 3 cases, max error={err:.8g}, reference mesh/bump spread={uncertainty:.8g}", flush=True)
            assert err < .002 + 2*uncertainty, (label, err)


if __name__ == "__main__":
    main()
