"""Check Heston/Bates grid delta and gamma against QuantLib 1.41."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import io
import math
import subprocess

import QuantLib as ql

# Spot, carry, time, Heston parameters, optional jump parameters and cash dividends.
CASES = (
    (.04, .01, 365, (.04, 1.6, .045, .48, -.65), (), ()),
    (.025, .10, 120, (.04, 1.6, .045, .48, -.65), (), ()),
    (.03, .012, 91, (.032, 1.4, .045, .55, -.72), (.8, -.14, .23), ()),
    (.04, .01, 365, (.04, 1.6, .045, .48, -.65), (.45, -.09, .22), ((73, 4.), (160, 3.))),
)


def differences(option, spot, h):
    prices = []
    try:
        for step in (-2, -1, 0, 1, 2):
            spot.setValue(100. + step*h)
            prices.append(option.NPV())
    finally:
        spot.setValue(100.)
    a, b, c, d, e = prices
    return ((a-8*b+8*d-e)/(12*h), (-a+16*b-30*c+16*d-e)/(12*h*h))


def reference(config):
    r, q, days, params, jumps, cash = config
    today = ql.Date(4, ql.December, 2026)
    ql.Settings.instance().evaluationDate = today
    dc = ql.Actual365Fixed()
    expiry = today + days
    r_curve = ql.YieldTermStructureHandle(ql.FlatForward(today, r, dc))
    q_curve = ql.YieldTermStructureHandle(ql.FlatForward(today, q, dc))
    spot = ql.SimpleQuote(100.)
    handle = ql.QuoteHandle(spot)
    if jumps:
        model = ql.BatesModel(ql.BatesProcess(r_curve, q_curve, handle, *params, *jumps))
        analytic = ql.BatesEngine(model, 192)
        engine = ql.FdBatesVanillaEngine
    else:
        model = ql.HestonModel(ql.HestonProcess(r_curve, q_curve, handle, *params))
        analytic = ql.AnalyticHestonEngine(model, 192)
        engine = ql.FdHestonVanillaEngine
    args = [model]
    if cash:
        args.append(ql.DividendVector([today + a for a, _ in cash], [b for _, b in cash]))
    fine = engine(*args, 400, 400, 132, 2)
    coarse = engine(*args, 240, 256, 90, 2)
    cases = []
    for early in (False, True):
        if cash and not early:
            continue  # European reference uses the no-cash Fourier formula.
        exercise = ql.AmericanExercise(today, expiry) if early else ql.EuropeanExercise(expiry)
        for side in (-1, 1):
            for strike in (86., 100., 116.):
                option = ql.VanillaOption(ql.PlainVanillaPayoff(side, strike), exercise)
                if early:
                    option.setPricingEngine(fine)
                    ref = (option.delta(), option.gamma())
                    option.setPricingEngine(coarse)
                    alt = (option.delta(), option.gamma())
                else:
                    option.setPricingEngine(analytic)
                    ref = differences(option, spot, .15)
                    alt = differences(option, spot, .075)
                    assert abs(ref[0]-alt[0]) < 2e-7 and abs(ref[1]-alt[1]) < 2e-7
                inputs = (side, int(early), 100., strike, days/365, r, q, *params)
                cases.append((inputs, ref, alt))
    return config, cases


def native(exe, config, cases, grid):
    _, _, _, _, jumps, cash = config
    cmd = [exe, "--greeks", "--cash"]
    if jumps:
        cmd.append("--bates")
    inp = []
    for inputs, _, _ in cases:
        inp.append((*inputs, *grid, *((*jumps, 32) if jumps else ()), len(cash)))
        inp.extend((day/365, amount) for day, amount in cash)
    run = subprocess.run(cmd, input="".join(" ".join(map(str, row))+"\n" for row in inp),
                         text=True, capture_output=True, check=True)
    rows = list(csv.DictReader(io.StringIO(run.stdout)))
    assert len(rows) == len(cases)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable")
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    with ProcessPoolExecutor(max_workers=args.jobs) as pool:
        for config, cases in pool.map(reference, CASES):
            for grid in ((160, 56, 160), (352, 100, 400)):
                rows = native(args.executable, config, cases, grid)
                for early in (False, True):
                    group = []
                    flagged = 0
                    for (inp, ref, alt), row in zip(cases, rows, strict=True):
                        if bool(inp[1]) != early:
                            continue
                        assert int(row["status"]) == 0, (inp, row)
                        if int(row["greeks_status"]) != 0:
                            flagged += 1
                            print(" flagged", inp[:5], row["greeks_status"], flush=True)
                            continue
                        greek = float(row["delta"]), float(row["gamma"])
                        assert all(map(math.isfinite, greek)), (inp, row)
                        err = tuple(abs(x-y) for x, y in zip(greek, ref))
                        spread = tuple(abs(x-y) for x, y in zip(ref, alt))
                        group.append((err, spread))
                    if not group:
                        continue
                    peak = [max(entry[0][i] for entry in group) for i in range(2)]
                    ref_spread = [max(entry[1][i] for entry in group) for i in range(2)]
                    print(f"{grid} {'Bates' if config[4] else 'Heston'} "
                          f"{'American' if early else 'European'} cash={bool(config[5])} "
                          f"n={len(group)} flagged={flagged} error={peak} reference spread={ref_spread}", flush=True)
                    if grid[0] == 352:
                        assert len(group) >= 4
                        if early:
                            assert all(a < b + 2*c for a,b,c in zip(peak, (.004,.002), ref_spread)), peak
                        else:
                            assert peak[0] < .002 and peak[1] < .001, peak


if __name__ == "__main__":
    main()
