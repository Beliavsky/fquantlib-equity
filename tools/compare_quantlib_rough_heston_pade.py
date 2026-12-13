"""Compare the native Padé port to QuantLib 1.44 and to refined native Adams."""
import argparse
import json
import statistics
import subprocess

import QuantLib as ql


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", help="compiled tools/rough_heston_pade_grid.f90")
    args = parser.parse_args()
    if ql.__version__ != "1.44":
        raise SystemExit(f"expected QuantLib 1.44, got {ql.__version__}")
    date = ql.Date(2, ql.July, 2026)
    ql.Settings.instance().evaluationDate = date
    dc = ql.Actual365Fixed()
    risk = ql.YieldTermStructureHandle(ql.FlatForward(date, .03, dc))
    div = ql.YieldTermStructureHandle(ql.FlatForward(date, .01, dc))
    spot = ql.QuoteHandle(ql.SimpleQuote(100))
    models = [
        (.04, .3, .04, .4, -.7, .1),
        (.04, .3, .04, .4, .3, .1),
        (.06, 1.1, .05, .28, -.45, .23),
        (.05, 1.5, .04, .5, -.75, .5),
        (.0225, 1.5, .06, .65, -.8, .05),
    ]
    engines = {}
    for a, (*p, h) in enumerate(models, 1):
        model = ql.RoughHestonModel(ql.HestonProcess(risk, div, spot, *p), h)
        engines[a] = ql.AnalyticRoughHestonEngine(model, 128, 512, ql.AnalyticRoughHestonEngine.Pade)
    rows = subprocess.check_output([args.executable], text=True).splitlines()
    seen, errors, rejected, timings, benchmarks = set(), [], [], {}, []
    fallbacks, rejected_saved = set(), 0
    if len(rows) != 420:
        raise AssertionError(len(rows))
    for row in rows:
        fields = row.split()
        a, days, side, sf, sr, sc, guarded, used_fallback = map(int, fields[:8])
        strike, price, ref, coarse, adams_time, pade_time = map(float, fields[8:])
        key = a, days, side, strike
        if key in seen:
            raise AssertionError(key)
        seen.add(key)
        if used_fallback:
            fallbacks.add((a, days))
            if guarded != sc:
                raise AssertionError((key, guarded, sc))
        if sf != 0:
            rejected.append(key)
            if guarded == 0:
                rejected_saved += 1
            continue
        payoff = ql.PlainVanillaPayoff(ql.Option.Call if side == 1 else ql.Option.Put, strike)
        option = ql.VanillaOption(payoff, ql.EuropeanExercise(date + days))
        option.setPricingEngine(engines[a])
        errors.append((abs(price - option.NPV()), key))
        if sr == sc == 0:
            benchmarks.append((key, abs(price - ref), abs(coarse - ref)))
        if pade_time > 0:
            timings[a, days] = adams_time / pade_time
    out = dict(comparisons=len(errors), max_quantlib_price_difference=max(errors),
               rejected_raw_pade=len(rejected), strips_using_fallback=len(fallbacks),
               rejected_recovered_by_adams=rejected_saved, comparable_with_both_adams_grids=len(benchmarks),
               median_strip_speedup=statistics.median(timings.values()))
    for name, f in [
        ("short_near", lambda a, d, k: d <= 30 and 97 <= k <= 103),
        ("short_wings", lambda a, d, k: d <= 30 and (k < 97 or k > 103)),
        ("longer", lambda a, d, k: d > 30),
        ("negative_rho_reference", lambda a, d, k: a == 1),
        ("same_model_positive_rho", lambda a, d, k: a == 2),
        ("classical_limit", lambda a, d, k: a == 4),
    ]:
        subset = [(e, key, ref) for key, e, ref in benchmarks if f(key[0], key[1], key[3])]
        out[name] = dict(comparisons=len(subset), max_pade_error=max(subset)[:2],
                         median_pade_error=statistics.median(x[0] for x in subset),
                         max_adams_grid_change=max(x[2] for x in subset))
    print(json.dumps(out, indent=2))
    if len(errors) < 300 or max(errors)[0] > 1e-7:
        raise AssertionError((len(errors), max(errors)))


if __name__ == "__main__":
    main()
