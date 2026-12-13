"""Verify lifted prices against QuantLib 1.44 and compare against refined Adams."""
import argparse
from collections import defaultdict
import json
import statistics
import subprocess

import QuantLib as ql


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable")
    args = parser.parse_args()
    if ql.__version__ != "1.44":
        raise SystemExit("Use QuantLib 1.44 for the pinned lifted solver.")
    date = ql.Date(2, ql.July, 2026)
    ql.Settings.instance().evaluationDate = date
    dc = ql.Actual365Fixed()
    rate = ql.YieldTermStructureHandle(ql.FlatForward(date, .03, dc))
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
    for i, (*model, h) in enumerate(models, 1):
        qmodel = ql.RoughHestonModel(ql.HestonProcess(rate, div, spot, *model), h)
        for n in (8, 20, 40, 80):
            engines[i, n] = ql.AnalyticRoughHestonEngine(qmodel, 128, 512, ql.AnalyticRoughHestonEngine.Lifted, n)
    result = defaultdict(list)
    timings = defaultdict(dict)
    seen = set()
    data = subprocess.check_output([args.executable], text=True).splitlines()
    if len(data) != 1680:
        raise AssertionError(len(data))
    for line in data:
        fields = line.split()
        a, days, side, n, sl, sa, sc, sp, sf, trunc = map(int, fields[:10])
        k, lift, adams, adams512, pade, lift1024, ta, tl = map(float, fields[10:])
        key = (a, days, side, k)
        if (key, n) in seen:
            raise AssertionError((key, n))
        seen.add((key, n))
        qdiff = None
        if sl == 0:
            opt = ql.VanillaOption(ql.PlainVanillaPayoff(side, k), ql.EuropeanExercise(date + days))
            opt.setPricingEngine(engines[a, n])
            qdiff = abs(lift - opt.NPV())
            if tl > 0 and a != 4:  # exact H=.5 collapses to one factor
                timings[n][a, days] = ta / tl
        result[n].append(dict(
            key=key, qdiff=qdiff, err=abs(lift-adams) if sl == sa == sc == 0 else None,
            admissible=sa == sc == 0, pade=abs(pade-adams) if sp == sa == sc == 0 else None,
            refinement=abs(lift-lift1024) if sl == sf == 0 else None, trunc=trunc,
        ))
    summary = {}
    for n, records in sorted(result.items()):
        good = [r for r in records if r["qdiff"] is not None]
        comparable = [r for r in records if r["err"] is not None]
        short = [r for r in comparable if r["key"][1] <= 30]
        difficult = [r for r in records if r["pade"] is not None and r["pade"] > .01]
        max_ql = max(r["qdiff"] for r in good)
        summary[n] = dict(
            quantlib_compared=len(good), quantlib_max_error=max_ql, admitted_adams=sum(r["admissible"] for r in records),
            comparable=len(comparable), within_cent=sum(r["err"] <= .01 for r in comparable),
            short_comparable=len(short), short_within_cent=sum(r["err"] <= .01 for r in short),
            short_max_error=max(r["err"] for r in short),
            largest_absolute_error=max((r["err"], r["key"]) for r in comparable),
            max_lift_time_grid_change=max((r["refinement"], r["key"]) for r in good if r["refinement"] is not None),
            pade_missed_cent=len(difficult),
            pade_misses_with_lift_within_cent=sum(r["err"] is not None and r["err"] <= .01 for r in difficult),
            median_raw_strip_speed_vs_adams_512=statistics.median(timings[n].values()),
        )
        if len(good) < 300 or max_ql > 1e-7:
            raise AssertionError((n, len(good), max_ql))
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
