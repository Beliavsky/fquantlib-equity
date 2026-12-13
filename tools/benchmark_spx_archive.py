"""Compare SVI and quadratic repair on every session of the 2022 H2 sample.

Output contains aggregates only. A corrupt input or failed subprocess aborts
rather than lowering the denominator. Legitimate no-price statuses are counted.
"""
import argparse
from bisect import bisect_right
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from datetime import date
from functools import partial
from hashlib import file_digest
from itertools import chain
import json
from math import isfinite
from pathlib import Path
from statistics import median
from zipfile import ZipFile

from benchmark_spx_density import MODELS, add_strikes, benchmark_tier, gaps
from benchmark_spx_holdout import (DATES, GAP_BINS, SpotUnavailable,
    discount_from_curve, metrics, read_candidate_pool, select_panel, split_panel)

OFFSETS = (4,2)
BUDGETS = (25,31)
MIN_WIN_POINTS = 1e-8


def compare(rows):
    """Each row is (gap, SVI (status, score), quadratic (status, score))."""
    result = {"held_out":len(rows)}
    shared = [r for r in rows if r[1][1] is not None and r[2][1] is not None]
    for i,m in enumerate(MODELS,1):
        available = [r[i][1] for r in rows if r[i][1] is not None]
        result[m] = {"available":metrics(available),
                     "unpriced":len(rows)-len(available),
                     "unpriced_reasons":dict(sorted(Counter(r[i][0] for r in rows if r[i][1] is None).items())),
                     "priced_interpolants":dict(sorted(Counter(r[i][0] for r in rows if r[i][1] is not None).items())),
                     "paired":metrics([r[i][1] for r in shared])}
    result["coverage"] = {"both":sum(r[1][1] is not None and r[2][1] is not None for r in rows),
                          "svi_only":sum(r[1][1] is not None and r[2][1] is None for r in rows),
                          "quadratic_only":sum(r[1][1] is None and r[2][1] is not None for r in rows),
                          "neither":sum(r[1][1] is None and r[2][1] is None for r in rows)}
    return result


def choose_winner(s):
    a,b = (s[m]["paired"]["otm_rmse"] for m in MODELS)
    if a is None or b is None:
        return "no_common_prices"
    if abs(a-b) <= MIN_WIN_POINTS:
        return "tie"
    return "svi" if a < b else "quadratic"


def gap_groups(rows):
    bins = {name:[] for name in GAP_BINS}
    for row in rows:
        bins[GAP_BINS[bisect_right((25,50,100),row[0])]].append(row)
    return {name:compare(rr) for name,rr in bins.items()}


def cross_tier(panels):
    """A single common subset for both methods at both densities."""
    by_budget = {t:[] for t in BUDGETS}
    for panel in panels:
        for pair in zip(*(panel[t] for t in BUDGETS),strict=True):
            if all(r[1][1] is not None and r[2][1] is not None for r in pair):
                for t,r in zip(BUDGETS,pair,strict=True):
                    by_budget[t].append(r)
    return {t:{m:metrics([r[i][1] for r in by_budget[t]]) for i,m in enumerate(MODELS,1)} for t in BUDGETS}


def summarize(panels):
    combined = {}
    for t in BUDGETS:
        data = list(chain.from_iterable(d[t] for d in panels))
        by_date = [compare(d[t]) for d in panels]
        choices = Counter(map(choose_winner,by_date))
        differences = [r["quadratic"]["paired"]["otm_rmse"]-r["svi"]["paired"]["otm_rmse"]
                       for r in by_date if r["coverage"]["both"]]
        combined[t] = {**compare(data),"date_wins":{m:choices[m] for m in (*MODELS,"tie","no_common_prices")},
                       "median_date_rmse_difference_quad_minus_svi":median(differences) if differences else None,
                       "gap_bins":gap_groups(data)}
    return {"tiers":combined,"common_both_tiers":cross_tier(panels)}


def session(exe,archive_path,manifest,day):
    with ZipFile(archive_path) as archive:
        try:
            spot,pool = read_candidate_pool(archive,manifest,day)
        except SpotUnavailable as exc:
            return {"date":day,"exclusion":str(exc)},None
    panel = select_panel(pool,day)
    e = {p.expiry for p in panel}
    if len(e) < 2:
        return {"date":day,"exclusion":"fewer_than_two_eligible_expiries","selected_expiries":len(e)},None
    ds = {expiry:discount_from_curve(day,expiry,manifest["rates"][day]) for expiry in sorted(e)}
    result = {"date":day,"selected_expiries":len(e),"splits":{}}
    data = {}
    for offset in OFFSETS:
        train,held = split_panel(panel,offset)
        # Preserve the six-day benchmark's baseline scoring leg where available.
        # If the 19-knot fit has no forward, keep the same spot-based leg at
        # both densities rather than counting an actually priced query as absent.
        f0,_,_ = benchmark_tier(exe,day,spot,ds,train,[])
        fixed = {expiry:f0.get(expiry,spot) for expiry in e}
        info = {"spot_scored_holdouts":sum(p.expiry not in f0 for p in held),"tiers":{}}
        tier_rows = {}
        for t in BUDGETS:
            train = add_strikes(train,held,pool,t)
            widths = gaps(train,held)
            counts = Counter(p.expiry for p in train)
            _,_,values = benchmark_tier(exe,day,spot,ds,train,held,fixed)
            rows = list(zip(widths,*(values[m] for m in MODELS),strict=True))
            if not all(isfinite(x) for r in rows for _,p in r[1:] if p is not None for x in p):
                raise ValueError(f"{day}: nonfinite prediction error")
            tier_rows[t] = rows
            c = compare(rows)
            info["tiers"][t] = {"training_knots":sum(counts.values()),
                                "expiries_below_budget":sum(n<t for n in counts.values()),
                                **c,"date_winner":choose_winner(c)}
        data[offset] = tier_rows
        result["splits"][offset] = info
    return result,data


def experiment(exe,archive_path,jobs=1):
    with archive_path.open("rb") as source:
        digest = file_digest(source,"sha256").hexdigest()
    with ZipFile(archive_path) as archive:
        manifest = json.loads(archive.read("day_by_date/manifest.json"))
    suffix = "_options.csv"
    names = [x["name"] for x in manifest["files"]]
    if not all(x.endswith(suffix) for x in names) or len(names) != manifest["trading_days_present"]:
        raise ValueError("archive manifest has inconsistent daily files")
    dates = sorted(date.fromisoformat(x.removesuffix(suffix)).isoformat() for x in names)
    if len(dates) != len(set(dates)) or any(d not in manifest["rates"] for d in dates):
        raise ValueError("archive manifest has duplicate days or missing rates")

    work = partial(session,exe,archive_path,manifest)
    if jobs == 1:
        sessions = list(map(work,dates))
    else:
        with ProcessPoolExecutor(max_workers=jobs) as executor:
            sessions = list(executor.map(work,dates,chunksize=2))
    included = [(s,d) for s,d in sessions if d is not None]
    return {"source":"HistoricalData.net free H2 2022 sample","archive_sha256":digest,
            "dates_in_manifest":len(dates),"dates_run":len(included),
            "excluded_dates":[s for s,d in sessions if d is None],
            "rates_carried_forward":manifest.get("rates_carried_forward",{}),
            "splits":{o:{"all_dates":summarize([d[o] for _,d in included]),
                         "excluding_original_six_dates":summarize([d[o] for s,d in included if s["date"] not in DATES])}
                      for o in OFFSETS},
            "sessions":[s for s,d in included]}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--exe",type=Path,required=True)
    p.add_argument("--jobs",type=int,default=1)
    p.add_argument("--output",type=Path)
    a = p.parse_args()
    if a.jobs < 1:
        p.error("--jobs must be positive")
    report = json.dumps(experiment(a.exe.resolve(strict=True),a.archive.resolve(strict=True),a.jobs),indent=2)+"\n"
    if a.output:
        a.output.write_text(report,encoding="utf-8")
    else:
        print(report,end="")


if __name__ == "__main__":
    main()
