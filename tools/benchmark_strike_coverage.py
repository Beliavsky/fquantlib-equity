"""Replay strike-coverage diagnostics, without redistributing source quotes."""
import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from functools import partial
from hashlib import file_digest
from itertools import chain
import json
from math import isclose
from pathlib import Path
from zipfile import ZipFile

from benchmark_cboe_density import DAY, RATES, SHA256, read_cboe_pool
from benchmark_spx_archive import BUDGETS, OFFSETS
from benchmark_spx_density import add_strikes, benchmark_tier
from benchmark_spx_holdout import SpotUnavailable, discount_from_curve, read_candidate_pool, select_panel, split_panel

BIG_ERROR = .50
LARGE_GAP = 100.
DISAGREEMENT = .50


def summarize(rows):
    flags = ("wide_gap","price_disagreement","either")
    out = {"held_out":len(rows),
           "status_counts":{m:dict(sorted(Counter(r[m] for r in rows).items()))
                            for m in ("bracket","repair","svi")},
           "comparable_prices":sum(r["price_disagreement"] is not None for r in rows)}
    priced = [r for r in rows if r["miss"] is not None]
    out["repaired_priced"] = len(priced)
    out["material_errors"] = sum(r["miss"] for r in priced)
    out["spread_misses"] = sum(r["spread_miss"] for r in priced)
    out["alerts"] = {}
    for flag in flags:
        if flag == "either":
            hit = [r for r in priced if r["wide_gap"] or r["price_disagreement"]]
        else:
            hit = [r for r in priced if r[flag]]
        out["alerts"][flag] = {"priced_alerts":len(hit),"material_errors_caught":sum(r["miss"] for r in hit),
                               "spread_misses_caught":sum(r["spread_miss"] for r in hit)}
    return out


def near(got,expected):
    if not isclose(float(got),expected,abs_tol=5e-9,rel_tol=5e-11):
        raise ValueError(f"diagnostic cross-check mismatch: {got!r} versus {expected}")


def check_tier(held,train,forwards,values,output):
    knots = defaultdict(list)
    for p in train:
        knots[p.expiry].append(p.strike)
    out = []
    for p,r,(ss,svi),(qs,quad) in zip(held,output,values["svi"],values["quadratic"],strict=True):
        rec = {"bracket":"unavailable","svi":ss,"repair":qs,"price_disagreement":None,"wide_gap":None,
               "miss":None if quad is None else abs(quad[0]) >= BIG_ERROR,
               "spread_miss":None if quad is None else quad[2] > 1e-8}
        if r is not None:
            rec["bracket"] = r["earlier_bracket_status"]
            rec["svi"] = r["coverage_svi_status"]
            if r["earlier_expiry"] != p.expiry or rec["bracket"] != "ok" or r["later_expiry"]:
                raise ValueError(f"expected an exact-expiry bracket: {r}")
            i = bisect_left(knots[p.expiry],p.strike)
            a,b = knots[p.expiry][i-1:i+1]
            width = b-a
            for field,value in (("lower_strike",a),("upper_strike",b),("distance_down",p.strike-a),
                                ("distance_up",b-p.strike),("gap",width),("gap_over_forward",width/forwards[p.expiry])):
                near(r["earlier_"+field],value)
            rec["wide_gap"] = width >= LARGE_GAP
            if (svi is not None) != (rec["svi"] == "ok"):
                raise ValueError(f"SVI availability changed: {r}")
            if quad is not None and svi is not None:
                # Both entries are queried at the same strike and fixed
                # forward. Their errors cancel the held-out midpoint, and
                # put-call parity makes the signed difference leg-independent.
                delta = svi[0]-quad[0]
                near(r["svi_minus_repaired_call"],delta)
                near(r["svi_minus_repaired_put"],delta)
                rec["price_disagreement"] = abs(delta) >= DISAGREEMENT
            elif r["svi_minus_repaired_call"] or r["svi_minus_repaired_put"]:
                raise ValueError("disagreement printed despite missing price")
        out.append(rec)
    return out


def panel(exe,day,spot,pool,curve):
    quotes = select_panel(pool,day)
    expiries = sorted({q.expiry for q in quotes})
    if len(expiries) < 2:
        return None
    ds = {e:discount_from_curve(day,e,curve) for e in expiries}
    result = {}
    for offset in OFFSETS:
        train,held = split_panel(quotes,offset)
        f0,_,_ = benchmark_tier(exe,day,spot,ds,train,[])
        fixed = {e:f0.get(e,spot) for e in expiries}
        result[offset] = {}
        for t in BUDGETS:
            train = add_strikes(train,held,pool,t)
            output = []
            forwards,_,values = benchmark_tier(exe,day,spot,ds,train,held,fixed,output)
            result[offset][t] = check_tier(held,train,forwards,values,output)
    return result


def historic_day(exe,path,manifest,day):
    with ZipFile(path) as z:
        try:
            spot,pool = read_candidate_pool(z,manifest,day)
        except SpotUnavailable as exc:
            return day,str(exc),None
    result = panel(exe,day,spot,pool,manifest["rates"][day])
    return day,None if result is not None else "fewer_than_two_eligible_expiries",result


def pooled(panels):
    return {o:{t:summarize(list(chain.from_iterable(a[o][t] for a in panels))) for t in BUDGETS}
            for o in OFFSETS}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("cboe",type=Path)
    p.add_argument("--exe",type=Path,required=True)
    p.add_argument("--jobs",type=int,default=1)
    p.add_argument("--output",type=Path)
    a = p.parse_args()
    if a.jobs < 1:
        p.error("--jobs must be positive")
    exe = a.exe.resolve(strict=True)
    with ZipFile(a.archive) as z:
        manifest = json.loads(z.read("day_by_date/manifest.json"))
    dates = sorted(f["name"].removesuffix("_options.csv") for f in manifest["files"])
    if len(dates) != len(set(dates)) or len(dates) != manifest["trading_days_present"]:
        raise ValueError("inconsistent daily manifest")
    work = partial(historic_day,exe,a.archive,manifest)
    if a.jobs == 1:
        rows = list(map(work,dates))
    else:
        with ProcessPoolExecutor(max_workers=a.jobs) as workers:
            rows = list(workers.map(work,dates,chunksize=2))
    with a.archive.open("rb") as fp:
        historic_hash = file_digest(fp,"sha256").hexdigest()
    with a.cboe.open("rb") as fp:
        if file_digest(fp,"sha256").hexdigest() != SHA256:
            raise ValueError("unexpected Cboe sample ZIP checksum")
    cboe = {}
    with ZipFile(a.cboe) as z:
        for snapshot in ("1545","eod"):
            spot,pool = read_cboe_pool(z,snapshot)
            vals = panel(exe,DAY,spot,pool,RATES)
            if vals is None:
                raise ValueError(f"Cboe {snapshot}: not enough eligible expiries")
            cboe[snapshot] = pooled([vals])
    result = {"cutoffs":{"material_error":BIG_ERROR,"wide_gap":LARGE_GAP,"price_disagreement":DISAGREEMENT},
              "historical":{"archive_sha256":historic_hash,"dates_in_manifest":len(dates),
                            "dates_run":sum(r is not None for _,_,r in rows),
                            "exclusions":{d:s for d,s,r in rows if r is None},
                            "splits":pooled([r for _,_,r in rows if r is not None])},
              "cboe":{"archive_sha256":SHA256,"date":DAY,"snapshots":cboe}}
    report = json.dumps(result,indent=2)+"\n"
    if a.output:
        a.output.write_text(report,encoding="utf-8")
    else:
        print(report,end="")


if __name__ == "__main__":
    main()
