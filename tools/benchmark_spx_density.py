"""Replay fixed SPXW holdouts on nested, denser training-strike panels.

Only aggregate outputs are written. The market ZIP stays local and is not
part of qf-equity. Python standard library only.
"""
import argparse
from bisect import bisect_left,bisect_right
from collections import Counter,defaultdict
import csv
import json
from math import log
from pathlib import Path
from statistics import median
import tempfile
from zipfile import ZipFile

from benchmark_spx_holdout import (DATES,PAIR_HEADER,discount_from_curve,metrics,
    read_candidate_pool,run,score,select_panel,split_panel)

TIERS = (19,25,31)
MODELS = ("svi","quadratic")


def key(pair):
    return pair.expiry,pair.strike


def add_strikes(train,held,pool,target):
    """Split the widest fillable bracket using a real, unused eligible strike."""
    by_expiry = defaultdict(list)
    for p in train:
        by_expiry[p.expiry].append(p)
    forbidden = {key(p) for p in train+held}
    out = []
    for e,chain in sorted(by_expiry.items()):
        knots = [p.strike for p in sorted(chain,key=key)]
        if len(knots) > target or len(knots) < 2:
            raise ValueError("invalid target size or initial strike count")
        available = {p.strike:p for p in pool[e]
                     if key(p) not in forbidden and knots[0] < p.strike < knots[-1]}
        spare = sorted(available)
        while len(knots) < target and spare:
            best = None
            for a,b in zip(knots,knots[1:]):
                lo = bisect_right(spare,a)
                hi = bisect_left(spare,b)
                if lo == hi:
                    continue
                mid = a+(b-a)/2
                ix = bisect_left(spare,mid,lo,hi)
                candidates = spare[max(lo,ix-1):min(hi,ix+1)]
                pick = min(candidates,key=lambda k:(abs(k-mid),k))
                rank = (a-b,a,abs(pick-mid),pick)
                if best is None or rank < best:
                    best = rank
            if best is None:
                break
            k = best[-1]
            chain.append(available[k])
            knots.insert(bisect_left(knots,k),k)
            spare.pop(bisect_left(spare,k))
        out.extend(chain)
    return sorted(out,key=key)


def gaps(train,held):
    knots = defaultdict(list)
    for p in train:
        knots[p.expiry].append(p.strike)
    out = []
    for p in held:
        ks = knots[p.expiry]
        i = bisect_left(ks,p.strike)
        if not 0 < i < len(ks) or p.strike == ks[i]:
            raise ValueError("holdout is not strictly between training strikes")
        out.append(ks[i]-ks[i-1])
    return out


def unfillable_wide(train,held,pool):
    """Count >=100-point holdouts with no unused eligible interior strike."""
    knots = defaultdict(list)
    used = {key(p) for p in train+held}
    for p in train:
        knots[p.expiry].append(p.strike)
    spare = {e:sorted(p.strike for p in pool[e] if key(p) not in used) for e in knots}
    flags = []
    for p in held:
        ks = knots[p.expiry]
        i = bisect_left(ks,p.strike)
        a,b = ks[i-1],ks[i]
        ks = spare[p.expiry]
        flags.append(b-a >= 100 and bisect_right(ks,a) == bisect_left(ks,b))
    return sum(flags)


def benchmark_tier(exe,day,spot,discounts,train,held,scoring_forwards=None,coverage_rows=None):
    """Fit on training only; score fixed legs identified by baseline forwards."""
    if {key(p) for p in train} & {key(p) for p in held}:
        raise ValueError("training and held-out strikes overlap")
    args = (f"--valuation-date={day}",f"--spot={spot:.17g}")
    out = {m:[("unpriced",None) for _ in held] for m in MODELS}
    if coverage_rows is not None:
        coverage_rows[:] = [None]*len(held)
    with tempfile.TemporaryDirectory() as tmp:
        quotes,rates,grid = (Path(tmp)/(s+".csv") for s in ("train","rates","grid"))
        with quotes.open("w",newline="") as f:
            writer = csv.writer(f)
            writer.writerow(PAIR_HEADER)
            writer.writerows(p.csv_row() for p in train)
        with rates.open("w",newline="") as f:
            writer = csv.writer(f)
            writer.writerow(("date","discount"))
            writer.writerows(sorted(discounts.items()))
        repair = {r["expiry"]:r for r in run(exe,quotes,rates,args,"--repair")}
        parity = {r["expiry"]:r for r in run(exe,quotes,rates,args)}
        forwards = {e:float(r["forward"]) for e,r in parity.items() if r["status"] == "ok"}
        fixed = forwards if scoring_forwards is None else scoring_forwards
        entries = []
        for j,p in enumerate(held):
            if p.expiry in forwards:
                entries.append((j,p,log(p.strike/forwards[p.expiry])))
            else:
                for m in MODELS:
                    out[m][j] = parity[p.expiry]["status"],None
        if entries:
            with grid.open("w",newline="") as f:
                writer = csv.writer(f)
                writer.writerow(("date","log_moneyness"))
                writer.writerows((p.expiry,f"{k:.17g}") for _,p,k in entries)
            for m,flags,call,put in (
                ("svi",("--svi",),"svi_call","svi_put"),
                ("quadratic",("--calendar-repair","--quadratic"),"call_price","put_price"),
            ):
                extra = ("--strike-coverage",) if m == "quadratic" and coverage_rows is not None else ()
                rows = run(exe,quotes,rates,args,*flags,f"--grid={grid}",*extra)
                for (i,p,_),r in zip(entries,rows,strict=True):
                    if r["date"] != p.expiry:
                        raise ValueError("grid output not in input order")
                    status = r["status"]
                    pred = None
                    if status == "ok":
                        if p.expiry not in fixed:
                            status = "baseline_forward_unavailable"
                        else:
                            pred = score(p,fixed[p.expiry],float(r[call]),float(r[put]))
                            status = r.get("interpolation",status)
                    out[m][i] = status,pred
                    if m == "quadratic" and coverage_rows is not None:
                        coverage_rows[i] = r
        return forwards,repair,out


def gap_summary(widths):
    return {"median":median(widths) if widths else None,"max":max(widths) if widths else None,
            "at_least_100":sum(w >= 100 for w in widths)}


def summarize(values,widths,common,original_wide):
    out = {"held_out":len(widths),"gap":gap_summary(widths)}
    for m,rows in values.items():
        out[m] = {"available":metrics([p for _,p in rows if p is not None]),
                  "common_all_tiers":metrics([rows[i][1] for i in common]),
                  "original_wide_common":metrics([rows[i][1] for i in common if i in original_wide]),
                  "statuses":dict(Counter(s for s,_ in rows))}
    return out


def common_support(tiers):
    return [i for i,pair in enumerate(zip(*(tiers[t][m] for t in TIERS for m in MODELS),strict=True))
            if all(p is not None for _,p in pair)]


def experiment(exe,archive,dates,offset):
    manifest = json.loads(archive.read("day_by_date/manifest.json"))
    panels = ((day,*read_candidate_pool(archive,manifest,day),manifest["rates"][day]) for day in dates)
    return experiment_panels(exe,panels,offset,"HistoricalData.net free H2 2022 sample")


def experiment_panels(exe,panels,offset,source):
    pooled_values = {t:{m:[] for m in MODELS} for t in TIERS}
    pooled_widths = {t:[] for t in TIERS}
    pooled_unfillable = Counter()
    sessions = []
    for day,spot,pool,rate_curve in panels:
        orig = select_panel(pool,day)
        train,held = split_panel(orig,offset)
        if not held:
            raise ValueError(f"{day}: no eligible holdout")
        selected_dates = sorted({p.expiry for p in train})
        ds = {e:discount_from_curve(day,e,rate_curve) for e in selected_dates}
        by_tier,widths,session = {},{},{}
        baseline_forwards = None
        for t in TIERS:
            train = add_strikes(train,held,pool,t)
            widths[t] = gaps(train,held)
            unfillable = unfillable_wide(train,held,pool)
            pooled_unfillable[t] += unfillable
            forwards,repair,by_tier[t] = benchmark_tier(exe,day,spot,ds,train,held,baseline_forwards)
            if baseline_forwards is None:
                baseline_forwards = forwards
            changes = [abs(f-baseline_forwards[e]) for e,f in forwards.items() if e in baseline_forwards]
            session[t] = {"training_counts":dict(Counter(q.expiry for q in train)),
                          "training_repair_status":{e:r["status"] for e,r in repair.items()},
                          "max_forward_change_points":max(changes,default=None),
                          "unfillable_wide_holdouts":unfillable}
            pooled_widths[t].extend(widths[t])
            for m in MODELS:
                pooled_values[t][m].extend(by_tier[t][m])
        common = common_support(by_tier)
        wide = {i for i,w in enumerate(widths[TIERS[0]]) if w >= 100}
        sessions.append({"date":day,"common_all_tiers":len(common),
                         "tiers":{t:{**session[t],**summarize(by_tier[t],widths[t],common,wide)} for t in TIERS}})
    common = common_support(pooled_values)
    wide = {i for i,w in enumerate(pooled_widths[TIERS[0]]) if w >= 100}
    return {"source":source,"holdout_offset":offset,"common_all_tiers":len(common),
            "original_wide_holdouts":len(wide),
            "tiers":{t:{"unfillable_wide_holdouts":pooled_unfillable[t],
                        **summarize(pooled_values[t],pooled_widths[t],common,wide)} for t in TIERS},"sessions":sessions}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--exe",type=Path,required=True)
    p.add_argument("--dates",nargs="+",default=DATES)
    p.add_argument("--holdout-offset",type=int,choices=(1,2,3,4),default=4)
    p.add_argument("--output",type=Path)
    args = p.parse_args()
    with ZipFile(args.archive) as archive:
        result = experiment(args.exe.resolve(strict=True),archive,args.dates,args.holdout_offset)
    report = json.dumps(result,indent=2)+"\n"
    if args.output:
        args.output.write_text(report)
    else:
        print(report,end="")


if __name__ == "__main__":
    main()
