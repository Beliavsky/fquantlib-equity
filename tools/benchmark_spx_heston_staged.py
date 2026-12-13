#!/usr/bin/env python3
"""Paired whole-expiry holdouts on HistoricalData.net SPXW. Outputs aggregates only."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from functools import partial
from hashlib import file_digest
import io
import json
from math import isfinite, log, sqrt
from pathlib import Path
from statistics import median, quantiles
import subprocess
import tempfile
from zipfile import ZipFile

from benchmark_ah_archive import fold, query_forward
from benchmark_spx_holdout import DATES, PAIR_HEADER, SpotUnavailable, discount_from_curve, read_candidate_pool, run, select_panel, years

METHODS = ("cos", "mixed", "short")
BOUNDS = ((.001,.15,.001,.03,-.98),(.20,9.,.20,2.,.65))
STARTS = ((.04,2.,.05,.40,-.65),(.08,4.,.035,.90,-.80),(.024,.7,.09,.65,-.35))


def panel_text(day, spot, train, hold, discounts, forwards):
    if not hold:
        raise ValueError("no held-out rows")
    missing_expiry = hold[0].expiry
    if any(p.expiry != missing_expiry for p in hold):
        raise ValueError("held-out rows span expiries")
    if missing_expiry in forwards or any(p.expiry == missing_expiry for p in train):
        raise ValueError("leakage: held-out expiry entered training")
    forward = query_forward(day, missing_expiry, forwards)
    if forward is None:
        return None,0
    groups = defaultdict(list)
    for p in train:
        if p.expiry in forwards:
            groups[p.expiry].append(p)
    if len(groups) < 3:
        return None,0
    lines = [f"{len(groups)} 1 {len(STARTS)}"] + [" ".join(map(str,r)) for r in (*BOUNDS,*STARTS)]
    # The held-out midpoint is written in the holdout block only. It affects evaluation, not fit.
    for expiry, rows in [*sorted(groups.items()),(missing_expiry,hold)]:
        t, df = years(day,expiry), discounts[expiry]
        f = forward if expiry == missing_expiry else forwards[expiry]
        r = -log(df)/t
        q = r-log(f/spot)/t
        lines.append(f"{len(rows)} {spot:.17g} {t:.17g} {r:.17g} {q:.17g}")
        for p in rows:
            side = -1 if p.strike < f else 1
            bid,ask = (p.pb,p.pa) if side==-1 else (p.cb,p.ca)
            mid = .5*(bid+ask)
            # Inverse half-spread with a 0.25 index point floor, in normalized price units.
            w = 1/max(.25,.5*(ask-bid))
            lines.append(f"{side} {p.strike:.17g} {mid:.17g} {w:.17g}")
    return "\n".join(lines)+"\n",len(groups)


def parse_output(stdout, nheld):
    rows = list(csv.DictReader(io.StringIO(stdout)))
    out = []
    for row in rows:
        d = {"start":int(row["start"]),"method":row["method"],"status":int(row["status"]),"rank":int(row["rank"])}
        for key in ("warm_used","warm_rows","cold_retry","warm_cos_strips","warm_lpp3_strips","warm_fallbacks",
                    "final_cos_strips","heldout_count","warm_exact_evaluations","final_exact_evaluations"):
            d[key] = int(row[key])
        for key in ("cpusec","cos_train_norm_rmse","fourier_heldout_rmse","fourier_heldout_max"):
            x=float(row[key])
            d[key]=x if isfinite(x) else None
        if d["cpusec"] is None or d["cpusec"]<=0:
            raise ValueError("invalid timing")
        if d["heldout_count"]!=nheld:
            d["fourier_heldout_rmse"]=None
            d["fourier_heldout_max"]=None
        out.append(d)
    if {(r["start"],r["method"]) for r in out} != {(i,m) for i in range(1,len(STARTS)+1) for m in METHODS} or \
            len(out)!=len(STARTS)*len(METHODS):
        raise ValueError("incomplete calibration output")
    return out


def session(path,manifest,staged,parity,rank,repeats,day):
    with ZipFile(path) as archive:
        try:
            spot,pool = read_candidate_pool(archive,manifest,day)
        except SpotUnavailable:
            return dict(date=day,excluded="unavailable_spot")
    panel=select_panel(pool,day)
    train,hold,omit=fold(panel,"whole_expiry",rank)
    if not hold:
        return dict(date=day,excluded="no_interior_holdout")
    discounts={e:discount_from_curve(day,e,manifest["rates"][day]) for e in {p.expiry for p in panel}}
    with tempfile.TemporaryDirectory() as tmp:
        q,r,p = [Path(tmp)/name for name in ("quotes.csv","rates.csv","panel.txt")]
        with q.open("w",newline="") as f:
            w=csv.writer(f)
            w.writerow(PAIR_HEADER)
            w.writerows(z.csv_row() for z in train)
        with r.open("w",newline="") as f:
            w=csv.writer(f)
            w.writerow(("date","discount"))
            w.writerows(sorted((e,discounts[e]) for e in {p.expiry for p in train}))
        parity_data=run(parity,q,r,(f"--valuation-date={day}",f"--spot={spot:.17g}"))
        forwards={row["expiry"]:float(row["forward"]) for row in parity_data if row["status"]=="ok"}
        body,nt=panel_text(day,spot,train,hold,discounts,forwards)
        if not body:
            return dict(date=day,excluded="insufficient_training_forwards")
        p.write_text(body,encoding="ascii")
        try:
            process = subprocess.run([str(staged),str(p),str(repeats)],text=True,check=True,capture_output=True,timeout=300)
        except subprocess.TimeoutExpired:
            return dict(date=day,excluded="native_timeout")
        rows=parse_output(process.stdout,len(hold))
    return dict(date=day,heldout_days=round(365*years(day,omit)),training_expiries=nt,heldout_count=len(hold),fits=rows)


def paired_rmse(scores, index):
    n=sum(pair[index]["heldout_count"] for pair in scores)
    return sqrt(sum(pair[index]["fourier_heldout_rmse"]**2*pair[index]["heldout_count"]
                    for pair in scores)/n) if n else None


def scoreable(row):
    return row["fourier_heldout_rmse"] is not None


def best_start(rows):
    # Prefer convergence, then lowest full training score, never holdout error.
    candidates=[r for r in rows if r["cos_train_norm_rmse"] is not None]
    if not candidates:
        return None
    return min(candidates,key=lambda r:(r["status"]!=0,r["cos_train_norm_rmse"],r["start"]))


def best_of_three(sessions,method):
    paired,times=[],[]
    for s in sessions:
        if "fits" not in s:
            continue
        other=[r for r in s["fits"] if r["method"]==method]
        cold=[r for r in s["fits"] if r["method"]=="cos"]
        times.append(sum(r["cpusec"] for r in cold)/sum(r["cpusec"] for r in other))
        a,b=best_start(other),best_start(cold)
        if a is not None and b is not None and scoreable(a) and scoreable(b):
            paired.append((a,b))
    both_ok=[(a,b) for a,b in paired if a["status"]==b["status"]==0]
    return dict(dates=len(times),median_speed=median(times) if times else None,faster_dates=sum(t>1 for t in times),
                dates_scored=len(paired),jointly_converged_dates=len(both_ok),heldout_rmse=paired_rmse(paired,0),
                same_dates_cos_rmse=paired_rmse(paired,1),converged_heldout_rmse=paired_rmse(both_ok,0),
                converged_cos_rmse=paired_rmse(both_ok,1),max_abs_holdout_delta=max(
                    (abs(a["fourier_heldout_rmse"]-b["fourier_heldout_rmse"]) for a,b in paired),default=None))


def summary(sessions):
    out={"sessions_seen":len(sessions),"excluded":dict(Counter(s["excluded"] for s in sessions if "excluded" in s))}
    pairs=[(s,i,{r["method"]:r for r in s["fits"] if r["start"]==i})
           for s in sessions if "fits" in s for i in range(1,len(STARTS)+1)]
    for m in METHODS:
        comparable=[(base[m],base["cos"]) for _,_,base in pairs]
        scores=[(a,b) for a,b in comparable if scoreable(a) and scoreable(b)]
        both_ok=[(a,b) for a,b in scores if a["status"]==b["status"]==0]
        deltas=[a["fourier_heldout_rmse"]-b["fourier_heldout_rmse"] for a,b in scores]
        speeds=[b["cpusec"]/a["cpusec"] for a,b in comparable]
        accepted=[b["cpusec"]/a["cpusec"] for a,b in comparable if a["warm_used"]]
        out[m]=dict(fits=len(comparable),status=dict(Counter(str(a["status"]) for a,b in comparable)),
                    warm_used=len(accepted),cold_retries=sum(a["cold_retry"] for a,b in comparable),
                    paired_priced=len(scores),pooled_heldout_rmse=paired_rmse(scores,0),same_pairs_cos_rmse=paired_rmse(scores,1),
                    jointly_converged=len(both_ok),converged_heldout_rmse=paired_rmse(both_ok,0),
                    converged_cos_rmse=paired_rmse(both_ok,1),best_of_three=best_of_three(sessions,m),
                    median_speed=median(speeds) if speeds else None,
                    speed_quartiles=quantiles(speeds,n=4,method="inclusive") if len(speeds)>1 else None,
                    faster=sum(v>1 for v in speeds),accepted_median_speed=median(accepted) if accepted else None,
                    median_holdout_change=median(deltas) if deltas else None,
                    max_abs_holdout_change=max(map(abs,deltas),default=None),
                    material_holdout_change=sum(abs(x)>.01 for x in deltas))
    return out


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("staged",type=Path)
    p.add_argument("parity",type=Path)
    p.add_argument("--rank",type=int,default=3,help="zero-based expiry rank to withhold")
    p.add_argument("--dates",nargs="+",default=list(DATES),help="explicit dates or 'all'")
    p.add_argument("--jobs",type=int,default=1)
    p.add_argument("--repeats",type=int,default=1)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    with a.archive.open("rb") as stream:
        sha=file_digest(stream,"sha256").hexdigest()
    with ZipFile(a.archive) as z:
        manifest=json.loads(z.read("day_by_date/manifest.json"))
    dates=sorted(x["name"].removesuffix("_options.csv") for x in manifest["files"])
    requested=dates if a.dates==["all"] else a.dates
    if a.rank<1 or len(set(requested))!=len(requested) or not set(requested)<=set(dates) or min(a.jobs,a.repeats)<1:
        p.error("invalid fold, dates, job count, or repetitions")
    job=partial(session,a.archive,manifest,a.staged.resolve(),a.parity.resolve(),a.rank,a.repeats)
    if a.jobs==1:
        sessions=list(map(job,requested))
    else:
        with ProcessPoolExecutor(max_workers=a.jobs) as executor:
            sessions=list(executor.map(job,requested))
    result=dict(archive_sha256=sha,rank=a.rank,repeats=a.repeats,jobs=a.jobs,
                summary=summary(sessions),sessions=sessions)
    a.output.write_text(json.dumps(result,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(json.dumps(result["summary"],indent=2))


if __name__=="__main__":
    main()
