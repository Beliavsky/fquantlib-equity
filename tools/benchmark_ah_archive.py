"""Replay paired AH vs eSSVI holdouts across the HistoricalData.net H2 2022 archive.

The raw archive stays local. Output contains only aggregate results.
"""
import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from datetime import date
from functools import partial
from hashlib import file_digest
from io import StringIO
import json
from math import exp, isfinite, log
from pathlib import Path
from statistics import median
import subprocess
import tempfile
from zipfile import ZipFile

from benchmark_spx_holdout import (PAIR_HEADER, SpotUnavailable, discount_from_curve, metrics,
    read_candidate_pool, run, score, select_panel, split_panel, years)

MODELS = ("ah","essvi")
LINEAR_MODELS = ("ah","ah_linear","essvi")
SPLITS = ("strike_primary","strike_alternate","whole_expiry")


def fold(panel, split, expiry_rank=None):
    """By strike keep every fourth interior strike; by expiry drop the middle date."""
    if split == "strike_primary":
        train, held = split_panel(panel, 4)
        return train, held, None
    if split == "strike_alternate":
        train, held = split_panel(panel, 2)
        return train, held, None
    expiries = sorted({p.expiry for p in panel})
    if len(expiries) < 3:
        return [], [], None
    rank = len(expiries)//2 if expiry_rank is None else expiry_rank
    if not 1 <= rank < len(expiries)-1:
        return [], [], None
    omit = expiries[rank]
    return [p for p in panel if p.expiry != omit], [p for p in panel if p.expiry == omit], omit


def query_forward(day, expiry, train_fwds):
    """Interpolate log F only inside the supported training maturity range."""
    dates = sorted(train_fwds)
    i = bisect_left(dates, expiry)
    if i < len(dates) and dates[i] == expiry:
        return train_fwds[expiry]
    if i == 0 or i == len(dates):
        return None
    t0 = years(day,dates[i-1])
    t1 = years(day,dates[i])
    w = (years(day,expiry)-t0)/(t1-t0)
    return exp((1-w)*log(train_fwds[dates[i-1]])+w*log(train_fwds[dates[i]]))


def price_holdout(pricer, parity, day, spot, train, held, ds, omit, nodes, models=MODELS):
    """Only holdout keys may affect the model or its forward. Evaluation is separate."""
    if {(p.expiry,p.strike) for p in train} & {(p.expiry,p.strike) for p in held}:
        raise ValueError("Training and holdout overlap")
    if omit is not None and any(p.expiry == omit for p in train):
        raise ValueError("Held-out expiry entered training")
    with tempfile.TemporaryDirectory() as tmp:
        quotes, rates, inp = (Path(tmp)/n for n in ("train.csv","rates.csv","ah.txt"))
        with quotes.open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(PAIR_HEADER)
            w.writerows(p.csv_row() for p in train)
        with rates.open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(("date","discount"))
            w.writerows(sorted(ds.items()))
        parity_rows = run(parity,quotes,rates,(f"--valuation-date={day}",f"--spot={spot:.17g}"))
        fwds = {r["expiry"]: float(r["forward"]) for r in parity_rows if r["status"] == "ok"}
        groups = defaultdict(list)
        for p in train:
            if p.expiry not in fwds:
                continue
            f = fwds[p.expiry]
            c = .5*(p.cb+p.ca) if p.strike>=f else .5*(p.pb+p.pa)+ds[p.expiry]*(f-p.strike)
            groups[p.expiry].append((p.strike,c))
        query = {e: query_forward(day,e,fwds) if e == omit else fwds.get(e) for e in {p.expiry for p in held}}
        out = [{m:("no_training_forward",None) for m in models} for _ in held]
        valid = [i for i,p in enumerate(held) if query[p.expiry] is not None]
        if not valid or not groups:
            return out, {"training_expiries":len(groups),"training_quotes":sum(map(len,groups.values())),
                         "unconverged_slices":0,"max_training_rms":None,"slices_at_bound":0}
        with inp.open("w",encoding="ascii") as f:
            print(len(groups),len(valid),nodes,file=f)
            for e,group in sorted(groups.items()):
                print(years(day,e),fwds[e],ds[e],len(group),file=f)
                for k,c in sorted(group):
                    print(k,c,file=f)
            for i in valid:
                p = held[i]
                print(years(day,p.expiry),query[p.expiry],ds[p.expiry],p.strike,file=f)
        p = subprocess.run([pricer, inp],capture_output=True,text=True,timeout=120)
        if p.returncode:
            raise RuntimeError(f"{day}, {omit}: {p.stderr or p.stdout}")
    diagnostics = [l for l in p.stdout.splitlines() if l.startswith("# AH slice ")]
    rows = list(csv.DictReader(StringIO("\n".join(l for l in p.stdout.splitlines() if not l.startswith("#")))))
    if len(rows)!=len(valid) or len(diagnostics)!=len(groups):
        raise ValueError(f"{day}: incomplete native output")
    for j,(i,row) in enumerate(zip(valid,rows,strict=True),1):
        if int(row["query"])!=j:
            raise ValueError(f"{day}: query order mismatch")
        e=held[i].expiry
        for m in models:
            status=row[m+"_status"]
            if status=="ok":
                c,put=(float(row[m+side]) for side in ("_call","_put"))
                if not all(map(isfinite,(c,put))):
                    raise ValueError(f"{day}: nonfinite price")
                out[i][m]=status,(query[e],c,put)
            else:
                out[i][m]=status,None
    return out, {"training_expiries":len(groups),"training_quotes":sum(map(len,groups.values())),
                 "unconverged_slices":sum("converged=F" in l for l in diagnostics),
                 "max_training_rms":max(float(l.split("RMS=")[1].split(",")[0]) for l in diagnostics),
                 "slices_at_bound":sum("at bound=T" in l for l in diagnostics)}


def summarize(rows,models=MODELS):
    common = [r for r in rows if all(r[m][1] is not None for m in models)]
    out={"held_out":len(rows),"common_priced":len(common)}
    for m in models:
        predictions=[r[m][1] for r in common]
        out[m]={"paired":metrics(predictions),
                "paired_mean_spread_miss":sum(s[1] for s in predictions)/len(common) if common else None,
                "unpriced":dict(sorted(Counter(r[m][0] for r in rows if r[m][1] is None).items()))}
    return out


def session(path,manifest,pricer,parity,nodes,expiry_rank,models,day):
    with ZipFile(path) as z:
        try:
            spot,pool = read_candidate_pool(z,manifest,day)
        except SpotUnavailable as e:
            return {"date":day,"excluded":str(e)},{}
    panel=select_panel(pool,day)
    expiries=sorted({p.expiry for p in panel})
    if len(expiries)<2:
        return {"date":day,"excluded":"fewer_than_two_eligible_expiries"},{}
    ds={e:discount_from_curve(day,e,manifest["rates"][day]) for e in expiries}
    result={"date":day,"splits":{},"eligible_expiries":len(expiries)}
    points={}
    for split in (SPLITS if expiry_rank is None else ("whole_expiry",)):
        train,held,omit=fold(panel,split,expiry_rank)
        if not held:
            result["splits"][split]={"excluded":"no_interior_expiry" if split=="whole_expiry" else "no_holdouts"}
            continue
        pred,diag=price_holdout(pricer,parity,day,spot,train,held,ds,omit,nodes,models)
        scored=[{m:(st,score(p,*val) if val is not None else None) for m,(st,val) in price.items()}
                for p,price in zip(held,pred,strict=True)]
        points[split]=scored
        result["splits"][split]={"expiry_held_out":omit,**diag,**summarize(scored,models)}
    return result,points


def combine(sessions,models=MODELS):
    result={}
    for split in SPLITS:
        rows=[]
        wins=Counter()
        differences=[]
        linear_delta=[]
        linear_vs_native=Counter()
        for d,pts in sessions:
            if split not in pts:
                continue
            rows.extend(pts[split])
            s=d["splits"][split]
            rms={m:s[m]["paired"]["otm_rmse"] for m in models}
            if any(v is None for v in rms.values()):
                wins["no_common_prices"]+=1
                continue
            best=min(rms,key=rms.get)
            wins["tie" if sum(abs(v-rms[best])<=1e-8 for v in rms.values())>1 else best]+=1
            differences.append(rms["ah"]-rms["essvi"])
            if "ah_linear" in models:
                diff=rms["ah_linear"]-rms["ah"]
                linear_delta.append(diff)
                linear_vs_native["tie" if abs(diff)<=1e-8 else "ah_linear" if diff<0 else "ah"]+=1
        result[split]={**summarize(rows,models),"sessions_with_holdouts":sum(wins.values()),
                       "session_wins":{m:wins[m] for m in (*models,"tie","no_common_prices")},
                       "median_session_rmse_ah_minus_essvi":median(differences) if differences else None}
        if "ah_linear" in models:
            result[split]["linear_vs_native_daily_wins"]={m:linear_vs_native[m] for m in ("ah_linear","ah","tie")}
            result[split]["median_session_rmse_linear_minus_native"]=median(linear_delta) if linear_delta else None
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=lambda x:Path(x).resolve())
    p.add_argument("pricer",type=lambda x:Path(x).resolve())
    p.add_argument("parity",type=lambda x:Path(x).resolve())
    p.add_argument("--nodes",type=int,default=1025)
    p.add_argument("--jobs",type=int,default=1)
    p.add_argument("--dates",nargs="+")
    p.add_argument("--expiry-rank",type=int,choices=(1,2,3,4),
        help="Only run whole-expiry test, with the selected interior expiry ranked from 1")
    p.add_argument("--output",type=Path)
    p.add_argument("--linear",action="store_true",help="Include linear normalized call-price interpolation")
    a=p.parse_args()
    with a.archive.open("rb") as f:
        digest=file_digest(f,"sha256").hexdigest()
    with ZipFile(a.archive) as z:
        manifest=json.loads(z.read("day_by_date/manifest.json"))
    suffix="_options.csv"
    names=[x["name"] for x in manifest["files"]]
    if len(names)!=manifest["trading_days_present"] or any(not n.endswith(suffix) for n in names):
        raise ValueError("inconsistent vendor daily files")
    dates=sorted(date.fromisoformat(n.removesuffix(suffix)).isoformat() for n in names)
    if len(dates)!=len(set(dates)) or any(d not in manifest["rates"] for d in dates):
        raise ValueError("archive manifest has duplicate days or missing rates")
    if a.dates:
        if len(set(a.dates))!=len(a.dates) or not set(a.dates)<=set(dates):
            raise ValueError("duplicate or unlisted date requested")
        dates=sorted(a.dates)
    models=LINEAR_MODELS if a.linear else MODELS
    work=partial(session,a.archive,manifest,a.pricer,a.parity,a.nodes,a.expiry_rank,models)
    if a.jobs>1:
        with ProcessPoolExecutor(max_workers=a.jobs) as pool:
            sessions=list(pool.map(work,dates))
    else:
        sessions=list(map(work,dates))
    out={"archive_sha256":digest,"nodes":a.nodes,"sessions_seen":len(sessions),
         "excluded_sessions":sum("excluded" in d for d,_ in sessions),
         "aggregate":combine(sessions,models),"sessions":[d for d,_ in sessions]}
    if a.expiry_rank is not None:
        out["held_out_expiry_rank"]=a.expiry_rank
        out["aggregate"]={"whole_expiry":out["aggregate"]["whole_expiry"]}
    report=json.dumps(out,indent=2,allow_nan=False)+"\n"
    if a.output:
        a.output.write_text(report,encoding="utf-8")
    else:
        print(report,end="")


if __name__=="__main__":
    main()
