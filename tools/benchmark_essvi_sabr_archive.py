"""Chronologically stratified SPXW wing replay, eSSVI versus native SABR."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from datetime import date
from functools import partial
from hashlib import file_digest, sha256
import io
import json
from math import isfinite
from pathlib import Path
import subprocess
import tempfile
from zipfile import ZipFile

from benchmark_noarb_sabr_spxw import (
    BETA, CENTRAL, OUTER, MIN_DAYS, MAX_DAYS, make_panel, run_panel, score)
from benchmark_spx_holdout import discount_from_curve, TARGET_DAYS

MODELS=("doust","hagan","essvi")
MAX_TRAIN=64
SESSIONS_PER_MONTH=4
PIN="8517b069f4d41e44f950dc79a3cdab694359b0fae91664190011e39dd8e48b76"


def sample_dates(dates, per_month):
    months=defaultdict(list)
    if per_month<1 or len(set(dates))!=len(dates):
        raise ValueError("Bad date selection")
    for d in sorted(dates):
        months[d[:7]].append(d)
    return [ds[(2*i+1)*len(ds)//(2*n)] for ds in months.values()
            for n in [min(per_month,len(ds))] for i in range(n)]


def read_book(z,day,record):
    name=f"{day}_options.csv"
    if record["name"]!=name:
        raise ValueError("Unexpected manifest member")
    raw=z.read("day_by_date/"+name)
    if sha256(raw).hexdigest()!=record["sha256"]:
        raise ValueError(f"{day}: daily member checksum differs")
    book,spots,seen,dupes=defaultdict(dict),set(),set(),set()
    for r in csv.DictReader(io.StringIO(raw.decode("utf-8-sig"))):
        if (r["underlying"],r["style"],r["settlement_time"])!=("SPXW","E","PM"):
            continue
        if r["quote_date"]!=day:
            raise ValueError("Unexpected quote date")
        if r["underlying_close"]:
            spots.add(float(r["underlying_close"]))
        k=float(r["strike"] or 0)
        ex=r["expiration"]
        dte=(date.fromisoformat(ex)-date.fromisoformat(day)).days
        if k<=0 or not isfinite(k) or not MIN_DAYS<=dte<=MAX_DAYS:
            continue
        side={"put":-1,"call":1}[r["type"]]
        key=ex,k,side
        if key in seen:
            dupes.add(key)
        seen.add(key)
        bid,ask=(float(r[x] or 0) for x in ("bid","ask"))
        if 0<bid<=ask and isfinite(ask):
            book[ex][k,side]=bid,ask
    for ex,k,side in dupes:
        book[ex].pop((k,side),None)
    if len(spots)!=1:
        return None,book
    spot=spots.pop()
    return (spot if spot>0 and isfinite(spot) else None),book


def thin(train,f,cap=MAX_TRAIN):
    if len(train)<=cap:
        return train
    # Separate sides: keep near-forward and outer endpoints on both.
    put=[r for r in train if r[0]<f]
    call=[r for r in train if r[0]>=f]
    a=min(len(put),max(cap//2,cap-len(call)))
    out=[]
    for rows,n in ((put,a),(call,cap-a)):
        if n<2:
            raise ValueError("Insufficient per-side budget")
        out.extend(rows[round(i*(len(rows)-1)/(n-1))] for i in range(n))
    return out


def choose(book,day,spot,rates):
    avail={}
    for e,quotes in book.items():
        d=(date.fromisoformat(e)-date.fromisoformat(day)).days
        df=discount_from_curve(day,e,rates)
        f,train,wing,np,span=make_panel(quotes,spot,df,d/365,CENTRAL)
        # Expiry eligibility/selection never tests whether its wings are liquid.
        if f is None or len(train)<7 or min(sum(k<f for k,v in train),sum(k>f for k,v in train))<2:
            continue
        avail[e]=(e,d,f,df,thin(train,f),wing,np,span)
    selected=[]
    for target in TARGET_DAYS:
        if not avail:
            break
        choice=min(avail,key=lambda e:(abs(avail[e][1]-target),e))
        selected.append(avail.pop(choice))
    return sorted(selected)


def run_essvi(exe,panels):
    input_rows=[str(len(panels))]
    indexed=[]
    for i,(e,d,f,df,train,wing,*_) in enumerate(panels,1):
        input_rows.append(f"{len(train)} {d/365:.17g} {f:.17g} {df:.17g}")
        input_rows.extend(f"{k:.17g} {v:.17g}" for k,v in train)
        indexed.extend((i,side,k) for side,k,b,a in wing)
    if not indexed:
        return dict(status=None,shared_skew=None,train_rms=None),[]
    input_rows.append(str(len(indexed)))
    input_rows.extend(f"{i} {s} {k:.17g}" for i,s,k in indexed)
    r=subprocess.run([exe],input="\n".join(input_rows)+"\n",text=True,capture_output=True,timeout=180,check=True)
    meta,*data=r.stdout.splitlines()
    name,status,shared,rms=meta.split(",")
    if name!="# essvi":
        raise ValueError("Unexpected eSSVI output header")
    info=dict(status=int(status),shared_skew=bool(int(shared)),train_rms=float(rms))
    prices=[]
    for (i,s,k),o in zip(indexed,csv.DictReader(io.StringIO("\n".join(data))),strict=True):
        if (int(o["slice"]),int(o["side"]),float(o["strike"]))!=(i,s,k):
            raise ValueError("Native eSSVI output out of order")
        p=float(o["price"])
        prices.append(p if int(o["status"])==0 and isfinite(p) else None)
    return info,prices


def summary(rows):
    both=[r for r in rows if r["essvi"] is not None and r["hagan"] is not None]
    three=[r for r in both if r["doust"] is not None]
    return dict(eligible=len(rows),essvi_hagan_common=len(both),three_way_common=len(three),
                all={m:score(rows,m) for m in MODELS},
                essvi_hagan={m:score(both,m) for m in ("essvi","hagan")},
                three_way={m:score(three,m) for m in MODELS})


def session(archive,refs,rates,sabr,essvi,table,day):
    with ZipFile(archive) as z:
        spot,book=read_book(z,day,refs[day])
    if spot is None:
        return dict(date=day,excluded="invalid_spot"),[]
    panel=choose(book,day,spot,rates[day])
    if len(panel)<2:
        return dict(date=day,excluded="fewer_than_two_eligible_training_expiries"),[]
    essv,ep=run_essvi(essvi,panel)
    slices,rows=[],[]
    start=0
    with tempfile.TemporaryDirectory() as directory:
        for e,d,f,df,train,wing,np,span in panel:
            m,r=run_panel(sabr,table,BETA,f,df,d/365,train,wing,Path(directory)) if wing else ({},[])
            for row,p in zip(r,ep[start:start+len(wing)],strict=True):
                row["essvi"]=p
                row["days"]=d
            start+=len(wing)
            rows.extend(r)
            slices.append(dict(expiry=e,dte=d,forward=f,discount=df,training_count=len(train),
                               parity_count=np,parity_range=span,fit=m,scores=summary(r)))
    return dict(date=day,essvi=essv,slices=slices,scores=summary(rows)),rows


def replay(archive,sabr,essvi,table,jobs,per_month):
    with Path(archive).open("rb") as z:
        digest=file_digest(z,"sha256").hexdigest()
    if digest!=PIN:
        raise ValueError("Unexpected source ZIP checksum")
    with ZipFile(archive) as z:
        manifest=json.loads(z.read("day_by_date/manifest.json"))
    refs={r["name"].removesuffix("_options.csv"):r for r in manifest["files"]}
    if len(refs)!=manifest["trading_days_present"] or any(d not in manifest["rates"] for d in refs):
        raise ValueError("Inconsistent manifest")
    dates=sample_dates(list(refs),per_month)
    work=partial(session,archive,refs,manifest["rates"],sabr,essvi,table)
    if jobs==1:
        result=list(map(work,dates))
    else:
        with ProcessPoolExecutor(jobs) as ex:
            result=list(ex.map(work,dates))
    sessions=[r for r,_ in result]
    rows=[x for _,rs in result for x in rs]
    votes=Counter()
    for s in sessions:
        if "scores" not in s or s["scores"]["essvi_hagan_common"]==0:
            votes["no_common_prices"]+=1
            continue
        a,b=(s["scores"]["essvi_hagan"][m]["premium_mid_rmse"] for m in ("essvi","hagan"))
        votes["tie" if abs(a-b)<1e-8 else ("essvi" if a<b else "hagan")]+=1
    groups={"all":summary(rows),"downside_puts":summary([x for x in rows if x["side"]<0]),
            "upside_calls":summary([x for x in rows if x["side"]>0]),
            "dte_10_30":summary([x for x in rows if x["days"]<=30]),
            "dte_31_90":summary([x for x in rows if 30<x["days"]<=90]),
            "dte_91_220":summary([x for x in rows if 90<x["days"]])}
    return dict(source="HistoricalData.net free H2 2022 sample, PM European SPXW only",
                archive_sha256=digest,manifest_sessions=len(refs),sample_sessions=dates,
                rate_carry={k:v for k,v in manifest.get("rates_carried_forward",{}).items() if k in dates},
                beta=BETA,central_width=CENTRAL,outer_width=OUTER,train_cap=MAX_TRAIN,
                essvi_hagan_date_rmse_votes=dict(votes),groups=groups,sessions=sessions)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--sabr",type=Path,required=True)
    p.add_argument("--essvi",type=Path,required=True)
    p.add_argument("--table",type=Path,default=Path("data/noarb_sabr_absorption.txt"))
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--jobs",type=int,default=1)
    p.add_argument("--sessions-per-month",type=int,default=SESSIONS_PER_MONTH)
    a=p.parse_args()
    if not 1<=a.jobs<=16 or not 1<=a.sessions_per_month<=24:
        p.error("Invalid jobs or sampling count")
    x=replay(*(str(v.resolve(strict=True)) for v in (a.archive,a.sabr,a.essvi,a.table)),a.jobs,a.sessions_per_month)
    a.output.write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
    print(json.dumps(x["groups"]["all"],indent=2))
    print(x["essvi_hagan_date_rmse_votes"])


if __name__=="__main__":
    main()
