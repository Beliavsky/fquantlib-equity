"""Price held-out Cboe SPXW wings with native Doust and Hagan SABR."""
import argparse
from collections import Counter, defaultdict
import csv
from datetime import date
from hashlib import sha256
import io
import json
from math import erfc, exp, isfinite, log, sqrt
from pathlib import Path
from statistics import median, mean
import subprocess
import tempfile
from zipfile import ZipFile

from benchmark_cboe_density import DAY, MEMBER, RATES, SHA256
from benchmark_spx_holdout import discount_from_curve

MODELS = ("doust", "hagan")
BETA = .5
CENTRAL = .05
OUTER = .20
MIN_DAYS, MAX_DAYS = 10, 220
EPS = 1e-8  # index points, spread boundary roundoff only


def read_quotes(archive, snapshot):
    """Separate snapshots and option roots, require a unique underlying NBBO."""
    book, spots, seen, duplicates = defaultdict(dict), set(), set(), set()
    with archive.open(MEMBER) as member:
        for row in csv.DictReader(io.TextIOWrapper(member, encoding="utf-8-sig")):
            if row["underlying_symbol"] != "^SPX" or row["root"] != "SPXW":
                continue
            if row["quote_date"] != DAY:
                raise ValueError("Unexpected quote date")
            def num(name):
                return float(row[name] or 0)
            b, a = (num(f"underlying_{leg}_{snapshot}") for leg in ("bid", "ask"))
            if 0 < b <= a and isfinite(a):
                spots.add((b+a)/2)
            expiry = row["expiration"]
            days = (date.fromisoformat(expiry)-date.fromisoformat(DAY)).days
            if not MIN_DAYS <= days <= MAX_DAYS:
                continue
            k, b, a = (num(key) for key in ("strike", f"bid_{snapshot}", f"ask_{snapshot}"))
            side = {"P":-1,"C":1}[row["option_type"]]
            if not isfinite(k) or k <= 0:
                continue
            key = expiry,k,side
            if key in seen:
                duplicates.add(key)
            seen.add(key)
            if 0 < b <= a and isfinite(a):
                book[expiry][k,side] = b,a
    if len(spots) != 1:
        raise ValueError("Missing or inconsistent SPX underlying midpoint")
    for e,k,side in duplicates:
        book[e].pop((k,side),None)
    return spots.pop(),book


def mid(quote):
    return (quote[0]+quote[1])/2


def liquid(quote):
    return quote[1]-quote[0] <= .5*mid(quote)


def black(f,k,df,side,sd):
    if sd == 0:
        return df*max(0.,side*(f-k))
    d1=log(f/k)/sd+.5*sd
    d2=d1-sd
    def n(x):
        return .5*erfc(-x/sqrt(2))
    return df*side*(f*n(side*d1)-k*n(side*d2))


def invert(f,k,df,side,t,price):
    lo,hi=0.,5*sqrt(t)
    if not black(f,k,df,side,lo) < price < black(f,k,df,side,hi):
        return None
    for _ in range(62):
        m=(lo+hi)/2
        if black(f,k,df,side,m)<price:
            lo=m
        else:
            hi=m
    vol=(lo+hi)/(2*sqrt(t))
    return vol if vol>=1e-5 else None


def make_panel(quotes,spot,df,t,width):
    strikes=sorted({k for k,_ in quotes})
    # Strike partition uses the underlying midpoint only. Wing prices do not
    # enter either the parity forward estimation or the volatility fit.
    central=[k for k in strikes if abs(log(k/spot)) <= width
             and all((k,s) in quotes for s in (-1,1))]
    parity=[k+(mid(quotes[k,1])-mid(quotes[k,-1]))/df for k in central]
    f=median(parity) if parity else None
    if f is None or not spot*.90 < f < spot*1.1:
        return None,[],[],len(central),None
    train,wing=[],[]
    for k in central:
        side=-1 if k<f else 1
        q=quotes[k,side]
        if liquid(q):
            vol=invert(f,k,df,side,t,mid(q))
            if vol is not None:
                train.append((k,vol))
    for k in strikes:
        lm=log(k/spot)
        if not width < abs(lm) <= OUTER:
            continue
        side=-1 if lm<0 else 1
        if side*(k-f)<=0 or (k,side) not in quotes or not liquid(quotes[k,side]):
            continue
        wing.append((side,k,*quotes[k,side]))
    return f,train,wing,len(parity),max(parity)-min(parity)


def score(rows,label):
    vals=[(r[label],r["bid"],r["ask"]) for r in rows if r[label] is not None]
    d=[max(0.,b-p,p-a) for p,b,a in vals]
    return dict(eligible=len(rows), priced=len(vals), inside=sum(x<=EPS for x in d),
                mean_outside_spread=mean(d) if d else None,
                premium_mid_rmse=sqrt(mean((p-(a+b)/2)**2 for p,b,a in vals)) if vals else None)


def summary(rows):
    common=[r for r in rows if all(r[m] is not None for m in MODELS)]
    return dict(total=len(rows),common=len(common),
                all_rows={m:score(rows,m) for m in MODELS},
                paired={m:score(common,m) for m in MODELS})


def run_panel(exe,table,beta,f,df,t,train,wing,folder):
    panel=folder/"panel.txt"
    with panel.open("w") as out:
        print(len(train),len(wing),f,t,df,beta,1,file=out)
        for k,v in train:
            print(k,v,file=out)
        for side,k,_,_ in wing:
            print(side,k,file=out)
    r=subprocess.run([exe,str(panel),table],capture_output=True,text=True,timeout=180)
    if r.returncode not in (0,2):
        raise RuntimeError(r.stderr)
    lines=r.stdout.splitlines()
    stats={}
    for label,line in zip(MODELS,lines[:2],strict=True):
        name,st,rank,bound,*rest=line.split(",")
        if name!="# "+label:
            raise ValueError("Unexpected native model header")
        iv=float(rest[4])
        stats[label]=dict(status=int(st),rank=int(rank),at_bound=bool(int(bound)),
                          weighted_train_rms=iv if isfinite(iv) else None)
    priced=list(csv.DictReader(io.StringIO("\n".join(lines[2:]))))
    rows=[]
    for q,row in zip(wing,priced,strict=True):
        side,k,bid,ask=q
        if float(row["strike"])!=k or int(row["side"])!=side:
            raise ValueError("Native output is out of order")
        entry=dict(side=side,bid=bid,ask=ask)
        for model in MODELS:
            p=float(row[model+"_price"])
            ok=stats[model]["status"]==0 and isfinite(p)
            if model=="doust":
                ok=ok and int(row["doust_price_status"])==0
            entry[model]=p if ok else None
        rows.append(entry)
    return stats,rows


def snapshot(exe,table,beta,width,archive,snap,folder):
    spot,book=read_quotes(archive,snap)
    rows,groups,exclusions=[],[],Counter()
    for expiry,quotes in sorted(book.items()):
        days=(date.fromisoformat(expiry)-date.fromisoformat(DAY)).days
        df=discount_from_curve(DAY,expiry,RATES)
        t=days/365.
        f,train,wing,n_parity,parity_span=make_panel(quotes,spot,df,t,width)
        if f is None:
            exclusions["unresolved_forward"]+=1
            continue
        if not wing:
            exclusions["no_eligible_wing_quotes"]+=1
            continue
        if (len(train)<7 or len(train)>256 or sum(k<f for k,v in train)<2
                or sum(k>f for k,v in train)<2):
            exclusions["insufficient_central_training"]+=1
            continue
        stats,marked=run_panel(exe,table,beta,f,df,t,train,wing,folder)
        groups.append(dict(expiry=expiry,days=days,training=len(train),forward=f,discount=df,
                           parity_pairs=n_parity,parity_forward_span=parity_span,
                           fit=stats,scores=summary(marked)))
        rows.extend(marked)
    return dict(spot=spot,expiries_in_range=len(book),exclusions=dict(exclusions),
                by_expiry=groups,all_wings=summary(rows),
                puts=summary([r for r in rows if r["side"]==-1]),
                calls=summary([r for r in rows if r["side"]==1]),
                fit_successes={m:sum(g["fit"][m]["status"]==0 for g in groups) for m in MODELS},
                fit_boundary={m:sum(g["fit"][m]["status"]==0 and g["fit"][m]["at_bound"] for g in groups)
                              for m in MODELS})


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--exe",type=Path,required=True)
    p.add_argument("--table",type=Path,default=Path("data/noarb_sabr_absorption.txt"))
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--beta",type=float,default=BETA)
    p.add_argument("--training-log-width",type=float,default=CENTRAL)
    a=p.parse_args()
    if not .01<=a.beta<=.99 or not 0<a.training_log_width<OUTER:
        p.error("Beta or training window outside bounds")
    if sha256(a.archive.read_bytes()).hexdigest()!=SHA256:
        raise ValueError("Unexpected Cboe sample ZIP checksum")
    exe,table=(str(x.resolve(strict=True)) for x in (a.exe,a.table))
    with ZipFile(a.archive) as z,tempfile.TemporaryDirectory() as folder:
        results={}
        for snap in ("1545","eod"):
            results[snap]=snapshot(exe,table,a.beta,a.training_log_width,z,snap,Path(folder))
            print(snap,json.dumps(results[snap]["all_wings"]),flush=True)
    report=dict(source="Cboe DataShop Option EOD Summary sample 217", date=DAY, sha256=SHA256,
                beta=a.beta,training_log_width=a.training_log_width,outer_log_width=OUTER,
                expiry_days=[MIN_DAYS,MAX_DAYS],target="OTM Black midpoint IV; quote-vega weighted",
                snapshots=results)
    a.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
