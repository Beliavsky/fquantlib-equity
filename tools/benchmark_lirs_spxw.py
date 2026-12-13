"""Reproduce aggregate LiRS versus Brent results on the local H2 2022 SPXW archive."""
import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
import csv
from datetime import date
from hashlib import file_digest, sha256
import io
import json
from math import exp, isfinite, log
from pathlib import Path
from statistics import median
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter
from zipfile import ZipFile

HEADER = "side,spot,strike,years,rate,dividend_yield,price"
LABELS = ("0dte", "1-7d", "8-30d", "31-90d", "91d+")
TENORS = (1 / 12, 1 / 4, 1, 2, 5, 10, 30)
BOUNDARIES = (1, 8, 31, 91)


def rate(t, yields):
    q = [(x,y/100) for x,y in zip(TENORS,yields,strict=True) if y is not None and isfinite(y)]
    if not q:
        raise ValueError("no usable rates")
    i = bisect_right([x for x,_ in q],t)
    if i == 0:
        return q[0][1]
    if i == len(q):
        return q[-1][1]
    a,ra = q[i-1]
    b,rb = q[i]
    return ra+(t-a)/(b-a)*(rb-ra)


def positive(field):
    if not field:
        return None
    x=float(field)
    return x if isfinite(x) and x>0 else None


def read_session(body, day, yields, counters):
    """Each record keeps quote side; an absent bid or ask is never synthesized."""
    spots=set()
    groups=defaultdict(dict)
    duplicates=set()
    for r in csv.DictReader(io.StringIO(body.decode("utf-8-sig"))):
        if (r["underlying"],r["style"],r["settlement_time"])!=("SPXW","E","PM"):
            continue
        if r["quote_date"]!=day or r["type"] not in ("call","put"):
            raise ValueError(f"{day}: unexpected date or type")
        spot=positive(r["underlying_close"])
        if spot is not None:
            spots.add(spot)
        k=positive(r["strike"])
        if k is None:
            raise ValueError(f"{day}: invalid strike")
        b,a=positive(r["bid"]),positive(r["ask"])
        end=r["expiration"]
        side="C" if r["type"]=="call" else "P"
        key=(k,side)
        if key in groups[end]:
            duplicates.add((end,key))
        groups[end][key]=(b,a)
    if not groups:
        return
    if len(spots)!=1:
        raise ValueError(f"{day}: expected unique closing spot; found {len(spots)}")
    (spot,)=spots
    ref_date=date.fromisoformat(day)
    for end,raw in groups.items():
        dte=(date.fromisoformat(end)-ref_date).days
        if dte<0:
            raise ValueError(f"{day}: expired contract in input {end}")
        t=dte/365
        r=rate(t,yields)
        filtered={}
        for key,(bid,ask) in raw.items():
            if (end,key) in duplicates:
                counters["duplicate_contract_keys"]+=1
            elif bid is None and ask is None:
                counters["no_quote_contracts"]+=1
            elif bid is not None and ask is not None and ask<bid:
                counters["crossed_contracts"]+=1
            else:
                filtered[key]=(bid,ask)
        if not filtered:
            continue
        q=r
        if dte>0:
            fwds=[]
            for (k,side),(b,a) in filtered.items():
                if side!="C" or b is None or a is None:
                    continue
                pb,pa=filtered.get((k,"P"),(None,None))
                if pb is not None and pa is not None:
                    f=k+exp(r*t)*(.5*(b+a)-.5*(pb+pa))
                    fwds.append((abs(k-spot),f))
            f=min(fwds,key=lambda x:x[0])[1] if fwds else None
            if f is None or f<=0:
                f=spot*exp(r*t)
                counters["no_parity_forward_expiries"]+=1
            else:
                counters["parity_forward_expiries"]+=1
            q=r-log(f/spot)/t
        bucket=LABELS[bisect_right(BOUNDARIES,dte)]
        for (k,side),(b,a) in filtered.items():
            for kind,p in (("bid",b),("ask",a)):
                if p is not None:
                    yield bucket,kind,(side,spot,k,t,r,q,p)


def timed_cli(exe,path,repeats):
    seconds=[[],[]]
    for i in range(repeats):
        for algo in (i%2,1-i%2):
            start=perf_counter()
            subprocess.run([str(exe),str(path)]+(["--lirs"] if algo else []),
                           stdout=subprocess.DEVNULL,check=True,timeout=180)
            seconds[algo].append(perf_counter()-start)
    b,l=map(median,seconds)
    return {"brent_sec":b, "lirs_sec":l, "brent_over_lirs":b/l,
            "samples_each":repeats,"stdout":"formatted and written to null device"}


def run(archive,probe,exe,repeats,days,scratch=None):
    with archive.open("rb") as f:
        digest=file_digest(f,"sha256").hexdigest()
    counts=defaultdict(Counter)
    counters=Counter()
    used=Counter()
    with ZipFile(archive) as z, TemporaryDirectory(dir=scratch) as folder:
        root=Path(folder)
        manifest=json.loads(z.read("day_by_date/manifest.json"))
        files=manifest["files"]
        if days:
            files=files[:days]
        if not files:
            raise ValueError("missing sessions")
        paths={k:root/(k+".csv") for k in LABELS}
        # Separate files avoid timing a mixture of expiry and actual inversion.
        from contextlib import ExitStack
        with ExitStack() as stack:
            writers={k:csv.writer(stack.enter_context(path.open("w",newline="",encoding="ascii")))
                     for k,path in paths.items()}
            for w in writers.values():
                w.writerow(HEADER.split(","))
            for meta in files:
                name=meta["name"]
                day=name.removesuffix("_options.csv")
                body=z.read("day_by_date/"+name)
                if sha256(body).hexdigest()!=meta["sha256"]:
                    raise ValueError(f"{day}: archive hash mismatch")
                session_buckets=set()
                for bucket,kind,row in read_session(body,day,manifest["rates"][day],counters):
                    counts[bucket][kind]+=1
                    writers[bucket].writerow(row)
                    session_buckets.add(bucket)
                used.update(session_buckets)
        result={}
        for k,path in paths.items():
            n=sum(counts[k].values())
            if n==0:
                continue
            out=subprocess.check_output([str(probe),str(path),str(n),str(repeats)],text=True,timeout=180)
            row,=csv.DictReader(io.StringIO(out))
            data={a:(float(v) if a.startswith("max_") or a.endswith("_sec") else int(v)) for a,v in row.items()}
            assert data["quotes"]==n and data["fast"]+data["brent_fallback"]+data["skipped"]==n
            if data["mismatches"]:
                raise ValueError(f"{k}: {data['mismatches']} status discrepancies")
            result[k]={"sessions":used[k],**counts[k], **data,
                       "solver_brent_over_lirs":data["brent_sec"]/data["lirs_sec"],
                       "csv": timed_cli(exe,path,repeats)}
    return {"source":"HistoricalData.net Jul-Dec 2022 SPXW European PM quotes",
            "sha256":digest,"sessions":len(files),"filters_and_forwards":dict(counters),"by_maturity":result}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--exe",required=True,type=Path)
    p.add_argument("--probe",required=True,type=Path)
    p.add_argument("--repeats",type=int,default=3)
    p.add_argument("--days",type=int,default=0)
    p.add_argument("--scratch-dir",type=Path,help="directory for temporary input CSVs")
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    if not 1<=a.repeats<=100 or a.days<0:
        p.error("positive repeats (max 100) and nonnegative day limit required")
    report=run(a.archive.resolve(strict=True),a.probe.resolve(strict=True),
               a.exe.resolve(strict=True),a.repeats,a.days,a.scratch_dir)
    j=json.dumps(report,indent=2)+"\n"
    if a.output:
        a.output.write_text(j,encoding="utf-8")
    else:
        print(j,end="")


if __name__=="__main__":
    main()
