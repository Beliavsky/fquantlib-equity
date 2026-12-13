"""Summarize option-IV band comparisons without publishing contract rows."""
import argparse
import collections
import csv
import statistics
from pathlib import Path

MODES=("daily_today","daily_after_cutoff","daily_weighted","daily_same_total")
BUCKETS=("dividend_eve","week_after","cboe1545")


def load(path):
    lines=path.read_text().splitlines()
    begin=next(i for i,l in enumerate(lines) if l.startswith("source,valuation,"))
    panel={}
    for r in csv.DictReader(lines[begin:]):
        key=tuple(r[k] for k in ("source","valuation","expiry","side","strike"))
        sub=panel.setdefault(key,{})
        if r["mode"] in sub:
            raise ValueError("duplicate replay contract/mode")
        sub[r["mode"]]=r
    if not panel or any(set(v)!={"continuous",*MODES} for v in panel.values()):
        raise ValueError("incomplete replay panel")
    return panel


def bucket(key):
    if key[0]=="cboe1545":
        return "cboe1545"
    return "dividend_eve" if key[1].endswith("-15") else "week_after"


def band(row):
    if row["band_status"]!="ok":
        return None
    return float(row["bid_iv"]),float(row["ask_iv"])


def paired(rows,mode):
    base=band(rows["continuous"])
    other=band(rows[mode])
    if base is None or other is None:
        return None
    lo,hi=base
    x,y=other
    return (x+y-lo-hi)/2,hi-lo,(x>hi or y<lo)


def summarize(panel):
    for b in BUCKETS:
        for side in ("both","C","P"):
            sub=[v for k,v in panel.items() if bucket(k)==b and (side=="both" or k[3]==side)]
            for m in MODES:
                stats=[a for rows in sub if (a:=paired(rows,m)) is not None]
                if not stats:
                    continue
                shifts=[a[0] for a in stats]
                counters=collections.Counter()
                for rows in sub:
                    c=band(rows["continuous"]) is not None
                    alt=band(rows[m]) is not None
                    counters[c,alt]+=1
                yield dict(bucket=b,side=side,mode=m,total=len(sub),paired=len(stats),
                           baseline_ok=sum(counters[True,y] for y in (True,False)),
                           alt_ok=sum(counters[x,True] for x in (True,False)),
                           exceeds=sum(abs(s)>w for s,w,_ in stats),disjoint=sum(d for _,_,d in stats),
                           median_shift_points=round(100*statistics.median(shifts),5),
                           max_abs_shift_points=round(100*max(map(abs,shifts)),5))


def refinement(coarse,fine):
    assert set(coarse)==set(fine)
    for b in BUCKETS:
        print(f"Grid stability: {b}")
        for mode in MODES:
            paired_both=changed_threshold=changed_availability=0
            shift_changes=[]
            for k in coarse:
                if bucket(k)!=b:
                    continue
                a,c=paired(coarse[k],mode),paired(fine[k],mode)
                if (a is None)!=(c is None):
                    changed_availability+=1
                if a is None or c is None:
                    continue
                paired_both+=1
                changed_threshold+=(abs(a[0])>a[1])!=(abs(c[0])>c[1])
                shift_changes.append(abs(a[0]-c[0])*100)
            med=statistics.median(shift_changes) if shift_changes else float("nan")
            max_err=max(shift_changes,default=float("nan"))
            print(f"{mode}: paired on both={paired_both}, changed pairing={changed_availability}, "
                  f"changed > spread={changed_threshold}, median/max shift change={med:.4f}/{max_err:.4f} vol points")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("replay",type=Path)
    p.add_argument("aggregate_output",type=Path)
    p.add_argument("--coarse",type=Path)
    opt=p.parse_args()
    panel=load(opt.replay)
    aggregates=list(summarize(panel))
    with opt.aggregate_output.open("w",newline="") as out:
        w=csv.DictWriter(out,fieldnames=list(aggregates[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(aggregates)
    print(f"{len(panel)} fixed contracts, {len(aggregates)} aggregate comparison rows.")
    if opt.coarse:
        refinement(load(opt.coarse),panel)


if __name__=="__main__":
    main()
