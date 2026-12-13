"""Independent QuantLib/SciPy Hagan optimizer sensitivity on the same holdouts."""
import argparse
from collections import Counter
from hashlib import file_digest
import json
from math import sqrt
from pathlib import Path
from zipfile import ZipFile

import QuantLib as ql
from benchmark_essvi_sabr_archive import PIN, choose, read_book, run_essvi, sample_dates
from benchmark_noarb_sabr_spxw import BETA, black, score
from check_noarb_sabr_spxw_bounds import estimate


def day_comparison(z,manifest,refs,essvi,day):
    spot,book=read_book(z,day,refs[day])
    if spot is None:
        return []
    panel=choose(book,day,spot,manifest["rates"][day])
    if len(panel)<2:
        return []
    _,prices=run_essvi(essvi,panel)
    rows=[]
    start=0
    for e,d,f,df,train,wing,*_ in panel:
        if not wing:
            continue
        t=d/365
        _,_,vol=estimate(f,t,train,BETA,"wide_bounds")
        vv=vol([k for _,k,_,_ in wing])
        for p,v,(side,k,b,a) in zip(prices[start:start+len(wing)],vv,wing,strict=True):
            rows.append(dict(essvi=p,hagan=black(f,k,df,side,v*sqrt(t)),bid=b,ask=a))
        start+=len(wing)
    if start!=len(prices):
        raise ValueError("Missing native eSSVI prices")
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--essvi",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    with a.archive.open("rb") as f:
        digest=file_digest(f,"sha256").hexdigest()
    if ql.__version__!="1.44" or digest!=PIN:
        raise ValueError("Requires QuantLib 1.44 and the pinned archive")
    essvi=str(a.essvi.resolve(strict=True))
    combined,votes=[],Counter()
    with ZipFile(a.archive) as z:
        manifest=json.loads(z.read("day_by_date/manifest.json"))
        refs={r["name"].removesuffix("_options.csv"):r for r in manifest["files"]}
        days=sample_dates(list(refs),4)
        for day in days:
            rows=day_comparison(z,manifest,refs,essvi,day)
            common=[r for r in rows if r["essvi"] is not None]
            if common:
                e,h=[score(common,m)["premium_mid_rmse"] for m in ("essvi","hagan")]
                votes["tie" if abs(e-h)<1e-8 else ("essvi" if e<h else "hagan")]+=1
            else:
                votes["no_common_prices"]+=1
            combined.extend(rows)
    paired=[r for r in combined if r["essvi"] is not None]
    totals=dict(archive_sha256=digest,days=days,all={m:score(combined,m) for m in ("essvi","hagan")},
                paired={m:score(paired,m) for m in ("essvi","hagan")},paired_date_rmse_votes=dict(votes))
    a.output.write_text(json.dumps(totals,indent=2,allow_nan=False)+"\n")
    print(json.dumps(totals["paired"],indent=2))
    print(totals["paired_date_rmse_votes"])


if __name__=="__main__":
    main()
