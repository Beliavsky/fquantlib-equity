"""Aggregate fixed-knot price-range widths on the denser 2022 SPXW holdouts."""
import argparse
import csv
import json
from math import log
from pathlib import Path
from statistics import median
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from benchmark_spx_density import add_strikes,gaps
from benchmark_spx_holdout import (DATES,PAIR_HEADER,discount_from_curve,
    read_candidate_pool,run,select_panel,split_panel)


def widths(exe,day,spot,ds,train,held,calendar=False):
    spans = gaps(train,held)
    with TemporaryDirectory() as tmp:
        quotes,rates,grid = (Path(tmp)/(n+".csv") for n in ("train","rates","grid"))
        with quotes.open("w",newline="") as f:
            w = csv.writer(f)
            w.writerow(PAIR_HEADER)
            w.writerows(p.csv_row() for p in train)
        with rates.open("w",newline="") as f:
            w = csv.writer(f)
            w.writerow(("date","discount"))
            w.writerows(sorted(ds.items()))
        args = (f"--valuation-date={day}",f"--spot={spot:.17g}")
        parity = {r["expiry"]:float(r["forward"]) for r in run(exe,quotes,rates,args) if r["status"]=="ok"}
        entries = [(p,g) for p,g in zip(held,spans,strict=True) if p.expiry in parity]
        if not entries:
            return []
        with grid.open("w",newline="") as f:
            w = csv.writer(f)
            w.writerow(("date","log_moneyness"))
            w.writerows((p.expiry,log(p.strike/parity[p.expiry])) for p,_ in entries)
        extra = ("--calendar-bounds",) if calendar else ()
        rows = run(exe,quotes,rates,args,"--calendar-repair",f"--grid={grid}","--bounds",*extra)
    out = []
    for (p,g),r in zip(entries,rows,strict=True):
        if p.expiry != r["date"]:
            raise ValueError("grid output not in input order")
        if r["bounds_status"] != "ok":
            continue
        l,h = float(r["call_lower_bound"]),float(r["call_upper_bound"])
        spread_parity = ds[p.expiry]*(parity[p.expiry]-p.strike)
        compatible = max(l,p.cb,p.pb+spread_parity) <= min(h,p.ca,p.pa+spread_parity)+1e-8
        if not calendar:
            out.append((g,h-l,compatible))
            continue
        cs = r["calendar_bounds_status"]
        if cs != "ok":
            out.append((g,h-l,compatible,None,None,cs))
            continue
        cl,ch = float(r["calendar_call_lower_bound"]),float(r["calendar_call_upper_bound"])
        if cl < l-1e-8 or abs(ch-h) > 1e-8 or cl > ch+1e-8:
            raise ValueError(f"inconsistent nested ranges: {(l,h)} and {(cl,ch)}")
        cal_compatible = max(cl,p.cb,p.pb+spread_parity) <= min(ch,p.ca,p.pa+spread_parity)+1e-8
        out.append((g,h-l,compatible,ch-cl,cal_compatible,cs))
    return out


def summary(data):
    ws = [w for _,w,_ in data]
    return dict(priced=len(ws),median_width=median(ws) if ws else None,max_width=max(ws,default=None),
                both_leg_spreads_compatible=sum(c for _,_,c in data))


def compare(data):
    matched = [r for r in data if r[3] is not None]
    reductions = [r[1]-r[3] for r in matched]
    unavailable = {}
    for r in data:
        if r[5] != "ok":
            unavailable[r[5]] = unavailable.get(r[5],0)+1
    return dict(strike_only=summary([r[:3] for r in data]),
                calendar_aware=summary([(r[0],r[3],r[4]) for r in matched]),
                calendar_unavailable=unavailable,
                narrower=sum(w > 1e-8 for w in reductions),
                median_width_reduction=median(reductions) if reductions else None,
                max_width_reduction=max(reductions,default=None))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--exe",type=Path,required=True)
    p.add_argument("--holdout-offset",type=int,choices=(1,2,3,4),default=4)
    p.add_argument("--output",type=Path)
    p.add_argument("--calendar",action="store_true",help="compare strike-only and calendar-aware ranges")
    opt = p.parse_args()
    data = []
    held_out = 0
    with ZipFile(opt.archive) as z:
        manifest = json.loads(z.read("day_by_date/manifest.json"))
        for day in DATES:
            spot,pool = read_candidate_pool(z,manifest,day)
            train,held = split_panel(select_panel(pool,day),opt.holdout_offset)
            train = add_strikes(train,held,pool,31)
            ds = {e:discount_from_curve(day,e,manifest["rates"][day]) for e in {p.expiry for p in train}}
            data.extend(widths(opt.exe.resolve(strict=True),day,spot,ds,train,held,opt.calendar))
            held_out += len(held)
    summarize = compare if opt.calendar else summary
    result = {"source":"HistoricalData.net free H2 2022 sample","holdout_offset":opt.holdout_offset,
              "held_out":held_out,"all":summarize(data),"gaps_at_least_100":summarize([r for r in data if r[0]>=100])}
    report = json.dumps(result,indent=2)+"\n"
    if opt.output:
        opt.output.write_text(report)
    else:
        print(report,end="")


if __name__ == "__main__":
    main()
