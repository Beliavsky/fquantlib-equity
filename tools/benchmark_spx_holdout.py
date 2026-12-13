"""Benchmark qf-equity on the licensed HistoricalData.net free option sample.

Reads the source ZIP locally. Writes only aggregated results; the source
quotes are neither included nor redistributed. Python standard library only.
"""
import argparse
from bisect import bisect_right
from collections import Counter,defaultdict
import csv
from dataclasses import dataclass
from datetime import date
from hashlib import sha256
import io
import json
from math import erfc,exp,isfinite,log,sqrt
from pathlib import Path
import subprocess
import tempfile
from zipfile import ZipFile

DATES = ("2022-07-08","2022-08-16","2022-09-13","2022-10-13","2022-11-10","2022-12-14")
TENORS = (1/12,1/4,1,2,5,10,30)
TARGET_DAYS = (18,33,60,90,140,190)
N_STRIKES = 25
METHODS = ("svi","ssvi","essvi","repaired")
PAIR_HEADER = ("expiry","exercise","strike","call_bid","call_ask","put_bid","put_ask")


class SpotUnavailable(ValueError):
    """No unique positive underlying close for a daily panel."""


@dataclass(frozen=True)
class Pair:
    expiry: str
    strike: float
    cb: float
    ca: float
    pb: float
    pa: float

    def csv_row(self):
        return self.expiry,"E",self.strike,self.cb,self.ca,self.pb,self.pa


def years(day,expiry):
    return (date.fromisoformat(expiry)-date.fromisoformat(day)).days/365


def discount_from_curve(day,expiry,pct):
    # Vendor curve tenors are Treasury par yields. Use them as proxy
    # continuously compounded zero rates, not an option-implied curve.
    t = years(day,expiry)
    nodes = [(x,y/100) for x,y in zip(TENORS,pct,strict=True) if y is not None and isfinite(y)]
    if not nodes or t <= 0:
        raise ValueError("missing rate curve or nonpositive maturity")
    i = bisect_right([x for x,_ in nodes],t)
    if i == 0:
        rate = nodes[0][1]
    elif i == len(nodes):
        rate = nodes[-1][1]
    else:
        a,ra = nodes[i-1]
        b,rb = nodes[i]
        rate = ra+(t-a)/(b-a)*(rb-ra)
    return exp(-rate*t)


def read_candidate_pool(archive,manifest,day):
    name = f"{day}_options.csv"
    ref = next((r for r in manifest["files"] if r["name"] == name),None)
    if ref is None:
        raise ValueError(f"{day}: not listed in archive manifest")
    body = archive.read("day_by_date/"+name)
    if sha256(body).hexdigest() != ref["sha256"]:
        raise ValueError(f"{day}: source file checksum mismatch")
    sided,spots = defaultdict(dict),set()
    duplicates = set()
    for r in csv.DictReader(io.StringIO(body.decode("utf-8-sig"))):
        if r["underlying"] != "SPXW" or r["style"] != "E" or r["settlement_time"] != "PM":
            continue
        if r["quote_date"] != day:
            raise ValueError(f"{day}: unexpected quote date")
        if r["underlying_close"]:
            spots.add(float(r["underlying_close"]))
        expiry = r["expiration"]
        dte = (date.fromisoformat(expiry)-date.fromisoformat(day)).days
        if not 10 <= dte <= 220 or not r["bid"] or not r["ask"]:
            continue
        k,b,a = (float(r[key]) for key in ("strike","bid","ask"))
        if not all(map(isfinite,(k,b,a))) or not (k>0 and 0<b<=a):
            continue
        key = (expiry,k)
        if r["type"] in sided[key]:
            duplicates.add(key)
        sided[key][r["type"]] = (b,a)
    if len(spots) != 1:
        raise SpotUnavailable(f"{day}: multiple or missing SPX close values")
    (spot,) = spots
    if not isfinite(spot) or spot <= 0:
        raise SpotUnavailable(f"{day}: invalid SPX close")
    by_expiry = defaultdict(list)
    for (e,k),legs in sorted(sided.items()):
        if (e,k) in duplicates or set(legs) != {"call","put"} or abs(log(k/spot)) > .12:
            continue
        cb,ca = legs["call"]
        pb,pa = legs["put"]
        b,a = (pb,pa) if k < spot else (cb,ca)
        if a-b > .5*((b+a)/2):
            continue
        by_expiry[e].append(Pair(e,k,cb,ca,pb,pa))
    return spot,by_expiry


def select_panel(by_expiry,day):
    eligible = {e for e,p in by_expiry.items() if len(p) >= N_STRIKES}
    selected = []
    for target in TARGET_DAYS:
        if not eligible:
            break
        e = min(eligible,key=lambda e:(abs((date.fromisoformat(e)-date.fromisoformat(day)).days-target),e))
        eligible.remove(e)
        strikes = by_expiry[e]
        selected.extend(strikes[round(i*(len(strikes)-1)/(N_STRIKES-1))] for i in range(N_STRIKES))
    return sorted(selected,key=lambda p:(p.expiry,p.strike))


def sample_panel(archive,manifest,day):
    spot,pool = read_candidate_pool(archive,manifest,day)
    return spot,select_panel(pool,day)


def split_panel(panel,offset=4):
    train,held = [],[]
    by_expiry = defaultdict(list)
    for p in panel:
        by_expiry[p.expiry].append(p)
    for chain in by_expiry.values():
        for i,p in enumerate(chain,1):
            (held if (i-offset) % 4 == 0 and 1 < i < len(chain) else train).append(p)
    return train,held


def run(exe,quotes,rates,args,*flags):
    result = subprocess.run([str(exe),str(quotes),str(rates),*args,*flags],text=True,capture_output=True,timeout=120)
    if result.returncode:
        raise RuntimeError(result.stderr or result.stdout)
    data = list(csv.DictReader(result.stdout.splitlines()))
    if any(None in r or None in r.values() for r in data):
        raise ValueError("malformed model output")
    return data


def black_ssvi(k,row,df,forward):
    theta,rho,eta,gamma = (float(row[key]) for key in ("theta","rho","eta","gamma"))
    z = k*eta/(theta**gamma*(1+theta)**(1-gamma))
    sd = sqrt(theta*(1+rho*z+sqrt(1+2*rho*z+z*z))/2)
    d1 = -k/sd+sd/2
    d2 = d1-sd
    cdf = lambda x: .5*erfc(-x/sqrt(2))
    x = exp(k)
    if k >= 0:
        c = max(0,cdf(d1)-x*cdf(d2))
        p = c+x-1
    else:
        p = max(0,x*cdf(-d2)-cdf(-d1))
        c = p+1-x
    return c*df*forward,p*df*forward


def score(p,forward,c,put):
    price,lo,hi = (put,p.pb,p.pa) if p.strike < forward else (c,p.cb,p.ca)
    return (price-(lo+hi)/2,max(0,lo-price,price-hi),max(0,p.cb-c,c-p.ca,p.pb-put,put-p.pa))


def benchmark_panel(exe,day,spot,panel,discounts,offset=4,quadratic=False):
    """Keep denominators from the original holdout even after training exclusions."""
    train,held = split_panel(panel,offset)
    if not train:
        raise ValueError(f"{day}: no eligible paired quotes")
    args = (f"--valuation-date={day}",f"--spot={spot:.17g}")
    methods = METHODS+("quadratic",) if quadratic else METHODS
    values = {m:[("unpriced",None) for _ in held] for m in methods}
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp)
        quotes,rates,grid = (base/(s+".csv") for s in ("train","rates","grid"))
        def write_train(rows):
            with quotes.open("w",newline="") as out:
                w = csv.writer(out)
                w.writerow(PAIR_HEADER)
                w.writerows(p.csv_row() for p in rows)
        write_train(train)
        with rates.open("w",newline="") as out:
            w = csv.writer(out)
            w.writerow(("date","discount"))
            w.writerows(sorted(discounts.items()))
        first = run(exe,quotes,rates,args,"--repair")
        train_status = {r["expiry"]:r["status"] for r in first}
        calendar_counts = dict(Counter(r["status"] for r in run(exe,quotes,rates,args,"--svi-calendar")))
        parity = {r["expiry"]:r for r in run(exe,quotes,rates,args)}
        forwards = {e:float(r["forward"]) for e,r in parity.items() if r["status"] == "ok"}
        entries = []
        for j,p in enumerate(held):
            if p.expiry in forwards:
                entries.append((j,p,log(p.strike/forwards[p.expiry])))
            else:
                status = train_status[p.expiry]
                for m in methods:
                    values[m][j] = status,None
        if entries:
            with grid.open("w",newline="") as out:
                w = csv.writer(out)
                w.writerow(("date","log_moneyness"))
                w.writerows((p.expiry,f"{k:.17g}") for _,p,k in entries)
            raw_svi = run(exe,quotes,rates,args,"--svi",f"--grid={grid}")
            extended = run(exe,quotes,rates,args,"--essvi",f"--grid={grid}")
            shared = {r["expiry"]:r for r in run(exe,quotes,rates,args,"--ssvi")}
            quad = run(exe,quotes,rates,args,"--calendar-repair",f"--grid={grid}","--quadratic") if quadratic else None
            qrows = quad if quad is not None else [None]*len(entries)
            for (idx,p,k),s,e,q in zip(entries,raw_svi,extended,qrows,strict=True):
                if s["date"] != p.expiry or e["date"] != p.expiry:
                    raise ValueError("grid output not in input order")
                f = forwards[p.expiry]
                for m,row,status_key,c_key,p_key in [
                    ("svi",s,"status","svi_call","svi_put"),
                    ("essvi",e,"status","essvi_call","essvi_put"),
                    ("repaired",e,"repaired_status","repaired_call","repaired_put"),
                ]:
                    status = row[status_key]
                    values[m][idx] = (status,score(p,f,float(row[c_key]),float(row[p_key])) if status=="ok" else None)
                row = shared[p.expiry]
                status = row["status"]
                pred = score(p,f,*black_ssvi(k,row,discounts[p.expiry],f)) if status=="ok" else None
                values["ssvi"][idx] = status,pred
                if q is not None:
                    if q["date"] != p.expiry:
                        raise ValueError("quadratic output not in input order")
                    status = q["status"]
                    pred = score(p,f,float(q["call_price"]),float(q["put_price"])) if status=="ok" else None
                    values["quadratic"][idx] = (q["interpolation"] if pred is not None else status),pred
    return train_status,calendar_counts,values


def metrics(scores):
    n = len(scores)
    return {"priced":n,"otm_rmse":sqrt(sum(e*e for e,*_ in scores)/n) if n else None,
            "otm_mae":sum(abs(e) for e,*_ in scores)/n if n else None,
            "otm_spread_misses":sum(q>1e-8 for _,q,_ in scores),
            "either_leg_spread_misses":sum(q>1e-8 for *_,q in scores)}


def aggregate(results):
    common = [i for i,row in enumerate(zip(*results.values(),strict=True))
              if all(pred is not None for _,pred in row)]
    return {"held_out":len(results[METHODS[0]]),"common_priced":len(common),
            "models":{m:{"available":metrics([pred for _,pred in rows if pred is not None]),
                         "common":metrics([rows[i][1] for i in common]),
                         "statuses":dict(Counter(s for s,_ in rows))} for m,rows in results.items()}}


GAP_BINS = ("under_25","25_to_under_50","50_to_under_100","100_or_more")


def strike_gaps(panel,offset):
    train,held = split_panel(panel,offset)
    knots = defaultdict(list)
    for p in train:
        knots[p.expiry].append(p.strike)
    gaps = []
    for p in held:
        chain = knots[p.expiry]
        i = bisect_right(chain,p.strike)
        assert 0 < i < len(chain)
        gaps.append(chain[i]-chain[i-1])
    return gaps


def gap_metrics(gaps,results):
    grouped = defaultdict(list)
    for i,gap in enumerate(gaps):
        grouped[GAP_BINS[bisect_right((25,50,100),gap)]].append(i)
    out = {}
    for label in GAP_BINS:
        idx = grouped[label]
        block = {"held_out":len(idx)}
        for m in ("repaired","quadratic"):
            scores = [pred for i in idx if (pred := results[m][i][1]) is not None]
            block[m] = metrics(scores)
            total_sse = sum(pred[0]**2 for _,pred in results[m] if pred is not None)
            block[m]["squared_error_share"] = sum(s[0]**2 for s in scores)/total_sse if total_sse else None
        out[label] = block
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path,help="Original options_sample_2022H2.zip")
    parser.add_argument("--exe",type=Path,required=True,help="Built european_parity_chain executable")
    parser.add_argument("--dates",nargs="+",default=DATES)
    parser.add_argument("--holdout-offset",type=int,choices=(1,2,3,4),default=4)
    parser.add_argument("--quadratic",action="store_true",help="Compare the new interpolator and summarize strike gaps")
    parser.add_argument("--output",type=Path,help="Aggregate JSON file (stdout if omitted)")
    opt = parser.parse_args()
    exe = opt.exe.resolve(strict=True)
    methods = METHODS+("quadratic",) if opt.quadratic else METHODS
    pooled = {m:[] for m in methods}
    pooled_gaps = []
    sessions = []
    total_calendar = Counter()
    with ZipFile(opt.archive) as archive:
        manifest = json.loads(archive.read("day_by_date/manifest.json"))
        for day in opt.dates:
            spot,panel = sample_panel(archive,manifest,day)
            dates = sorted({p.expiry for p in panel})
            discounts = {e:discount_from_curve(day,e,manifest["rates"][day]) for e in dates}
            train_status,calendar,result = benchmark_panel(exe,day,spot,panel,discounts,opt.holdout_offset,opt.quadratic)
            total_calendar.update(calendar)
            for m in methods:
                pooled[m].extend(result[m])
            if opt.quadratic:
                pooled_gaps.extend(strike_gaps(panel,opt.holdout_offset))
            sessions.append({"date":day,"expiries":dates,"training_status":train_status,"svi_calendar":calendar,**aggregate(result)})
    result = {"source":"HistoricalData.net free H2 2022 sample","holdout_offset":opt.holdout_offset,
              "sessions":sessions,"aggregate":{"svi_calendar":dict(total_calendar),**aggregate(pooled)}}
    if opt.quadratic:
        result["strike_gap_bins"] = gap_metrics(pooled_gaps,pooled)
    report = json.dumps(result,indent=2)+"\n"
    if opt.output:
        opt.output.write_text(report)
    else:
        print(report,end="")


if __name__ == "__main__":
    main()
