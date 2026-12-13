"""Compare Heston and eSSVI on the existing SPXW holdouts; emit aggregate metrics only."""
import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
import csv
from datetime import date
from functools import partial
from hashlib import file_digest
from itertools import chain
import json
from math import fsum, isfinite, sqrt
from pathlib import Path
from statistics import median
import subprocess
import sys
import tempfile
from zipfile import ZipFile

from benchmark_spx_density import add_strikes, gaps, key
from benchmark_spx_holdout import (DATES, PAIR_HEADER, discount_from_curve, read_candidate_pool,
                                  run, score, select_panel, split_panel, years)

OFFSETS = (4, 2)
BUDGETS = (25, 31)
MODELS = ("heston", "essvi")


def write_csv(path, header, rows):
    with path.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header)
        w.writerows(rows)


def cli_args(day, spot):
    return (f"--valuation-date={day}", f"--spot={spot:.17g}")


def training_payload(day, spot, df, repair, held):
    """Do not read held-out quotes, even if they violate training parity."""
    groups, queries = defaultdict(list), defaultdict(list)
    for row in repair:
        groups[row["expiry"]].append(row)
        if row["status"] != "ok":
            return None, {}, row["status"]
    if len(groups) < 2:
        return None, {}, "fewer_than_two_training_expiries"
    for i, p in enumerate(held):
        if p.expiry not in groups:
            return None, {}, "missing_training_expiry"
        queries[p.expiry].append((i, p.strike))
    lines = [f"{len(groups)} {spot:.17g}"]
    indices = {}
    for j, (e, rows) in enumerate(sorted(groups.items()), 1):
        f = float(rows[0]["forward"])
        q = queries[e]
        lines.append(f"{len(rows)} {len(q)} {years(day,e):.17g} {df[e]:.17g} {f:.17g}")
        for r in rows:
            if float(r["forward"]) != f:
                raise ValueError("inconsistent repaired forward")
            lines.append(f"{r['strike']} {r['fitted_call']} {r['fitted_put']}")
        for k, (i, strike) in enumerate(q, 1):
            lines.append(f"{strike:.17g}")
            indices[j, k] = i
    return "\n".join(lines)+"\n", indices, None


def paired_predict(exe, payload, indices):
    proc = subprocess.run([str(exe)], text=True, input=payload, capture_output=True, timeout=300, check=True)
    header, *lines = proc.stdout.splitlines()
    status, rank, at_bound, hrmse, ermse, seed, econv, audit = header.split(",")
    diag = dict(heston_fit=int(status), heston_rank=int(rank), heston_at_bound=bool(int(at_bound)),
                heston_start=int(seed), essvi_converged=bool(int(econv)),
                heston_training_quadrature_difference=float(audit) if isfinite(float(audit)) else None,
                heston_train_rmse=float(hrmse) if isfinite(float(hrmse)) else None,
                essvi_train_rmse=float(ermse) if isfinite(float(ermse)) else None)
    values = {}
    for row in csv.DictReader(lines):
        j, k = int(row["slice"]), int(row["query"])
        i = indices[j, k]
        values[i] = {}
        for m in MODELS:
            status = int(row[m+"_status"])
            c, p = float(row[m+"_call"]), float(row[m+"_put"])
            if status == 0 and not all(map(isfinite, (c,p))):
                raise ValueError("successful price is nonfinite")
            values[i][m] = (status, (c,p) if status == 0 else None)
    if set(values) != set(indices.values()):
        raise ValueError("model output did not match withheld strikes")
    return values, diag


def score_rows(held, fixed, widths, values, missing=None):
    out = []
    for j,(quote,width) in enumerate(zip(held,widths,strict=True)):
        f = fixed[quote.expiry]
        lo, hi = (quote.pb, quote.pa) if quote.strike < f else (quote.cb, quote.ca)
        record = {"gap":width,"bid":lo,"ask":hi}
        for model in MODELS:
            stat, pred = values.get(j, {}).get(model, (missing,None))
            record[model] = (stat, score(quote,f,*pred) if pred is not None else None)
            record[model+"_price"] = None if pred is None else pred[1 if quote.strike < f else 0]
        out.append(record)
    return out


def loss_bounds(row):
    """Paired Heston minus eSSVI squared error on the closed quote box."""
    h, e = (row[m+"_price"] for m in MODELS)
    vals = [(h-e)*(h+e-2*q) for q in (row["bid"], row["ask"])]
    return min(vals),max(vals)


def metrics(rows):
    n = len(rows)
    errors, spreads, either = zip(*rows) if n else ((),(),())
    return dict(priced=n, rmse=sqrt(fsum(e*e for e in errors)/n) if n else None,
                mae=fsum(abs(e) for e in errors)/n if n else None,
                mean_distance_outside=fsum(spreads)/n if n else None,
                scored_leg_misses=sum(x>1e-8 for x in spreads),
                either_leg_misses=sum(x>1e-8 for x in either))


def comparison(rows):
    common = [r for r in rows if all(r[m][1] is not None for m in MODELS)]
    a, b = zip(*(loss_bounds(r) for r in common)) if common else ((),())
    box = [fsum(a)/len(common),fsum(b)/len(common)] if common else None
    report = dict(held_out=len(rows), common=len(common), box_mse_difference=box,
                  coverage=dict(both=len(common),
                                heston_only=sum(r["heston"][1] is not None and r["essvi"][1] is None for r in rows),
                                essvi_only=sum(r["essvi"][1] is not None and r["heston"][1] is None for r in rows),
                                neither=sum(r["heston"][1] is None and r["essvi"][1] is None for r in rows)))
    for m in MODELS:
        report[m] = dict(available=metrics([r[m][1] for r in rows if r[m][1] is not None]),
                         paired=metrics([r[m][1] for r in common]),
                         missing=dict(Counter(str(r[m][0]) for r in rows if r[m][1] is None)))
    return report


def winner(report, box=False):
    if not report["common"]:
        return "no_common"
    if box:
        lo, hi = report["box_mse_difference"]
        if hi < -1e-12:
            return "heston"
        if lo > 1e-12:
            return "essvi"
        return "tie" if max(abs(lo), abs(hi)) <= 1e-12 else "target_dependent"
    diff = report["heston"]["paired"]["rmse"]-report["essvi"]["paired"]["rmse"]
    if abs(diff) <= 1e-8:
        return "tie"
    return "heston" if diff < 0 else "essvi"


def run_tier(model_exe,parity_exe,quotes,rates,args,day,spot,df,train,held,fixed,widths):
    if {key(r) for r in train}&{key(r) for r in held}:
        raise ValueError("held-out strike leaked into training")
    write_csv(quotes,PAIR_HEADER,(p.csv_row() for p in train))
    repaired = run(parity_exe,quotes,rates,args,"--repair")
    if len(repaired) != len(train) or {(r["expiry"],float(r["strike"])) for r in repaired} != {key(p) for p in train}:
        raise ValueError("repair output did not match training strikes")
    payload,entry,error = training_payload(day,spot,df,repaired,held)
    if error:
        return score_rows(held,fixed,widths,{},error),dict(panel_status=error)
    values, diag = paired_predict(model_exe,payload,entry)
    return score_rows(held,fixed,widths,values),dict(panel_status="ok",**diag)


def session(path,manifest,model_exe,parity_exe,budgets,day):
    with ZipFile(path) as archive:
        spot,pool = read_candidate_pool(archive,manifest,day)
    panel = select_panel(pool,day)
    df = {e:discount_from_curve(day,e,manifest["rates"][day]) for e in sorted({p.expiry for p in panel})}
    if len(df) != 6:
        raise ValueError(f"{day}: fixed benchmark requires six eligible expiries")
    args = cli_args(day,spot)
    result = {}
    with tempfile.TemporaryDirectory() as tmp:
        quotes,rates = (Path(tmp)/(f+".csv") for f in ("train","rates"))
        write_csv(rates,("date","discount"),sorted(df.items()))
        for offset in OFFSETS:
            train,held = split_panel(panel,offset)
            write_csv(quotes,PAIR_HEADER,(p.csv_row() for p in train))
            prefix = run(parity_exe,quotes,rates,args)
            f0 = {r["expiry"]:float(r["forward"]) for r in prefix if r["status"] == "ok"}
            fixed = {e:f0.get(e,spot) for e in df}
            for tier in budgets:
                train = add_strikes(train,held,pool,tier)
                rows, diag = run_tier(model_exe,parity_exe,quotes,rates,args,day,spot,
                                      df,train,held,fixed,gaps(train,held))
                diag.update(train_knots=len(train), spot_scored=sum(p.expiry not in f0 for p in held))
                result[(offset,tier)] = rows,diag
    return day,result


def combine(panels):
    all_rows = list(chain.from_iterable(r for _,r,_ in panels))
    output = comparison(all_rows)
    daily = [comparison(r) for _,r,_ in panels]
    output["date_midpoint_winners"] = dict(Counter(winner(c) for c in daily))
    output["date_quote_box_winners"] = dict(Counter(winner(c,True) for c in daily))
    diffs = [c["heston"]["paired"]["rmse"]-c["essvi"]["paired"]["rmse"] for c in daily if c["common"]]
    output["median_daily_rmse_heston_minus_essvi"] = median(diffs) if diffs else None
    output["heston_fit_status_counts"] = dict(Counter(str(d.get("heston_fit",d["panel_status"])) for _,_,d in panels))
    audit = [d["heston_training_quadrature_difference"] for _,_,d in panels
             if d.get("heston_training_quadrature_difference") is not None]
    output["max_training_quadrature_difference"] = max(audit) if audit else None
    output["heston_optimum_at_bound"] = sum(d.get("heston_at_bound",False) for _,_,d in panels)
    output["essvi_convergence_flag_count"] = sum(d.get("essvi_converged",False) for _,_,d in panels)
    output["jointly_converged_dates"] = sum(d.get("heston_fit")==0 and d.get("essvi_converged",False) for _,_,d in panels)
    output["jointly_converged_only"] = comparison([r for _,rows,d in panels
                                                 if d.get("heston_fit")==0 and d.get("essvi_converged",False)
                                                 for r in rows])
    output["sessions"] = [dict(date=day,**d,**c,midpoint_winner=winner(c),quote_box_winner=winner(c,True))
                          for (day,_,d),c in zip(panels,daily,strict=True)]
    return output


def experiment(archive,model_exe,parity_exe,budgets,requested,jobs):
    with archive.open("rb") as f:
        digest = file_digest(f,"sha256").hexdigest()
    with ZipFile(archive) as z:
        manifest = json.loads(z.read("day_by_date/manifest.json"))
    suffix = "_options.csv"
    names = [x["name"] for x in manifest["files"]]
    if not all(x.endswith(suffix) for x in names) or len(names) != manifest["trading_days_present"]:
        raise ValueError("unexpected daily manifest contents")
    dates = sorted(date.fromisoformat(x.removesuffix(suffix)).isoformat() for x in names)
    if len(set(dates)) != len(dates) or any(d not in manifest["rates"] for d in dates):
        raise ValueError("unexpected manifest dates")
    selected = sorted(set(requested)) if requested else dates
    if not set(selected) <= set(dates):
        raise ValueError("date missing from manifest")
    work = partial(session,archive,manifest,model_exe,parity_exe,budgets)
    data = []
    if jobs == 1:
        data = list(map(work,selected))
    else:
        with ProcessPoolExecutor(max_workers=jobs) as ex:
            for i,result in enumerate(ex.map(work,selected,chunksize=1),1):
                data.append(result)
                if i % 8 == 0 or i == len(selected):
                    print(f"Processed {i}/{len(selected)} dates",file=sys.stderr,flush=True)
    comparisons = {}
    for off in OFFSETS:
        for tier in budgets:
            panels = [(day,*r[(off,tier)]) for day,r in data]
            label = ("primary" if off == 4 else "alternate")+f"_{tier}"
            comparisons[label] = combine(panels)
            comparisons[label]["excluding_development_dates"] = combine(
                [p for p in panels if p[0] not in DATES]) if not requested else None
            if comparisons[label]["excluding_development_dates"] is not None:
                comparisons[label]["excluding_development_dates"].pop("sessions")
    return dict(source="HistoricalData.net free 2022 H2 SPXW sample",archive_sha256=digest,
                dates_in_manifest=len(dates),dates_run=len(data),results=comparisons)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--model-exe",type=Path,required=True)
    p.add_argument("--parity-exe",type=Path,required=True)
    p.add_argument("--date",action="append",default=[])
    p.add_argument("--tier",type=int,choices=BUDGETS,action="append")
    p.add_argument("--jobs",type=int,default=1)
    p.add_argument("--output",type=Path)
    a = p.parse_args()
    if a.jobs < 1:
        p.error("jobs must be positive")
    output = experiment(a.archive.resolve(strict=True),a.model_exe.resolve(strict=True),
                        a.parity_exe.resolve(strict=True),tuple(sorted(set(a.tier or BUDGETS))),a.date,a.jobs)
    s = json.dumps(output,indent=2,allow_nan=False)+"\n"
    if a.output:
        a.output.write_text(s,encoding="utf-8")
    else:
        print(s,end="")


if __name__ == "__main__":
    main()
