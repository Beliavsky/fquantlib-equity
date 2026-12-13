"""Three-model SPXW pilot on the six pre-existing development dates."""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
from functools import partial
from hashlib import file_digest
from itertools import chain
import json
from math import isfinite
from pathlib import Path
import subprocess
import tempfile
from zipfile import ZipFile

from benchmark_spx_density import add_strikes, key
from benchmark_spx_heston import cli_args, metrics, training_payload, write_csv
from benchmark_spx_holdout import (DATES, PAIR_HEADER, discount_from_curve, read_candidate_pool,
                                  run, score, select_panel, split_panel, years)

MODELS = ("heston", "bates", "essvi")
OFFSETS = (4, 2)
SHORT = 35/365


def predict(exe, payload, index, synthetic=False, more_iterations=False):
    cmd = [str(exe), "--bates"]
    if synthetic:
        cmd.append("--synthetic")
    if more_iterations:
        cmd.append("--more-iterations")
    proc = subprocess.run(cmd, text=True, input=payload, capture_output=True, timeout=300)
    if proc.returncode:
        raise RuntimeError(proc.stderr or proc.stdout)
    h, b, *lines = proc.stdout.splitlines()
    hs, hr, hb, h_rmse, e_rmse, hstart, econv, ha = h.split(",")
    bs, br, bb, bstart, nested, b_rmse, lam, mu, sd, ba = b.split(",")
    def finite(x):
        x = float(x)
        return x if isfinite(x) else None
    diag = dict(heston_status=int(hs), heston_rank=int(hr), heston_at_bound=bool(int(hb)),
                heston_training_rmse=finite(h_rmse), heston_audit=finite(ha), heston_start=int(hstart),
                bates_status=int(bs), bates_rank=int(br), bates_at_bound=bool(int(bb)),
                unrestricted_bates_training_rmse=finite(b_rmse), bates_start=int(bstart),
                uses_no_jump=bool(int(nested)), bates_audit=finite(ba),
                unrestricted_jump_fit=[finite(x) for x in (lam,mu,sd)],
                essvi_training_rmse=finite(e_rmse), essvi_converged=bool(int(econv)))
    pred = {}
    for r in csv.DictReader(lines):
        i = index[int(r["slice"]), int(r["query"])]
        if i in pred:
            raise ValueError("Duplicate holdout result")
        pred[i] = {}
        for m in MODELS:
            status = int(r[m+"_status"])
            pair = tuple(float(r[m+"_"+leg]) for leg in ("call","put"))
            if status == 0 and not all(map(isfinite,pair)):
                raise ValueError("Successful model returned no price")
            pred[i][m] = pair if status == 0 else None
    if set(pred) != set(index.values()):
        raise ValueError("Holdout results did not match input requests")
    return pred, diag


def summary(rows):
    common = [r for r in rows if all(r[m] is not None for m in MODELS)]
    return dict(targets=len(rows),common=len(common),
                models={m:dict(available=sum(r[m] is not None for r in rows),
                               paired=metrics([r[m] for r in common])) for m in MODELS})


def split_stats(rows):
    return dict(all=summary(rows),short=summary([r for r in rows if r["short"]]),
                longer=summary([r for r in rows if not r["short"]]))


def day_run(archive, manifest, model_exe, parity_exe, more_iterations, day):
    with ZipFile(archive) as z:
        spot,pool = read_candidate_pool(z,manifest,day)
    panel = select_panel(pool,day)
    df = {e:discount_from_curve(day,e,manifest["rates"][day]) for e in sorted({p.expiry for p in panel})}
    if len(df) != 6:
        raise ValueError(f"{day}: expected six expiries")
    result = {}
    args = cli_args(day,spot)
    with tempfile.TemporaryDirectory() as d:
        quotes,rates = (Path(d)/(s+".csv") for s in ("trade","rates"))
        write_csv(rates,("date","discount"),sorted(df.items()))
        for offset in OFFSETS:
            train,held = split_panel(panel,offset)
            write_csv(quotes,PAIR_HEADER,(p.csv_row() for p in train))
            parity = run(parity_exe,quotes,rates,args)
            fixed = {x["expiry"]:float(x["forward"]) for x in parity if x["status"] == "ok"}
            fixed = {e:fixed.get(e,spot) for e in df}
            train = add_strikes(train,held,pool,25)
            if {key(p) for p in held}&{key(p) for p in train}:
                raise ValueError("training and held-out pairs overlap")
            write_csv(quotes,PAIR_HEADER,(p.csv_row() for p in train))
            repaired = run(parity_exe,quotes,rates,args,"--repair")
            if len(repaired) != len(train) or {(r["expiry"],float(r["strike"])) for r in repaired} != {key(p) for p in train}:
                raise ValueError("repair changed training denominators")
            payload,idx,error = training_payload(day,spot,df,repaired,held)
            if error:
                pred,diag = {}, dict(panel_status=error)
            else:
                pred,diag = predict(model_exe,payload,idx,more_iterations=more_iterations)
                diag["panel_status"] = "ok"
            rows = []
            for i,p in enumerate(held):
                row = {"short":years(day,p.expiry) <= SHORT}
                for m in MODELS:
                    c = pred.get(i,{}).get(m)
                    row[m] = None if c is None else score(p,fixed[p.expiry],*c)
                rows.append(row)
            result[offset] = diag,rows
    return day,result


def market(archive, model_exe, parity_exe, dates, jobs, more_iterations=False):
    with archive.open("rb") as f:
        digest = file_digest(f,"sha256").hexdigest()
    with ZipFile(archive) as z:
        manifest = json.loads(z.read("day_by_date/manifest.json"))
    work = partial(day_run,archive,manifest,model_exe,parity_exe,more_iterations)
    if jobs == 1:
        panels = list(map(work,dates))
    else:
        with ProcessPoolExecutor(max_workers=jobs) as pool:
            panels = list(pool.map(work,dates))
    result = {}
    for off in OFFSETS:
        label = "primary" if off == 4 else "alternate"
        selected = [(day,*r[off]) for day,r in panels]
        aggregate = split_stats(list(chain.from_iterable(rows for _,_,rows in selected)))
        ok = [r for _,d,rows in selected if d.get("heston_status")==0 and
              (d.get("bates_status")==0 or d.get("uses_no_jump")) and d.get("essvi_converged") for r in rows]
        aggregate["joint_convergence_sensitivity"] = split_stats(ok)
        aggregate["bates_unrestricted_fit_statuses"] = dict(Counter(str(d.get("bates_status", d["panel_status"]))
                                                                  for _,d,_ in selected))
        aggregate["sessions"] = [dict(date=day,fit=d,metrics=split_stats(rows)) for day,d,rows in selected]
        result[label] = aggregate
    return dict(source="HistoricalData.net free 2022 H2 SPXW sample",archive_sha256=digest,
                short_max_days=35,target_training_pairs_per_expiry=25,dates=list(dates),
                more_iterations=more_iterations,splits=result)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive",type=Path)
    p.add_argument("--model-exe",type=Path,required=True)
    p.add_argument("--parity-exe",type=Path,required=True)
    p.add_argument("--date",action="append")
    p.add_argument("--jobs",type=int,default=1)
    p.add_argument("--output",type=Path)
    p.add_argument("--more-iterations",action="store_true",help="allow up to 80 steps per start for both dynamics models")
    a = p.parse_args()
    if a.jobs < 1:
        p.error("jobs must be positive")
    r = market(a.archive.resolve(strict=True),a.model_exe.resolve(strict=True),a.parity_exe.resolve(strict=True),
               sorted(set(a.date or DATES)),a.jobs,a.more_iterations)
    result = json.dumps(r,indent=2,allow_nan=False)+"\n"
    if a.output:
        a.output.write_text(result,encoding="utf-8")
    else:
        print(result,end="")


if __name__ == "__main__":
    main()
