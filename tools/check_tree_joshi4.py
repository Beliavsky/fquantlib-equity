"""Verify Joshi4 parity with QuantLib and compare on the frozen LR/CRR benchmark."""
import argparse
from collections import Counter
import csv
from io import StringIO
import json
from pathlib import Path
from statistics import median
import subprocess

import QuantLib as ql

from check_tree_leisen_reimer import Contract, STEPS, instrument, native


def rows_for(exe, cases):
    inp = [str(len(cases)*len(STEPS))]
    for c in cases:
        for n in STEPS:
            inp.append(f"{c.side} 4 {int(c.american)} {n} {c.s} {c.k} {c.days/365:.17g} {c.r} {c.q} {c.vol}")
    stdout = subprocess.check_output([exe], input="\n".join(inp)+"\n", text=True)
    out = list(csv.DictReader(StringIO(stdout)))
    assert len(out) == len(cases)*len(STEPS)
    assert all(int(r["steps"]) == n for r,n in zip(out,STEPS*len(cases),strict=True))
    return [(float(r["price"]) if int(r["status"]) == 0 else None, int(r["steps"]), int(r["status"])) for r in out]


def first_sustained(seq, ref, margin, tol):
    found = None
    for price, n, status in reversed(seq):
        if status != 0 or abs(price-ref)+margin > tol:
            break
        found = n
    return found


def summarize(rows, tol):
    out = {}
    for key, pred in {
        "european": lambda c: not c["american"],
        "american_put": lambda c: c["american"] and c["side"] == -1,
        "american_call": lambda c: c["american"] and c["side"] == 1,
    }.items():
        sample = [r["matched_tolerance"][str(tol)] for r in rows if pred(r["case"])]
        matched = [r for r in sample if all(r[k] is not None for k in ("crr","lr","joshi4"))]
        both_lr_j = [r for r in sample if r["lr"] is not None and r["joshi4"] is not None]
        out[key] = dict(cases=len(sample),
                        coverage={k:sum(r[k] is not None for r in sample) for k in ("crr","lr","joshi4")},
                        common_three=len(matched),
                        median_steps_on_common_three={k:median(r[k] for r in matched) if matched else None
                                                      for k in ("crr","lr","joshi4")},
                        lr_vs_joshi_common=len(both_lr_j),
                        lr_fewer=sum(r["lr"] < r["joshi4"] for r in both_lr_j),
                        joshi_fewer=sum(r["joshi4"] < r["lr"] for r in both_lr_j))
    return out


def run(exe, baseline):
    data = json.loads(baseline.read_text())
    rows = data["rows"]
    assert tuple(data["steps"]) == STEPS
    cases = [Contract(**r["case"]) for r in rows]
    # Confirm both baselines still reproduce before reusing the frozen reference grids.
    controls = native(exe, [(c,method,n) for c in cases for method in (1,3) for n in STEPS])
    expected = [x for r in rows for a in ("native_crr","native_lr") for x in r[a]]
    ctrl_err = max(abs(a[0]-b[0]) for a,b in zip(controls,expected,strict=True))
    assert ctrl_err < 1.e-9
    vals = rows_for(exe,cases)
    today=ql.Date(2,1,2025)
    ql.Settings.instance().evaluationDate=today
    differences = []
    rejected = Counter()
    for j,(row,c) in enumerate(zip(rows,cases,strict=True)):
        seq = vals[j*len(STEPS):(j+1)*len(STEPS)]
        row["native_joshi4"] = seq
        rejected.update(n for _,n,status in seq if status != 0)
        opt, process = instrument(c,today)
        comparison = {}
        for n in (17,65,257):
            p, _, status = seq[STEPS.index(n)]
            if status != 0:
                continue
            opt.setPricingEngine(ql.BinomialVanillaEngine(process,"joshi4",n))
            q = opt.NPV()
            differences.append(abs(p-q))
            comparison[n] = q
        row["quantlib_joshi4"] = comparison
        for tol in (.01,.001):
            row["matched_tolerance"][str(tol)]["joshi4"] = first_sustained(seq,row["ref"],row["ref_gap"],tol)
    assert len(differences) >= 400 and max(differences)<2.e-8, (len(differences),max(differences))
    witness = []
    for r in rows:
        x=r["matched_tolerance"]["0.001"]
        if r["case"]["american"] and r["case"]["side"]==-1 and x["lr"] and x["crr"] and x["crr"]<x["lr"]:
            witness.append(dict(case=r["case"],steps=x,reference=r["ref"]))
    return dict(steps=STEPS,max_control_change=ctrl_err,quantlib_checks=len(differences),
                max_quantlib_error=max(differences),rejected_by_step=dict(rejected),
                summary={str(tol):summarize(rows,tol) for tol in (.01,.001)},
                put_cases_crr_beats_lr=witness,rows=rows)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("exe",type=Path)
    p.add_argument("--baseline",type=Path,default=Path("benchmarks/tree_leisen_reimer.json"))
    p.add_argument("--output",type=Path)
    a=p.parse_args()
    if ql.__version__!="1.44":
        raise SystemExit("Expected QuantLib 1.44")
    report=run(str(a.exe.resolve(strict=True)),a.baseline)
    print(json.dumps({k:v for k,v in report.items() if k!="rows"},indent=2))
    if a.output:
        a.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
