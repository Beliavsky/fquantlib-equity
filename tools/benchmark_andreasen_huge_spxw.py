"""Compare native AH and eSSVI on paired Cboe sample 217 holdouts."""
import argparse
import csv
from collections import defaultdict
from hashlib import sha256
from io import StringIO
import json
from math import sqrt
from pathlib import Path
import subprocess
import tempfile
from zipfile import ZipFile

from benchmark_cboe_density import DAY, RATES, SHA256, read_cboe_pool
from benchmark_spx_holdout import PAIR_HEADER, discount_from_curve, run, score, select_panel, split_panel, years


def benchmark(pricer, parity, archive, snap, offset, nodes, expiry_holdout):
    spot, pool = read_cboe_pool(archive, snap)
    panel = select_panel(pool, DAY)
    train, held = split_panel(panel, offset)
    all_exp = sorted({p.expiry for p in train})
    disc = {e: discount_from_curve(DAY, e, RATES) for e in all_exp}
    drop = all_exp[len(all_exp)//2] if expiry_holdout else None
    if drop:
        # No option quotes from the held expiry enter fit or forward estimation.
        held = [p for p in panel if p.expiry == drop]
        train = [p for p in train if p.expiry != drop]
    groups = defaultdict(list)
    with tempfile.TemporaryDirectory() as tmp:
        src, rates, native = (Path(tmp) / n for n in ("train.csv", "rates.csv", "ah.txt"))
        with src.open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(PAIR_HEADER)
            w.writerows(p.csv_row() for p in train)
        with rates.open("w", newline="") as f:
            w = csv.writer(f)
            w.writerow(("date", "discount"))
            w.writerows(disc.items())
        parity_rows = run(parity, src, rates, (f"--valuation-date={DAY}", f"--spot={spot:.17g}"))
        fwds = {r["expiry"]: float(r["forward"]) for r in parity_rows if r["status"] == "ok"}
        if drop:
            from math import exp, log
            ix = all_exp.index(drop)
            left, right = all_exp[ix-1], all_exp[ix+1]
            w = (years(DAY, drop)-years(DAY, left))/(years(DAY, right)-years(DAY, left))
            fwds[drop] = exp((1-w)*log(fwds[left])+w*log(fwds[right]))
        valid = [p for p in held if p.expiry in fwds]
        for p in train:
            if p.expiry not in fwds:
                continue
            f = fwds[p.expiry]
            call = (p.cb+p.ca)/2 if p.strike >= f else (p.pb+p.pa)/2+disc[p.expiry]*(f-p.strike)
            groups[p.expiry].append((p.strike, call))
        with native.open("w") as fp:
            print(len(groups), len(valid), nodes, file=fp)
            for e, group in sorted(groups.items()):
                print(years(DAY,e), fwds[e], disc[e], len(group), file=fp)
                for k, c in sorted(group):
                    print(k, c, file=fp)
            for p in valid:
                print(years(DAY,p.expiry), fwds[p.expiry], disc[p.expiry], p.strike, file=fp)
        p = subprocess.run([pricer, native], check=True, capture_output=True, text=True)
    diagnostics = [line for line in p.stdout.splitlines() if line.startswith("#")]
    rows = list(csv.DictReader(StringIO('\n'.join(line for line in p.stdout.splitlines() if not line.startswith("#")))))
    assert len(rows) == len(valid)
    report = {
        "snapshot":snap, "strikes_held_out_offset":offset if not drop else None,
        "expiry_held_out":drop, "held_out":len(held), "forward_missing":len(held)-len(valid),
        "training_quotes":sum(map(len,groups.values())), "training_expiries":len(groups),
        "ah_slices_converged":sum(", converged=T" in row for row in diagnostics),
        "ah_slices_at_bound":sum(", at bound=T" in row for row in diagnostics),
        "ah_max_training_rms":max(float(row.split("RMS=")[1].split(",")[0]) for row in diagnostics),
    }
    mask = [r["ah_status"]==r["essvi_status"]=="ok" for r in rows]
    report["common_scored"] = sum(mask)
    for method in ("ah","essvi"):
        es = [score(q, fwds[q.expiry], float(r[method+"_call"]),float(r[method+"_put"]))
              for q,r,use in zip(valid,rows,mask) if use]
        report[method] = {"unpriced":sum(r[method+"_status"]!="ok" for r in rows),
                          "rmse":sqrt(sum(e[0]**2 for e in es)/len(es)),
                          "in_bid_ask":sum(e[1] == 0 for e in es),
                          "mean_bid_ask_miss":sum(e[1] for e in es)/len(es)}
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("pricer", type=lambda x: Path(x).resolve())
    p.add_argument("parity", type=lambda x: Path(x).resolve())
    p.add_argument("--nodes", default=1025,type=int)
    p.add_argument("--output", type=Path)
    a=p.parse_args()
    if sha256(a.archive.read_bytes()).hexdigest()!=SHA256:
        raise ValueError("unexpected Cboe ZIP")
    with ZipFile(a.archive) as z:
        rows=[benchmark(a.pricer,a.parity,z,snap,offset,a.nodes,hold)
              for snap in ("1545","eod") for offset,hold in [(4,False),(2,False),(4,True)]]
    report=json.dumps({"quote_date":DAY,"grid_nodes":a.nodes,"cases":rows},indent=2)+"\n"
    if a.output:
        a.output.write_text(report,encoding="utf-8")
    print(report,end="")


if __name__=="__main__":
    main()
