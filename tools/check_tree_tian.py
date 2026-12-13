"""Compare Tian to QuantLib and time whole strips at sustained price tolerances."""
import argparse
import csv
from dataclasses import asdict
from io import StringIO
import json
from pathlib import Path
import subprocess

import QuantLib as ql

from check_tree_leisen_reimer import Contract, STEPS, instrument

METHODS = {"crr": 1, "lr": 3, "joshi4": 4, "tian": 5}
TOLERANCES = (.01,.001)


def run_batch(exe, jobs):
    lines=[str(len(jobs))]
    counts=[]
    for panel,method,n,mode in jobs:
        c=Contract(**panel[0]["case"])
        counts.append(len(panel))
        lines.append(f"{mode} {method} {int(c.american)} {n} {len(panel)} {c.s} {c.days/365:.17g} {c.r} {c.q} {c.vol}")
        lines.extend(f'{x["case"]["side"]} {x["case"]["k"]}' for x in panel)
    rows=list(csv.DictReader(StringIO(subprocess.check_output([exe],input="\n".join(lines)+"\n",text=True))))
    assert len(rows)==sum(counts)
    result=[]
    off=0
    for count in counts:
        result.append(rows[off:off+count])
        off+=count
    return result


def wide_panel(today):
    out=[]
    for k in range(70,131,3):
        for side in (-1,1):
            c=Contract(side,True,365,.06,.02,.35,float(k))
            opt,process=instrument(c,today)
            opt.setPricingEngine(ql.FdBlackScholesVanillaEngine(process,1400,1600,2))
            coarse=opt.NPV()
            opt.setPricingEngine(ql.FdBlackScholesVanillaEngine(process,3200,2500,2))
            fine=opt.NPV()
            gap=abs(fine-coarse)
            if gap>.0002:
                opt.setPricingEngine(ql.FdBlackScholesVanillaEngine(process,6000,3000,2))
                finer=opt.NPV()
                gap=abs(finer-fine)
                fine=finer
            assert gap<.0004, (c,gap)
            out.append(dict(case=asdict(c),ref=fine,ref_gap=gap))
    return out


def first_full(seq, tol):
    ans=None
    for n,err in reversed(list(zip(STEPS,seq,strict=True))):
        if err is None or err>tol:
            break
        ans=n
    return ans


def run(exe,baseline,check_values):
    ql.Settings.instance().evaluationDate=today=ql.Date(2,1,2025)
    rows=json.loads(baseline.read_text())["rows"]
    panels={}
    for row in rows:
        c=Contract(**row["case"])
        key=f'{"am" if c.american else "eu"}_{c.days}d_r{c.r:g}_q{c.q:g}_v{c.vol:g}'
        panels.setdefault(key,[]).append(row)
    panels["am_42_prices"]=wide_panel(today)
    same_grid_error=[]
    max_control_change=0.
    max_shared_gap=0.
    timed=[]
    panel_reports={}
    for key,panel in panels.items():
        jobs=[(panel,method,n,0) for method in METHODS.values() for n in STEPS]
        result=run_batch(exe,jobs)
        errors={name:[] for name in METHODS}
        study={name:[] for name in METHODS}
        for (name,_),offset in zip(METHODS.items(),range(0,len(jobs),len(STEPS)),strict=True):
            for ix,n in enumerate(STEPS):
                group=result[offset+ix]
                status=[int(a["status"]) for a in group]
                vals=[float(a["price"]) if st==0 else None for a,st in zip(group,status,strict=True)]
                err=max(abs(v-c["ref"])+c["ref_gap"] for v,c in zip(vals,panel,strict=True)) if all(v is not None for v in vals) else None
                errors[name].append(err)
                study[name].append(dict(steps=n,prices=vals,status=status))
                if key=="am_42_prices" or name=="tian":
                    continue
                for a,v,st in zip(panel,vals,status,strict=True):
                    old=a["native_"+name][ix]
                    if name=="joshi4":
                        assert st==old[2]
                    if v is not None:
                        max_control_change=max(max_control_change,abs(v-old[0]))
        targets={str(tol):{name:first_full(e,tol) for name,e in errors.items()} for tol in TOLERANCES}
        panel_reports[key]=dict(cases=[{x:r[x] for x in ("case","ref","ref_gap")} for r in panel],errors=errors,
                                study=study,matched=targets)
        if key.startswith("am_"):
            timed.extend((key,str(tol),name,n,1) for tol in TOLERANCES for name,n in targets[str(tol)].items() if n is not None)
        if key=="am_42_prices":
            timed.extend((key,"fixed_257",name,257,mode) for name in ("crr","tian") for mode in (1,2))
        for row,j in zip(panel,range(len(panel)),strict=True):
            opt,process=instrument(Contract(**row["case"]),today)
            for n in (17,65,257):
                v=study["tian"][STEPS.index(n)]["prices"][j]
                opt.setPricingEngine(ql.BinomialVanillaEngine(process,"tian",n))
                same_grid_error.append(abs(opt.NPV()-v))
        for n in (17,257):
            base=study["tian"][STEPS.index(n)]["prices"]
            seq=run_batch(exe,[(panel,5,n,2),(panel,1,n,2)])
            max_shared_gap=max(max_shared_gap,max(abs(a-float(b["price"])) for a,b in zip(base,seq[0],strict=True)))
            base=study["crr"][STEPS.index(n)]["prices"]
            max_shared_gap=max(max_shared_gap,max(abs(a-float(b["price"])) for a,b in zip(base,seq[1],strict=True)))
    assert len(same_grid_error)==558 and max(same_grid_error)<2.e-8, max(same_grid_error)
    assert max_control_change<1.e-9 and max_shared_gap<1.e-9
    if check_values:
        # Timing file includes only price-verified methods at the selected grid.
        jobs=[(panels[key],METHODS[name],n,mode) for key,_,name,n,mode in timed]
        for (key,target,name,n,mode),got in zip(timed,run_batch(exe,jobs),strict=True):
            study=panel_reports[key]["study"][name][STEPS.index(n)]["prices"]
            assert all(int(r["status"])==0 and abs(float(r["price"])-v)<1.e-9
                       for r,v in zip(got,study,strict=True))
            sec=float(got[0]["seconds"])
            assert sec>0
            panel_reports[key].setdefault("timings",[]).append(dict(target=target,scheme=name,steps=n,
                                                                  mode=mode,seconds=sec))
    return dict(quantlib_checks=len(same_grid_error),max_quantlib_error=max(same_grid_error),
                prior_price_max_change=max_control_change,shared_scalar_max_gap=max_shared_gap,steps=STEPS,
                panels=panel_reports)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("exe",type=Path)
    p.add_argument("--baseline",type=Path,default=Path("benchmarks/tree_joshi4.json"))
    p.add_argument("--output",type=Path)
    p.add_argument("--skip-timing",action="store_true")
    a=p.parse_args()
    if ql.__version__!="1.44":
        raise SystemExit("Expected QuantLib 1.44")
    report=run(str(a.exe.resolve(strict=True)),a.baseline,not a.skip_timing)
    print({k:v for k,v in report.items() if k!="panels"})
    for k,panel in report["panels"].items():
        print(k,panel["matched"])
    print("42-price strip timings:",report["panels"]["am_42_prices"].get("timings",[]))
    if a.output:
        a.output.write_text(json.dumps(report,indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main()
