"""Check mixed-engine routing, signed prices and paired Monte Carlo errors."""
import csv
import io
import math
from pathlib import Path
import subprocess
import sys
import tempfile

EXE = str(Path(sys.argv[1]).resolve())
FIX = Path(__file__).resolve().parents[1] / "fixtures"


def run(pos, scn, mod, exercise="-", curves="-", dividends="-", flag=None, code=0):
    args = [EXE, pos, scn, mod, exercise, curves, dividends]
    if flag:
        args.append(flag)
    p = subprocess.run(list(map(str, args)), capture_output=True, text=True, check=False)
    assert p.returncode == code, (p.returncode, p.stderr, p.stdout)
    reader = list(csv.DictReader(io.StringIO(p.stdout)))
    assert all(None not in r and None not in r.values() for r in reader)
    return {(r["scenario"], r["id"]): r for r in reader}


def near(x, y, tol=2e-11):
    assert abs(float(x)-float(y)) <= tol, (x, y, tol)


with tempfile.TemporaryDirectory(prefix="qf mixed ") as d:
    d = Path(d)
    pos, scn, mod, ex, div = [d / (p+".csv") for p in ("pos","scn","mod","ex","div")]
    pos_header = "id,side,strike,expiry,quantity,multiplier,exercise_cash,expiry_cash\n"
    b = "B,P,100,2027-12-06,1,1,PRE,POST\n"
    e = "E,P,100,2027-12-06,-1,1,PRE,POST\n"
    ex_header = "id,date\n"
    b_ex = "B,2027-06-06\n"
    for target, name in ((pos,"positions"),(scn,"scenarios"),(mod,"model"),(ex,"exercise")):
        target.write_bytes((FIX/"hybrid_mixed_csv"/(name+".csv")).read_bytes())
    mixed = run(pos,scn,mod,ex,flag="--mixed")
    both = run(pos,scn,mod,ex)
    pos.write_text(pos_header+b)
    residual = run(pos,scn,mod,ex)
    for name in ("BASE","shock"):
        br, er, tr = (mixed[name,k] for k in ("B","E","TOTAL"))
        assert [r["engine"] for r in (br,er,tr)] == ["monte_carlo","bsm_hw","mixed"]
        assert er["early_exercise_fraction"] == ""
        for field in ("unit_price","pnl","early_exercise_fraction"):
            near(br[field],residual[name,"B"][field])
        for field in ("pnl","position_value"):
            near(tr[field],float(br[field])+float(er[field]))
        for field in ("portfolio_se","paired_pnl_se"):
            near(tr[field],residual[name,"TOTAL"][field])
    assert abs(float(mixed["shock","TOTAL"]["pnl"])-.0638466293) < .04
    mixed_se = float(mixed["shock","TOTAL"]["paired_pnl_se"])
    both_se = float(both["shock","TOTAL"]["paired_pnl_se"])
    near(mixed_se,.00415233*math.sqrt(1e6/240000),.0006)
    near(both_se,.00354662*math.sqrt(1e6/240000),.0006)
    assert both_se < mixed_se

    # Two identical simulated legs with opposite quantities cancel on every path.
    pos.write_text(pos_header+b+e+"B2,P,100,2027-12-06,-1,1,PRE,POST\n")
    ex.write_text(ex_header+b_ex+"B2,2027-06-06\n")
    cancel = run(pos,scn,mod,ex,flag="--mixed")
    for name in ("BASE","shock"):
        tr=cancel[name,"TOTAL"]
        near(tr["portfolio_se"],0)
        near(tr["paired_pnl_se"],0)
        near(tr["pnl"],cancel[name,"E"]["pnl"])
    # A future dividend must not extend the MC grid if only an analytic leg reaches it.
    ex.write_text(ex_header+b_ex)
    pos.write_text(pos_header+b+"E,P,100,2028-12-05,-1,1,PRE,PRE\n")
    div.write_text("scenario,ex_date,amount\nBASE,2028-12-05,8\n")
    future = run(pos,scn,mod,ex,dividends=div,flag="--mixed")
    assert future["BASE","E"]["engine"] == "bsm_hw"
    near(future["shock","TOTAL"]["paired_pnl_se"],mixed_se)

    # One stress adds cash before the European payoff. Hold the Monte Carlo
    # route fixed across BASE and stress even though BASE cash is zero.
    pos.write_text(pos_header+b+e)
    div.write_text("scenario,ex_date,amount\nshock,2027-08-01,3\n")
    all_mc = run(pos,scn,mod,ex,dividends=div)
    routed = run(pos,scn,mod,ex,dividends=div,flag="--mixed")
    assert all(r.pop("engine")=="monte_carlo" for r in routed.values())
    assert routed == all_mc

    # Heston analytic endpoint; model differs from the frozen-vol benchmark.
    f=FIX/"hybrid_heston_csv"
    args=(f/"positions.csv",f/"scenarios.csv",f/"model.csv","-",f/"curves.csv")
    routed=run(*args,flag="--mixed")
    analytic=run(*args,flag="--heston-hw=only")
    for key,row in routed.items():
        assert row["engine"] == "heston_hw"
        for field in ("unit_price","position_value","pnl"):
            assert row[field] == analytic[key]["heston_hw_"+field] or (
                field=="pnl" and abs(float(row[field])-float(analytic[key]["heston_hw_"+field])) < 1e-12)
        if key[1]=="TOTAL":
            near(row["portfolio_se"],0)
            near(row["paired_pnl_se"],0)
    # A true mixed stochastic-volatility book: analytic Heston leg and
    # simulated longer leg, with the original Heston inputs unchanged.
    pos.write_bytes((f/"positions.csv").read_bytes())
    ex.write_text(ex_header+"long,2028-07-01\n")
    res=run(pos,f/"scenarios.csv",f/"model.csv",ex,f/"curves.csv",flag="--mixed")
    assert res["BASE","short"]["engine"] == "heston_hw"
    assert res["BASE","long"]["engine"] == "monte_carlo"
    near(res["BASE","short"]["unit_price"],analytic["BASE","short"]["heston_hw_unit_price"])

    # Missing coverage of the remaining simulated expiry does not hide
    # an independently priced shorter leg.
    partial_curves=d/"partial.csv"
    curves=(f/"curves.csv").read_text()
    partial_curves.write_text("\n".join(line for line in curves.splitlines()
                                       if "2029-12-31" not in line)+"\n")
    partial=run(pos,f/"scenarios.csv",f/"model.csv",ex,partial_curves,flag="--mixed",code=2)
    assert partial["BASE","short"]["status"] == "ok"
    assert partial["BASE","long"]["status"] == "beyond_curve_last_pillar"
    assert partial["BASE","TOTAL"]["position_value"] == ""

    # A frozen-volatility benchmark is not a permissible analytic replacement.
    h, model_row=(f/"model.csv").read_text().splitlines()
    model_fields=model_row.split(",")
    model_fields[11]="0.45"
    mod.write_text(h+"\n"+",".join(model_fields)+"\n")
    correlated=(pos,f/"scenarios.csv",mod,"-",f/"curves.csv")
    full=run(*correlated)
    routed=run(*correlated,flag="--mixed")
    assert all(r.pop("engine")=="monte_carlo" for r in routed.values())
    assert routed == full

print(f"Mixed CSV: endpoints, fixed routing, cancellation passed; hedge paired SE {mixed_se:.6f} mixed vs {both_se:.6f} all-MC")
