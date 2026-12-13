"""Independent Black prices and held-out portfolio checks for European controls."""
import csv
import io
import math
from pathlib import Path
import subprocess
import sys
import tempfile

EXE = str(Path(sys.argv[1]).resolve())
FIX = Path(__file__).resolve().parents[1] / "fixtures" / "hybrid_mixed_csv"


def run(pos, scn, model, exercise="-", dividends="-", flag=None):
    args = [EXE,pos,scn,model,exercise,"-",dividends]
    if flag:
        args.append(flag)
    proc = subprocess.run(list(map(str,args)), text=True, capture_output=True, check=False)
    assert proc.returncode == 0, (proc.stderr,proc.stdout)
    rows = list(csv.DictReader(io.StringIO(proc.stdout)))
    assert all(None not in r and None not in r.values() for r in rows)
    return {(r["scenario"],r["id"]):r for r in rows}


def near(x,y,tol=2e-11):
    assert abs(float(x)-float(y)) <= tol, (x,y,tol)


def put(spot):
    r,q,v = .035,.02,.23
    d1 = (math.log(spot/100)+r-q+v*v/2)/v
    d2 = d1-v
    cdf=lambda x: .5*math.erfc(-x/math.sqrt(2))
    return 100*math.exp(-r)*cdf(-d2)-spot*math.exp(-q)*cdf(-d1)


def endpoints(rows):
    for scene in ("BASE","shock"):
        rows_s=[row for (s,_),row in rows.items() if s==scene]
        tr=rows[scene,"TOTAL"]
        for field in ("position_value","pnl"):
            near(tr[field],sum(float(r[field]) for r in rows_s if r is not tr))
    near(rows["shock","TOTAL"]["pnl"],float(rows["shock","TOTAL"]["position_value"])-
         float(rows["BASE","TOTAL"]["position_value"]))


with tempfile.TemporaryDirectory(prefix="qf european cv ") as directory:
    d=Path(directory)
    pos,scn,model,exercise,cash=[d/(k+".csv") for k in ("positions","scenarios","model","exercise","cash")]
    for f in (pos,scn,model,exercise):
        f.write_bytes((FIX/f.name).read_bytes())
    full_pos=pos.read_text()
    header,b,e=full_pos.splitlines()
    full_model=model.read_text()
    flag="--european-cv"
    # With only a European, the control and the ordinary payoff are
    # the same sample. Beta=1 recovers the exact option price pathwise.
    pos.write_text(header+"\n"+e+"\n")
    exact=run(pos,scn,model,flag=flag)
    for name,spot in (("BASE",100),("shock",94)):
        near(exact[name,"E"]["unit_price"],put(spot))
        near(exact[name,"TOTAL"]["cv_beta"],1)
        near(exact[name,"TOTAL"]["portfolio_se"],0)
        near(exact[name,"TOTAL"]["paired_pnl_se"],0)
    endpoints(exact)

    # One Bermudan can use the matched European payoff without holding it.
    pos.write_text(header+"\n"+b+"\n")
    vanilla=run(pos,scn,model,exercise)
    adjusted=run(pos,scn,model,exercise,flag=flag)
    endpoints(adjusted)
    base,shock=(adjusted[s,"TOTAL"] for s in ("BASE","shock"))
    assert int(shock["cv_pilot_paths"])==8192
    near(shock["cv_beta"],base["cv_beta"])
    assert .75<float(shock["cv_beta"])<1.1
    near(base["position_value"],8.2654806154,.04)
    near(shock["position_value"],11.1598004782,.04)
    assert float(shock["portfolio_se"]) < .5*float(vanilla["shock","TOTAL"]["portfolio_se"])
    assert float(shock["paired_pnl_se"]) < .94*float(vanilla["shock","TOTAL"]["paired_pnl_se"])

    # A signed European hedge does not erase the Bermudan's control.
    pos.write_text(full_pos)
    hedged=run(pos,scn,model,exercise,flag=flag)
    endpoints(hedged)
    assert hedged["shock","B"]["european_cv"] == "applied"
    assert hedged["shock","E"]["european_cv"] == "not_applied"
    assert -.25<float(hedged["shock","TOTAL"]["cv_beta"])<0
    near(hedged["shock","TOTAL"]["pnl"],.0638466293,.04)

    # Exact mean is required in every scenario. A cash drop before
    # payoff in a stress prevents applying this control to either leg.
    cash.write_text("scenario,ex_date,amount\nshock,2027-10-01,4\n")
    a=run(pos,scn,model,exercise,cash,flag)
    b=run(pos,scn,model,exercise,cash)
    for row in a.values():
        assert row.pop("european_cv")=="not_applied"
        row.pop("cv_beta")
        row.pop("cv_pilot_paths")
    assert a==b

    # No analytic anchor for an approximate stochastic-volatility path law.
    h,re=full_model.splitlines()
    fields=re.split(",")
    fields[7]=".3"
    model.write_text(h+"\n"+",".join(fields)+"\n")
    a=run(pos,scn,model,exercise,flag=flag)
    b=run(pos,scn,model,exercise)
    for row in a.values():
        assert row.pop("european_cv")=="not_applied"
        row.pop("cv_beta")
        row.pop("cv_pilot_paths")
    assert a==b

print("European control: exact European recovery, pilot coefficient, signed P&L, and fallback checks passed")
