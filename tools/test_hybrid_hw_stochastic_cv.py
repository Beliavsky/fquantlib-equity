"""Independent Gaussian level/paired moments for a dated BSM/Hull–White book."""
import csv
import datetime as dt
import io
import math
from pathlib import Path
import subprocess
import sys
import tempfile

EXE=str(Path(sys.argv[1]).resolve())
FIX=Path(__file__).resolve().parents[1]/"fixtures"/"hybrid_stochastic_cv_csv"


def normal(x):
    return math.erfc(-x/math.sqrt(2))/2


def gaussian(t,h,rho):
    """Tilted lognormal stock moments under a common h-forward measure."""
    a,eta,sigma,r,q,k=.22,.09,.25,.04,.012,105
    b1=-math.expm1(-a*t)/a
    b2=-math.expm1(-2*a*t)/(2*a)
    br=-math.expm1(-a*(h-t))/a
    v=sigma**2*t+eta**2*(t-2*b1+b2)/a**2+2*rho*sigma*eta*(t-b1)/a
    u=(br*eta)**2*b2
    c=br*(eta**2*(b1-b2)/a+rho*sigma*eta*b1)
    mu=math.log(100)+(r-q)*t-v/2-c
    df=math.exp(-r*t)
    g=math.exp(-.012*t)
    cut,high=math.log(k),math.log(k/.93)
    neg=-float("inf")

    def moment(j,p,lo,hi):
        center=mu+p*c+j*v
        integral=normal((hi-center)/math.sqrt(v))-normal((lo-center)/math.sqrt(v))
        return df**p*math.exp(p*(p-1)*u/2+j*(mu+p*c)+j*j*v/2)*integral

    def first(a,b,lo,hi):
        return a*moment(0,1,lo,hi)+b*moment(1,1,lo,hi)

    def squared(a,b,lo,hi):
        return a*a*moment(0,2,lo,hi)+2*a*b*moment(1,2,lo,hi)+b*b*moment(2,2,lo,hi)

    base=first(k,-1,neg,cut)
    stress=first(g*k,-g*.93,neg,high)
    pnl=stress-base
    sd=math.sqrt(squared(k,-1,neg,cut)-base**2)
    paired=math.sqrt(squared((g-1)*k,1-.93*g,neg,cut)+squared(g*k,-g*.93,cut,high)-pnl*pnl)
    return base, stress, pnl, sd, paired


with tempfile.TemporaryDirectory(prefix="qf hull white cv ") as folder:
    d=Path(folder)
    pos,scn,mod,ex=[d/(n+".csv") for n in ("positions","scenarios","model","exercise")]
    for target in (pos,scn,mod,ex):
        target.write_bytes((FIX/target.name).read_bytes())
    header, short, long=pos.read_text().splitlines()
    model_head, model_data=mod.read_text().splitlines()
    model_fields=model_data.split(",")
    days=dt.date.fromisoformat
    t0=days(model_fields[0])
    t,h=[(days(line.split(",")[3])-t0).days/365 for line in (short,long)]
    assert (t,h)==(2,7)
    assert abs(gaussian(t,h,-.65)[0]-11.24816011)<1e-8

    def set_model(rho,steps=6,pricing=90000,sigma=.25,xi=0):
        fields=model_fields[:]
        fields[4],fields[6]=[str(sigma**2)]*2
        fields[8],fields[11]=str(xi),str(rho)
        fields[13],fields[14]=str(pricing),str(steps)
        mod.write_text(model_head+"\n"+",".join(fields)+"\n")

    def run(flag="",exercise="-",curves="-"):
        args=[EXE,pos,scn,mod,exercise,curves]
        if flag:
            args.append(flag)
        p=subprocess.run(list(map(str,args)),capture_output=True,text=True,check=False)
        assert p.returncode==0,(p.stderr,p.stdout)
        rows=list(csv.DictReader(io.StringIO(p.stdout)))
        assert all(None not in r and None not in r.values() for r in rows)
        return {(r["scenario"],r["id"]):r for r in rows}

    def near(x,y,tol):
        assert abs(float(x)-float(y))<=tol,(x,y,tol)

    def verify_raw(rows,rho,horizon,expiry,paths):
        base,stress,pnl,sd,pair=gaussian(expiry,horizon,rho)
        r0,r1=[rows[s,"TOTAL"] for s in ("BASE","shock")]
        near(r0["position_value"],base,4.7*sd/math.sqrt(paths))
        near(r1["position_value"],stress,4.7*float(r1["portfolio_se"]))
        near(r1["pnl"],pnl,4.7*pair/math.sqrt(paths))
        near(float(r0["portfolio_se"])*math.sqrt(paths),sd,sd*.04)
        near(float(r1["paired_pnl_se"])*math.sqrt(paths),pair,pair*.04)

    # Raw path checks are deliberately before any control. The long
    # zero-quantity leg sets the numeraire without contaminating the SD
    # of the short payoff. Coarse and fine grids must give the same law.
    paths=90000
    for rho in (-.65,0,.65):
        for steps in (3,18):
            set_model(rho,steps,paths)
            pos.write_text("\n".join((header,short,long))+"\n")
            verify_raw(run(),rho,h,t,paths)
        set_model(rho,6,paths)
        pos.write_text("\n".join((header,short))+"\n")
        verify_raw(run(),rho,t,t,paths)
        pos.write_text("\n".join((header,long.replace(",0,1,",",1,1,")))+"\n")
        verify_raw(run(),rho,h,h,paths)

    # An earlier payoff under a later numeraire is also controlled,
    # but the raw check above is what validates the expectation.
    pos.write_text("\n".join((header,short,long))+"\n")
    set_model(-.65,6,60000)
    exact=run("--european-cv")
    for scenario,val in zip(("BASE","shock"),gaussian(t,h,-.65)[:2]):
        r=exact[scenario,"TOTAL"]
        assert r["european_cv"]=="applied"
        near(r["position_value"],val,2e-10)
        near(r["cv_beta"],1,2e-12)
        near(r["portfolio_se"],0,2e-12)
        near(r["paired_pnl_se"],0,2e-12)

    # Intermediate curve pillars leave the eligible European endpoints
    # unchanged when the maturity factors are held fixed.
    cur=d/"curves.csv"
    rows=["scenario,kind,date,discount_factor"]
    for kind,r,mid in (("rate",.04,.07),("yield",.012,-.01)):
        rows.append(f"BASE,{kind},2027-12-06,{math.exp(-mid):.17g}")
        for expiry,years in (("2028-12-05",t),("2033-12-04",h)):
            rows.append(f"BASE,{kind},{expiry},{math.exp(-r*years):.17g}")
    cur.write_text("\n".join(rows)+"\n")
    verify_raw(run(curves=cur),-.65,h,t,60000)
    dated=run("--european-cv",curves=cur)
    for scenario in ("BASE","shock"):
        near(dated[scenario,"TOTAL"]["position_value"],exact[scenario,"TOTAL"]["position_value"],2e-10)

    raw=run(exercise=ex)
    adjusted=run("--european-cv",ex)
    r0,r1=adjusted["BASE","TOTAL"],adjusted["shock","TOTAL"]
    assert float(adjusted["BASE","short"]["early_exercise_fraction"])>.03
    assert r1["european_cv"]=="applied"
    assert 0<float(r1["portfolio_se"])<float(raw["shock","TOTAL"]["portfolio_se"])*.85
    assert 0<float(r1["paired_pnl_se"])<float(raw["shock","TOTAL"]["paired_pnl_se"])*.99
    near(r1["pnl"],float(r1["position_value"])-float(r0["position_value"]),2e-11)
    print(f"Stochastic-rate Bermudan paired SE: {raw['shock','TOTAL']['paired_pnl_se']} -> {r1['paired_pnl_se']}")

    # The terminal correlation is clipped on this sparse grid. The CV
    # must return the original MC estimate, not silently impose a mean
    # from an unclipped Gaussian law.
    set_model(.13,2,4096,sigma=.003,xi=.99)
    raw=run()
    clipped=run("--european-cv")
    for row in clipped.values():
        assert row.pop("european_cv")=="not_applied"
        row.pop("cv_pilot_paths")
        row.pop("cv_beta")
    assert raw==clipped
print("Stochastic-rate European controls: independent Gaussian payoff moments, horizons and clipping passed")
