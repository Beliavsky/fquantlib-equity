"""Matched AH/eSSVI local-vol experiment and an independent lognormal oracle."""
import argparse
from collections import defaultdict
import csv
from hashlib import sha256
from io import StringIO
import json
from math import erf, exp, log, pi, sqrt
from pathlib import Path
import subprocess
import tempfile
from zipfile import ZipFile

from benchmark_cboe_density import DAY, RATES, SHA256, read_cboe_pool
from benchmark_spx_holdout import PAIR_HEADER, discount_from_curve, run, select_panel, years


def black(side, f, k, d, sd):
    if sd == 0:
        return d*max(side*(f-k),0)
    a=log(f/k)/sd+sd/2
    b=a-sd
    n=lambda x:.5*(1+erf(x/sqrt(2)))
    return d*side*(f*n(side*a)-k*n(side*b))


def synthetic(skew):
    s=100.
    groups=[]
    for t,f,d in ((.25,100.9,.989),(.50,101.5,.977),(.75,102.2,.965)):
        strikes=[]
        for i in range(-6,7):
            x=i*.030
            vol=.23
            if skew:
                theta=.23**2*t
                rho=-.58
                z=x*.38/(theta**.25*(1+theta)**.75)
                vol=sqrt(theta*(1+rho*z+sqrt(1+2*rho*z+z*z))/(2*t))
            k=f*exp(x)
            strikes.append((k,black(1,f,k,d,vol*sqrt(t))))
        groups.append((t,f,d,strikes))
    return s,groups,[(side,k) for side in (-1,1) for k in (86.,94.,100.,108.,116.)]


def panel(s,groups,queries,decisions,settings):
    short,wing,nodes,nx,nt=settings
    rows=[(len(groups),len(queries),len(decisions),s,short,wing,nodes,nx,nt)]
    for t,f,d,group in groups:
        rows.append((t,f,d,len(group)))
        rows.extend(group)
    rows.extend(queries)
    rows.extend((t,) for t in decisions)
    return '\n'.join(' '.join(f'{i:.17g}' for i in row) for row in rows)+'\n'


def prices(exe,data,decisions,settings):
    with tempfile.TemporaryDirectory() as tmp:
        path=Path(tmp)/'panel.txt'
        path.write_text(panel(*data,decisions,settings),encoding='ascii')
        p=subprocess.run([exe,path],capture_output=True,text=True,timeout=180)
    if p.returncode:
        raise RuntimeError(p.stdout+p.stderr)
    rows=list(csv.DictReader(StringIO('\n'.join(r for r in p.stdout.splitlines() if not r.startswith('#')))))
    assert len(rows)==len(data[2])
    rows=[{k:float(v) for k,v in r.items()} for r in rows]
    a,e=p.stdout.splitlines()[0].split(";")
    return rows,dict(ah_fit_rms=float(a.split("=")[1]),essvi_fit_rms=float(e.split("=")[1]))


def independent_one_decision(side,k):
    from scipy.integrate import quad
    # Decision at a curve node, nonflat deterministic carry. Same GBM law
    # as Black when both surfaces are given a constant-volatility target.
    u,f0,d0=.25,100.9,.989
    t,f1,d1=.75,102.2,.965
    sigma=.23
    def integrand(z):
        s=f0*exp(-.5*sigma**2*u+sigma*sqrt(u)*z)
        hold=black(side,s*f1/f0,k,d1/d0,sigma*sqrt(t-u))
        return max(side*(s-k),hold)*exp(-.5*z*z)/sqrt(2*pi)
    return d0*quad(integrand,-11,11,epsabs=1e-10,limit=200)[0]


def market_data(archive,parity):
    if sha256(archive.read_bytes()).hexdigest()!=SHA256:
        raise ValueError("Unexpected Cboe sample checksum")
    with ZipFile(archive) as z:
        spot,pool=read_cboe_pool(z,"eod")
    panel_=select_panel(pool,DAY)
    ds={e:discount_from_curve(DAY,e,RATES) for e in {p.expiry for p in panel_}}
    with tempfile.TemporaryDirectory() as tmp:
        qs,rs=(Path(tmp)/name for name in ("quotes.csv","rates.csv"))
        with qs.open("w",newline="") as f:
            w=csv.writer(f)
            w.writerow(PAIR_HEADER)
            w.writerows(p.csv_row() for p in panel_)
        with rs.open("w",newline="") as f:
            w=csv.writer(f)
            w.writerow(("date","discount"))
            w.writerows(sorted(ds.items()))
        fwds={r["expiry"]:float(r["forward"]) for r in run(parity,qs,rs,(f"--valuation-date={DAY}",f"--spot={spot:.17g}"))
              if r["status"]=="ok"}
    grouped=defaultdict(list)
    for p in panel_:
        f=fwds[p.expiry]
        c=(p.cb+p.ca)/2 if p.strike>=f else (p.pb+p.pa)/2+ds[p.expiry]*(f-p.strike)
        grouped[p.expiry].append((p.strike,c))
    groups=[(years(DAY,e),fwds[e],ds[e],g) for e,g in sorted(grouped.items())]
    f=groups[-1][1]
    return spot,groups,[(s,f*exp(x)) for s in (-1,1) for x in (-.075,-.0375,0.,.0375,.075)]


def summarize(rows,fit):
    for r in rows:
        assert min(r["ah_premium"],r["essvi_premium"])>=-1e-7, r
    return {**fit,"rows":len(rows),
            "max_abs_european_gap":max(abs(r["ah_euro"]-r["essvi_euro"]) for r in rows),
            "ah_reprice_max":max(abs(r["ah_euro"]-r["ah_anchor"]) for r in rows),
            "essvi_reprice_max":max(abs(r["essvi_euro"]-r["essvi_anchor"]) for r in rows),
            "max_abs_bermudan_gap":max(abs(r["ah_berm"]-r["essvi_berm"]) for r in rows),
            "max_abs_premium_gap":max(abs(r["premium_gap"]) for r in rows),
            "atm_put":min((r for r in rows if r["side"] == -1),key=lambda r:abs(r["strike"]-rows[2]["strike"]))}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("exe",type=lambda s:Path(s).resolve())
    p.add_argument("--cboe",type=Path)
    p.add_argument("--parity",type=lambda s:Path(s).resolve())
    p.add_argument("--output",type=Path)
    p.add_argument("--fixture",type=Path)
    a=p.parse_args()
    flat=synthetic(False)
    settings=(.035,.20,1537,560,1100)
    rows,fit=prices(a.exe,flat,[.25],settings)
    report={"flat_one":summarize(rows,fit)}
    for m in ("ah","essvi"):
        report["flat_one"][m+"_exact_berm_max_error"]=max(
            abs(r[m+"_berm"]-independent_one_decision(r["side"],r["strike"])) for r in rows)
    assert report["flat_one"]["essvi_exact_berm_max_error"]<.004
    assert report["flat_one"]["ah_exact_berm_max_error"]<.15
    skew=synthetic(True)
    decisions=[.1875,.375,.5625]
    if a.fixture:
        a.fixture.write_text(panel(*skew,decisions,settings),encoding="ascii")
    for name,config in [("skew_base",settings),("skew_refined",(.035,.20,3073,840,1700)),
                        ("skew_wider",(.045,.25,1537,560,1100))]:
        rows,fit=prices(a.exe,skew,decisions,config)
        report[name]=summarize(rows,fit)
    if a.cboe:
        if not a.parity:
            p.error("--cboe requires --parity")
        data=market_data(a.cboe,a.parity)
        t=data[1][-1][0]
        for name,config in [("cboe_base",(.019,.12,1537,560,1100)),
                            ("cboe_fd_only",(.019,.12,1537,840,1700)),
                            ("cboe_refined",(.019,.12,3073,840,1700)),
                            ("cboe_wider",(.022,.15,1537,560,1100))]:
            rows,fit=prices(a.exe,data,[t/4,t/2,3*t/4],config)
            item=summarize(rows,fit)
            # Do not publish individual vendor-derived market prices/strikes.
            item.pop("atm_put")
            report[name]=item
    out=json.dumps(report,indent=2)+"\n"
    if a.output:
        a.output.write_text(out,encoding="utf-8")
    print(out,end="")


if __name__=="__main__":
    main()
