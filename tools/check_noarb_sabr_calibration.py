"""Reproduce fixed-beta fit and strictly out-of-range wing comparisons."""
import argparse
import csv
import io
import json
import math
from pathlib import Path
import subprocess
import tempfile
from time import perf_counter

import QuantLib as ql


def rms(entries):
    return math.sqrt(sum(x*x for x in entries)/len(entries))


def ref_price(smile, strike, df):
    side = ql.Option.Put if strike < 100 else ql.Option.Call
    return smile.optionPrice(strike, side, df)


def run_one(binary, table, fd, days, beta, sigma, nu, rho, noise, kind, weighted):
    f, df = 100., .97
    t = days/365
    alpha = sigma*f**(1-beta)
    truth = [alpha, beta, nu, rho]
    train = [60., 70., 80., 90., 100., 110., 120., 130., 140.]
    query = [15., 25., 35., 45., 55., 150., 160., 175., 190.]
    fd_difference = None
    if kind == "FD":
        fd_strikes = train+query
        levels = []
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/"fd.txt"
            for nx,ny,nt in [(450,115,300),(750,160,500)]:
                path.write_text(f"{len(fd_strikes)} {nx} {ny} {nt} 6\n"+"".join(
                    f"{-1 if k < f else 1} {f} {k} {t:.17g} {-math.log(df)/t:.17g} "
                    f"{alpha:.17g} {beta} {nu} {rho} 0\n" for k in fd_strikes))
                output = subprocess.check_output([fd,str(path)],text=True)
                levels.append([float(row["price"]) for row in csv.DictReader(io.StringIO(output))])
        prices = levels[-1]
        fd_difference = max(abs(a-b) for a,b in zip(*levels))
        target = [ql.blackFormulaImpliedStdDev(
            ql.Option.Put if k < f else ql.Option.Call, k, f, price, df
        )/math.sqrt(t) for k,price in zip(train,prices[:len(train)])]
        refs=prices[len(train):]
    elif kind == "Doust":
        smile = ql.NoArbSabrSmileSection(t, f, truth)
        # Invert premium directly rather than calling volatility() with its Hagan fallback.
        target = [ql.blackFormulaImpliedStdDev(
            ql.Option.Put if k < f else ql.Option.Call, k, f, ref_price(smile,k,df), df
        )/math.sqrt(t) for k in train]
        refs = [ref_price(smile,k,df) for k in query]
    else:
        target = [ql.sabrVolatility(k,f,t,*truth) for k in train]
        refs = [ql.blackFormula(ql.Option.Put if k < f else ql.Option.Call,
                k,f,ql.sabrVolatility(k,f,t,*truth)*math.sqrt(t),df) for k in query]
    target = [v+noise*e for v,e in zip(target,[1,-1,.4,-.5,0,.9,-1,.6,-.5])]
    text = f"{len(train)} {len(query)} {f} {t:.17g} {df} {beta} {int(weighted)}\n"
    text += "".join(f"{k} {v:.17g}\n" for k,v in zip(train,target))
    text += "".join(f"{-1 if k < f else 1} {k}\n" for k in query)
    with tempfile.TemporaryDirectory() as folder:
        panel = Path(folder) / "panel.txt"
        panel.write_text(text)
        st = perf_counter()
        proc = subprocess.run([binary,str(panel),table],text=True,capture_output=True,check=True)
        elapsed = perf_counter()-st
    a,b,*lines = proc.stdout.splitlines()
    da, ha = [[float(x) for x in line.split(",")[1:]] for line in (a,b)]
    rows = list(csv.DictReader(io.StringIO("\n".join(lines))))
    assert all(int(x["doust_price_status"]) == 0 for x in rows)
    assert [float(x["strike"]) for x in rows] == query
    # Start QuantLib away from the data-generating parameters.
    today = ql.Date(1,1,2025)
    ql.Settings.instance().evaluationDate = today
    qfit = ql.NoArbSabrInterpolatedSmileSection(
        today+days,f,train,False,target[4],target,.96*alpha,beta,.45,-.10,
        False,True,False,False,weighted
    )
    qrms = qfit.rmsError()
    qpar = [qfit.alpha(),beta,qfit.nu(),qfit.rho()]
    oracle = ql.NoArbSabrSmileSection(t,f,qpar)
    qprices = [ref_price(oracle,k,df) for k in query]
    dp = [float(x["doust_price"]) for x in rows]
    hp = [float(x["hagan_price"]) for x in rows]
    e_d = [d-r for d,r in zip(dp,refs)]
    e_h = [h-r for h,r in zip(hp,refs)]
    maximum = max(abs(d-q) for d,q in zip(dp,qprices))
    return dict(days=days,beta=beta,generator=kind,noise=noise,vega_weighted=weighted,
                train_strikes=train,train_ivs=target,wall_seconds_including_cli_io=elapsed,
                doust_train_rms_ql_convention=da[7],hagan_train_rms_ql_convention=ha[7],
                quantlib_train_rms=qrms,quantlib_params=qpar,doust_params=[da[3],beta,da[4],da[5]],
                fd_coarse_fine_max=fd_difference,doust_on_bound=bool(da[2]),doust_wing_rmse=rms(e_d),hagan_wing_rmse=rms(e_h),
                doust_vs_quantlib_wing_max=maximum,
                wing=[dict(strike=k,reference=r,doust=d,hagan=h,quantlib=q,
                           doust_iv_status=int(row["doust_iv_status"]))
                      for k,r,d,h,q,row in zip(query,refs,dp,hp,qprices,rows)],
                panel=text)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("binary",type=Path)
    p.add_argument("table",type=Path)
    p.add_argument("--output",type=Path)
    p.add_argument("--fd",type=Path)
    p.add_argument("--fixture",type=Path)
    a=p.parse_args()
    if ql.__version__ != "1.44":
        raise SystemExit("This comparator is pinned to QuantLib 1.44")
    cases=[
        (365,.65,.24,.55,-.35,0,"Doust",True),
        (730,.35,.4,.8,-.6,0,"Doust",True),
        (183,.8,.3,.4,.3,.0004,"Doust",True),
        (365,.65,.24,.55,-.35,.0005,"Doust",False),
        (365,.65,.24,.55,-.35,0,"Hagan",True),
    ]
    if a.fd:
        cases.append((730,.35,.4,.8,-.6,0,"FD",True))
    fd = str(a.fd.resolve()) if a.fd else None
    report=[]
    for x in cases:
        print(f"Fitting {x[-2]} panel, expiry {x[0]} days",flush=True)
        row=run_one(str(a.binary.resolve()),str(a.table.resolve()),fd,*x)
        report.append(row)
        print(f'{row["generator"]} {row["days"]}d weighted={row["vega_weighted"]}: '
              f'wing RMSE Doust {row["doust_wing_rmse"]:.6g}, Hagan {row["hagan_wing_rmse"]:.6g}; '
              f'QL-price max {row["doust_vs_quantlib_wing_max"]:.6g}; '
              f'in-sample Doust/QL {row["doust_train_rms_ql_convention"]:.6g}/{row["quantlib_train_rms"]:.6g}')
    for row in report:
        # Native normalization is deliberately tighter; optimizer iterates need not match.
        assert row["doust_train_rms_ql_convention"] < row["quantlib_train_rms"] + 2e-6, row
        if row["generator"] != "FD":
            assert row["doust_vs_quantlib_wing_max"] < .005, row
    assert report[1]["doust_wing_rmse"] < 2e-5
    assert report[1]["hagan_wing_rmse"] > .2
    if a.fixture:
        a.fixture.write_text(report[1]["panel"])
    if a.output:
        a.output.write_text(json.dumps(report, indent=2)+"\n")


if __name__ == "__main__":
    main()
