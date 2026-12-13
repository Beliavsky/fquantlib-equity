"""Compare the native piecewise-constant AH port with QuantLib 1.41."""
import argparse
import csv
from io import StringIO
from math import exp, log, sqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import QuantLib as ql

DATES = [90, 180, 345]
STRIKES = [80, 90, 95, 100, 105, 110, 125]
QUERY = [84, 91, 98, 103, 107, 116, 120]


def data(skew, checkdays):
    date = ql.Date(4, 3, 2025)
    ql.Settings.instance().evaluationDate = date
    dc = ql.Actual365Fixed()
    r, q = (.047, .016) if skew else (0., 0.)
    rf = ql.YieldTermStructureHandle(ql.FlatForward(date, r, dc))
    yf = ql.YieldTermStructureHandle(ql.FlatForward(date, q, dc))
    spot = ql.QuoteHandle(ql.SimpleQuote(100.))
    calib = ql.CalibrationSet()

    def market(days):
        t = days/365.
        return t, 100*exp((r-q)*t), exp(-r*t)

    areas, points = [], []
    for days in DATES:
        t, f, d = market(days)
        group = []
        for k in STRIKES:
            m = log(k/f)
            vol = .24 + ((-.14*m + .3*m*m + .01*(t-.5)) if skew else 0.)
            plain = ql.PlainVanillaPayoff(ql.Option.Call, k)
            opt = ql.VanillaOption(plain, ql.EuropeanExercise(date+days))
            calib.push_back((opt, ql.SimpleQuote(vol)))
            group.append((k, ql.BlackCalculator(plain, f, vol*sqrt(t), d).value()))
        areas.append((t, f, d, group))
    for day in checkdays:
        t, f, d = market(day)
        points.extend((t,f,d,k) for k in QUERY)
    ref = ql.AndreasenHugeVolatilityInterpl(calib, spot, rf, yf,
        ql.AndreasenHugeVolatilityInterpl.PiecewiseConstant, ql.AndreasenHugeVolatilityInterpl.Call,
        2800, 100*exp(-2.5), 100*exp(2.5))
    return areas,points,ref


def serialize(areas,points,nodes):
    lines = [f"{len(areas)} {len(points)} {nodes}"]
    for t,f,d,group in areas:
        lines.append(f"{t:.17g} {f:.17g} {d:.17g} {len(group)}")
        lines.extend(f"{k:.17g} {c:.17g}" for k,c in group)
    lines.extend(" ".join(f"{x:.17g}" for x in row) for row in points)
    return "\n".join(lines)+"\n"


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("exe",type=lambda x: Path(x).resolve())
    p.add_argument("--fixture",type=Path)
    a=p.parse_args()
    result=[]
    for skew in (False,True):
        areas,points,ref=data(skew,[48,90,124,180,268,345])
        panel=serialize(areas,points,4097)
        if skew and a.fixture:
            a.fixture.write_text(panel,encoding="ascii")
        with TemporaryDirectory() as tmp:
            f=Path(tmp)/"ah.txt"
            f.write_text(panel)
            app=run([a.exe,f],check=True,capture_output=True,text=True)
        rows=list(csv.DictReader(StringIO("\n".join(x for x in app.stdout.splitlines() if not x.startswith("#")))))
        assert len(rows)==len(points)
        dp,dv=0.,0.
        for row,(t,f,d,k) in zip(rows,points):
            assert row["ah_status"]=="ok"
            e=abs(float(row["ah_call"])-ref.optionPrice(t,k,ql.Option.Call))
            v=abs(float(row["ah_local_vol"])-ref.localVol(t,k))
            assert e<.002 and v<.002, (skew,row,t,k,e,v)
            dp,dv=max(dp,e),max(dv,v)
        result.append((dp,dv))
    print(f"QuantLib {ql.__version__}: 84 price/local-vol comparisons (flat, skewed); maxima {result}")


if __name__=="__main__":
    main()
