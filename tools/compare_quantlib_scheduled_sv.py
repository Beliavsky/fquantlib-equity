"""Optional checks against QuantLib 1.41 Bermudan Heston and Bates prices."""
import argparse
import csv
import io
import math
import subprocess

import QuantLib as ql

BASE = (.04,1.6,.045,.48,-.65)
JUMPS = (.65,-.13,.22)


def cases(with_bates,with_cash):
    today = ql.Date(4,ql.December,2026)
    ql.Settings.instance().evaluationDate = today
    dc = ql.Actual365Fixed()
    cdates = (41,102) if with_cash else ()
    cash = [(d/365,a) for d,a in zip(cdates,(5.,3.))]
    r,q=.04,.01
    rf = ql.YieldTermStructureHandle(ql.FlatForward(today,r,dc))
    dy = ql.YieldTermStructureHandle(ql.FlatForward(today,q,dc))
    spot = ql.QuoteHandle(ql.SimpleQuote(100.))
    if with_bates:
        model = ql.BatesModel(ql.BatesProcess(rf,dy,spot,*BASE,*JUMPS))
        engine = ql.FdBatesVanillaEngine
    else:
        model = ql.HestonModel(ql.HestonProcess(rf,dy,spot,*BASE))
        engine = ql.FdHestonVanillaEngine
    if cash:
        div = ql.DividendVector([today+d for d in cdates],[a for _,a in cash])
        priced = engine(model,div,240,288,100,2)
    else:
        priced = engine(model,240,288,100,2)
    data,expected = [],[]
    for dates in ((41,102,168), (41,70,102,128,168)):
        expiry = dates[-1]/365
        exercise = ql.BermudanExercise([today+d for d in dates])
        for side,strike in [(1,95.),(-1,100.),(-1,110.)]:
            opt = ql.VanillaOption(ql.PlainVanillaPayoff(side,strike),exercise)
            opt.setPricingEngine(priced)
            expected.append(opt.NPV())
            line = [side,3 if with_cash else 2,100.,strike,expiry,r,q,*BASE,256,80,240]
            if with_bates:
                line.extend((*JUMPS,32))
            if with_cash:
                line.append(len(cash))
            line.append(len(dates)-1)
            data.append(line)
            data.extend(cash)
            data.extend((d/365,) for d in dates[:-1])
    return data,expected


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--executable")
    a = p.parse_args()
    for b in (False,True):
        for c in (False,True):
            data,expected = cases(b,c)
            flags = (["--bates"] if b else []) + (["--cash"] if c else [])
            command = [a.executable] if a.executable else [
                "fpm","run","--profile","release","--target","heston_fd_vanilla","--"]
            run = subprocess.run(command+flags,input="".join(" ".join(map(str,r))+"\n" for r in data),
                                 text=True,check=True,capture_output=True)
            text = run.stdout[run.stdout.index("price,status,"):]
            prices = list(csv.DictReader(io.StringIO(text)))
            assert len(prices)==len(expected) and all(r["status"]=="0" for r in prices), prices
            errors = [abs(float(r["price"])-e) for r,e in zip(prices,expected,strict=True)]
            assert all(map(math.isfinite,errors))
            print(f"{'Bates' if b else 'Heston'}, {'cash' if c else 'no cash'}: "
                  f"{len(errors)} cases, max difference {max(errors):.7g}",flush=True)
            assert max(errors)<.025, errors


if __name__ == "__main__":
    main()
