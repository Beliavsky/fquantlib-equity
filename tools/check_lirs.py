"""Independent Black prices, QuantLib 1.41 LiRS, and option_chain parity."""
import csv
import io
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import mpmath as mp
import QuantLib as ql

mp.mp.dps = 100


def black(side, forward, k, df, stddev):
    f, k, d, w = map(mp.mpf, (forward, k, df, stddev))
    x = mp.log(f / k) / w
    sign = 1 if side == "C" else -1
    def cdf(y):
        return mp.erfc(-y / mp.sqrt(2)) / 2
    return float(d * sign * (f*cdf(sign*(x+w/2)) - k*cdf(sign*(x-w/2))))


def native(exe, path, *flags):
    return list(csv.DictReader(io.StringIO(subprocess.check_output([exe,str(path),*flags],text=True))))


def main():
    exe = str(Path(sys.argv[1]).resolve())
    assert ql.__version__ == "1.41"
    cases = []
    for years in [1/365, 7/365, .25, 1., 5.]:
        for vol in [.15, .30, .80]:
            for k in [65., 80., 90., 95., 99., 100., 101., 105., 110., 120., 150.]:
                for side in "CP":
                    cases.append((side,100.,k,years,.02,.01,vol))
    cases += [(("P" if k<100 else "C"),97.,k,1/365,-math.log(.97)*365,0.,.20)
              for k in [90.,92.,94.,95.,99.,100.,105.,108.,110.]]
    expected = []
    with tempfile.TemporaryDirectory() as folder:
        src=Path(folder)/"panel.csv"
        with src.open("w",newline="",encoding="ascii") as fd:
            w=csv.writer(fd)
            w.writerow(["side","spot","strike","years","rate","dividend_yield","price"])
            for side,s,k,t,r,q,vol in cases:
                f,d=s*math.exp((r-q)*t), math.exp(-r*t)
                quote=black(side,f,k,d,vol*math.sqrt(t))
                w.writerow([side,s,k,t,r,q,quote])
                expected.append((side,f,k,t,d,vol,quote))
        base=native(exe,src)
        alt=native(exe,src,"--lirs")
    assert len(base)==len(alt)==len(expected)
    max_diff=0.
    max_input=0.
    max_ql=0.
    count=0
    for x,y,(side,f,k,t,d,vol,p) in zip(base,alt,expected,strict=True):
        assert x["status"]==y["status"],(x,y,side,k,t)
        if y["status"]!="ok":
            continue
        a,b=float(x["implied_vol"]),float(y["implied_vol"])
        max_diff=max(max_diff,abs(a-b))
        max_input=max(max_input,abs(b-vol))
        assert abs(a-b)<1e-9,(x,y)
        assert abs(b-vol)<2e-6,(x,y,vol)
        # Compare where QuantLib's intrinsic subtraction retains useful time value.
        otm=p-d*max(0.,(f-k)*(1 if side=="C" else -1))
        if otm/(d*min(f,k))>1e-5:
            ref=ql.blackFormulaImpliedStdDevLiRS(ql.Option.Call if side=="C" else ql.Option.Put,k,f,p,d,
                                                   0.,.30*math.sqrt(t),1.,1e-13,150)/math.sqrt(t)
            max_ql=max(max_ql,abs(ref-b))
            assert abs(ref-b)<2e-8,(ref,b,t,k,side)
            count+=1
    for y,c in zip(alt[-9:],cases[-9:],strict=True):
        assert abs(float(y["implied_vol"])-c[-1])<2e-9,(y,c)
    print(f"{len(alt)} independent Black quotes; all statuses match Brent")
    print(f"Max Brent/LiRS difference on usable IVs {max_diff:.4g}; max error vs generating IV {max_input:.4g}")
    print(f"{count} QuantLib LiRS solutions matched; max difference {max_ql:.4g}")
    print("All 9 one-day OTM premiums recovered, with ill-conditioned status retained in tiny wings")


if __name__ == "__main__":
    main()
