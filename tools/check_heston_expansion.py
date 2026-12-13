#!/usr/bin/env python3
"""Compare European Heston approximations against QuantLib and native Fourier."""
import argparse
import csv
import io
from math import exp
import subprocess

METHODS = ("lpp2", "lpp3", "forde")
MODELS = {
    "mild": (.04, 2.0, .05, .25, -.50),
    "equity": (.04, 1.5, .04, .40, -.70),
    "stress": (.04, 1.2, .06, .75, -.80),
    "positive_skew": (.06, 2.0, .05, .45, .60),
}
DAYS = (7, 30, 90, 365, 730, 1825)
RATIOS = (.75, .85, .95, .98, 1., 1.02, 1.05, 1.15, 1.25)


def outputs(exe, records):
    return list(csv.DictReader(io.StringIO(
        subprocess.check_output([exe], input=records, text=True))))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fortran_exe")
    parser.add_argument("cpp_exe")
    parser.add_argument("--csv")
    args = parser.parse_args()
    labels, lines = [], []
    for regime, model in MODELS.items():
        for days in DAYS:
            t = days / 365
            f = 100 * exp((.03 - .01) * t)
            lines.append(" ".join(map(str, (len(RATIOS)*2, 100, t, .03, .01, *model))))
            for ratio in RATIOS:
                for side in (1, -1):
                    labels.append((regime, days, ratio, side))
                    lines.append(f"{side} {ratio*f:.17g}")
    records = "\n".join(lines) + "\n"
    native = outputs(args.fortran_exe, records)
    cpp = outputs(args.cpp_exe, records)
    assert len(native) == len(cpp) == len(labels)
    data = []
    for (regime, days, ratio, side), f, c in zip(labels, native, cpp):
        assert int(f["side"]) == int(c["side"]) == side
        assert abs(float(f["strike"])-float(c["strike"])) < 1e-12
        assert int(f["fourier_status"]) == 0
        baseline = float(f["fourier"])
        for method in METHODS + ("cos",):
            val = float(f[method])
            status = int(f[f"{method}_status"])
            ql = float(c[method]) if method in METHODS else None
            if method in METHODS:
                assert status == 0, (regime, days, ratio, method, status)
                assert abs(ql-val) < 1.e-5, (regime, days, ratio, method, ql, val)
            if (side == -1) == (ratio <= 1):
                data.append(dict(regime=regime,days=days,strike_over_forward=ratio,side=side,
                                 method=method,status=status,floored=f.get(f"{method}_floored",0),
                                 price=val,ql_price=ql,fourier=baseline,
                                 error=val-baseline,ql_error=val-ql if ql is not None else None))
    print(f"{len(labels)*3} Fortran/QuantLib expansion comparisons passed")
    for method in METHODS + ("cos",):
        rows = [r for r in data if r["method"] == method]
        errors = [abs(r["error"]) for r in rows if r["status"] == 0]
        ordinary = [abs(r["error"]) for r in rows if .95<=r["strike_over_forward"]<=1.05
                    and r["regime"] in ("mild","equity") and r["status"]==0]
        text = (f"{method:4s}: max error vs Fourier {max(errors):.7g}; "
                f"mild/equity ±5%: {sum(e<.01 for e in ordinary)}/{len(ordinary)} below 1c, "
                f"max={max(ordinary):.6g}; floored={sum(int(r['floored']) for r in rows)}")
        if method in METHODS:
            text += f"; max QL discrepancy {max(abs(r['ql_error']) for r in rows):.7g}"
        print(text)
    if args.csv:
        with open(args.csv,"w",newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(data[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(data)


if __name__ == "__main__":
    main()
