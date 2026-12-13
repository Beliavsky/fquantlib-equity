"""Independent post-jump stock quadrature for the Choi zero-floor extension."""
import argparse
import csv
from dataclasses import dataclass, asdict
from io import StringIO
import json
from math import exp, log, pi, sqrt
from pathlib import Path
import subprocess

from scipy.integrate import quad
from scipy.special import ndtr


@dataclass(frozen=True)
class Case:
    side: int
    strike: float
    expiry: float
    spot: float
    rate: float
    yield_: float
    vol: float
    cash: tuple


def reference(c, floor):
    grouped = {}
    for t, d in c.cash:
        if t <= c.expiry:
            grouped[t] = grouped.get(t, 0.) + d
    events = sorted(grouped.items())
    drift = c.rate - c.yield_ - c.vol**2 / 2

    def value(j, u, s):
        if j == len(events):
            dt = c.expiry - u
            df = exp(-c.rate * dt)
            f = s * exp((c.rate - c.yield_) * dt)
            stddev = c.vol * sqrt(dt)
            k = c.strike
            if f <= 0 or k == 0 or stddev == 0:
                return df * max(0., c.side * (f - k))
            d1 = log(f / k) / stddev + stddev / 2
            return df * c.side * (f * ndtr(c.side * d1) - k * ndtr(c.side * (d1 - stddev)))
        t, dividend = events[j]
        dt = t - u
        stdev = c.vol * sqrt(dt)
        median = s * exp(drift * dt)

        def after(x):
            raw = x - dividend
            return value(j + 1, t, max(0., raw) if floor else raw)

        if stdev == 0 or (floor and s == 0):
            return exp(-c.rate * dt) * after(median)
        points = []
        if median > 0:
            levels = [dividend]
            if j == len(events) - 1 and c.strike > 0:
                # Resolve the thin positive-stock contribution to very low-strike puts.
                remain = c.expiry - t
                width = c.vol * sqrt(remain)
                levels.extend(dividend + c.strike * exp(-drift * remain + z * width)
                              for z in (-6., -2., 0., 2., 6.))
            points = [log(l / median) / stdev for l in sorted(set(levels)) if l > 0]
            points = [p for p in points if abs(p) < 11]
        integral = quad(lambda z: after(median * exp(stdev * z)) * exp(-z*z/2) / sqrt(2*pi),
                        -11, 11, points=points, epsabs=2e-12, epsrel=2e-11, limit=160)[0]
        return exp(-c.rate * dt) * integral

    return value(0, 0., c.spot)


def panel(exe, cases, effort=10, budget=2000):
    lines = [f"{2 * len(cases)} {effort} {budget}"]
    for c in cases:
        for mode in (0, 2):
            lines.append(f"{c.side} {mode} {c.spot} {c.strike} {c.expiry} {c.rate} {c.yield_} {c.vol} {len(c.cash)}")
            lines.extend(f"{t} {d}" for t, d in c.cash)
    response = subprocess.check_output([exe], input="\n".join(lines) + "\n", text=True)
    rows = list(csv.DictReader(StringIO(response)))
    assert len(rows) == 2 * len(cases)
    assert all(row["status"] == "0" for row in rows), response
    return [float(row["price"]) for row in rows]


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("exe", type=Path)
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    cases = [
        Case(side, strike, expiry, 100., .04, .02, .35, ((.25, 65.), (.5, 45.)))
        for expiry in (.499, .5, 1., 1.5)
        for side in (-1, 1)
        for strike in ((0., 1e-6, .01, 1., 20., 60., 120.) if side == -1 else (0., 20., 60.))
    ]
    cases += [
        Case(side, strike, 1., spot, r, q, vol, cash)
        for spot, r, q, vol, cash in (
            (65., .03, .01, .4, ((180/365, 45.),)),
            (100., -.02, -.01, .35, ((.25, 65.), (.5, 45.))),
            (100., .04, .02, .35, ((0., 110.), (.5, 4.))),
            (100., .04, .02, .0, ((.25, 65.), (.5, 45.))),
            (100., .04, .02, .35, ((2., 110.),)),
            (100., .04, .02, .35, ((1., 105.),)),
        )
        for side in (-1, 1)
        for strike in (0., 60., 120.)
    ]
    exe = str(args.exe.resolve(strict=True))
    prices = panel(exe, cases)
    fine = panel(exe, cases, effort=24, budget=12000)
    out = []
    for i, c in enumerate(cases):
        ref = reference(c, floor=True)
        p0, pf = prices[2*i:2*i+2]
        p0f, pff = fine[2*i:2*i+2]
        if c.side == 1:
            assert p0 == pf and p0f == pff
        else:
            assert 0 <= pf <= c.strike * exp(-c.rate * c.expiry)
            assert pf <= p0 + 1e-12
        if c.side == -1 and c.strike == 1e-6:
            assert abs(pf-ref) < 0.015*ref, (c, pf, ref)
        out.append(dict(case=asdict(c), floored=pf, signed=p0, floored_tight=pff, reference=ref))
    err = max(abs(row["floored"]-row["reference"]) for row in out)
    err_tight = max(abs(row["floored_tight"]-row["reference"]) for row in out)
    assert err < 3e-5 and err_tight < 2e-7, (err, err_tight)
    print(f"{len(out)} prices vs independent floor quadrature; max gap {err:.8g}, tight {err_tight:.8g}")
    if args.output:
        args.output.write_text(json.dumps(dict(max_error=err, max_tight_error=err_tight, cases=out),
                                          allow_nan=False, indent=2) + "\n")


if __name__ == "__main__":
    main()
