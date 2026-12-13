"""Compare the native CLI to QuantLib Kirk and independent Gaussian conditioning."""
import argparse
import csv
from datetime import date, timedelta
import io
import itertools
import json
from math import exp, log, pi, sqrt
from pathlib import Path
import subprocess

import numpy as np
import QuantLib as ql
import scipy
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import log_ndtr, ndtr

TODAY = date(2026, 1, 1)


def quantlib_strip(f1, f2, v1, v2, rho, nday, df, legs, engine_class=ql.KirkEngine):
    today = ql.Date(TODAY.day, TODAY.month, TODAY.year)
    ql.Settings.instance().evaluationDate = today
    day_count = ql.Actual365Fixed()
    expiry = today + nday
    discount = ql.YieldTermStructureHandle(ql.FlatForward(today, -log(df) * 365 / nday, day_count))
    processes = [
        ql.BlackProcess(ql.QuoteHandle(ql.SimpleQuote(f)), discount,
                        ql.BlackVolTermStructureHandle(ql.BlackConstantVol(today, ql.NullCalendar(), v, day_count)))
        for f, v in ((f1, v1), (f2, v2))
    ]
    engine = engine_class(*processes, rho)
    out = []
    for side, strike in legs:
        payoff = ql.SpreadBasketPayoff(ql.PlainVanillaPayoff(ql.Option.Call if side == 1 else ql.Option.Put, strike))
        option = ql.BasketOption(payoff, ql.EuropeanExercise(expiry))
        option.setPricingEngine(engine)
        out.append(option.NPV())
    return out


def conditional_value(side, forward, strike, std):
    if strike <= 0 or std == 0:
        return max(0.0, side * (forward - strike))
    d1 = log(forward / strike) / std + std / 2
    d2 = d1 - std
    if forward < strike:
        a, b = log(forward) + log_ndtr(d1), log(strike) + log_ndtr(d2)
    else:
        a, b = log(strike) + log_ndtr(-d2), log(forward) + log_ndtr(-d1)
    premium = exp(a) * max(0.0, -np.expm1(b - a))
    return max(0.0, side * (forward - strike)) + premium


def conditioned(side, f1, f2, strike, w1, w2, rho, df):
    # Condition on the second leg, with residual Gaussian risk in the first.
    std = w1 * sqrt((1 - rho) * (1 + rho))

    def means(z):
        return (f1 * exp(rho*w1*z - (rho*w1)**2 / 2),
                f2 * exp(w2*z - w2*w2 / 2) + strike)

    def integrand(z):
        f, k = means(z)
        return exp(-z*z / 2) / sqrt(2*pi) * conditional_value(side, f, k, std)

    def gap(z):
        f, k = means(z)
        return f - k

    # A sharp switch is possible when the conditional variance vanishes.
    grid = np.linspace(-14, 14, 113)
    points = [float(x) for x in grid[::4]]
    for a, b in zip(grid[:-1], grid[1:]):
        if gap(a)*gap(b) < 0:
            points.append(brentq(gap, a, b))
    if strike < 0 and w2 > 0:
        z0 = (log(-strike/f2) + w2*w2/2)/w2
        if -14 < z0 < 14:
            points.append(z0)
    result, _ = quad(integrand, -14, 14, points=sorted(set(points)), epsabs=2e-11, epsrel=2e-11, limit=300)
    return df*result


def reference(side, strike, f1, f2, w1, w2, rho, df):
    otm = 1 if f1-f2 <= strike else -1
    a = conditioned(otm, f1, f2, strike, w1, w2, rho, df)
    # Independent conditioning direction, valid also for negative spread strikes.
    b = conditioned(-otm, f2, f1, -strike, w2, w1, rho, df)
    return a + df*max(0.0, side*(f1-f2-strike)), abs(a-b)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    cases = []
    for nday, f, vols, rho in itertools.product(
        [30, 182, 365], [(78., 75.), (72., 75.)], [(.36, .32), (.40, .30), (.25, .25)], [-.75, .35, .85, .9999]
    ):
        strikes = sorted({-15., -5., 0., f[0]-f[1], 10., 25.})
        cases.append((*f, *vols, rho, nday, exp(-.04*nday/365), list(itertools.product([1, -1], strikes))))
    # The examples from the documentation, with the exact fixture inputs.
    for v1, v2, rho, strikes in [(.36,.32,.85,[3.]), (.40,.30,.9999,[0.,25.])]:
        cases.append((78.,75.,v1,v2,rho,365,.97,list(itertools.product([1,-1],strikes))))
    lines = [str(len(cases))]
    for f1, f2, v1, v2, rho, nday, df, legs in cases:
        expiry = TODAY + timedelta(days=nday)
        lines.append(f"{TODAY} {expiry} {expiry+timedelta(days=30)} {expiry+timedelta(days=90)} "
                     f"{f1} {f2} {df:.17g} 1 {v1} {v2} {rho} {len(legs)}")
        lines.extend(f'{side} {strike}' for side, strike in legs)
    response = subprocess.run([str(args.executable.resolve())], input='\n'.join(lines)+'\n',
                              check=True, text=True, capture_output=True)
    observed = list(csv.DictReader(io.StringIO(response.stdout)))
    assert len(observed) == sum(len(case[-1]) for case in cases)
    rows = []
    j = 0
    for i, (f1, f2, v1, v2, rho, nday, df, legs) in enumerate(cases, 1):
        q = quantlib_strip(f1, f2, v1, v2, rho, nday, df, legs)
        w1, w2 = v1*sqrt(nday/365), v2*sqrt(nday/365)
        for p, (side, strike) in zip(q, legs):
            row = observed[j]
            j += 1
            assert (int(row['case']), int(row['side']), float(row['strike']), int(row['status'])) == (i, side, strike, 0)
            native = float(row['price'])
            ref, gap = reference(side, strike, f1, f2, w1, w2, rho, df)
            rows.append(dict(case=i, days=nday, f1=f1, f2=f2, vol1=v1, vol2=v2, rho=rho, df=df, side=side,
                             strike=strike, kirk=native, quantlib=p, quadrature=ref,
                             kirk_minus_ref=native-ref, quadrature_disagreement=gap))
    max_ql = max(abs(r['kirk']-r['quantlib']) for r in rows)
    max_quad = max(r['quadrature_disagreement'] for r in rows)
    exchange = max(abs(r['kirk_minus_ref']) for r in rows if r['strike'] == 0)
    assert max_ql < 2e-10, max_ql
    assert max_quad < 2e-9, max_quad
    assert exchange < 2e-10, exchange
    panels = {}
    for rho in sorted({r['rho'] for r in rows}):
        subset = [r for r in rows if r['rho'] == rho]
        e = np.abs([r['kirk_minus_ref'] for r in subset])
        panels[str(rho)] = dict(contracts=len(e), median=float(np.median(e)), max=float(max(e)))
    result = dict(quantlib=ql.__version__, scipy=scipy.__version__, contracts=len(rows),
                  max_quantlib_error=max_ql, max_two_way_quadrature_disagreement=max_quad, max_exchange_error=exchange,
                  correlation_panels=panels, worst=max(rows, key=lambda r: abs(r['kirk_minus_ref'])), examples=rows[-6:],
                  rows=rows)
    if args.json:
        args.json.write_text(json.dumps(result, indent=2) + '\n', encoding='utf-8')
    print(json.dumps({k: v for k, v in result.items() if k != 'rows'}, indent=2))


if __name__ == '__main__':
    main()
