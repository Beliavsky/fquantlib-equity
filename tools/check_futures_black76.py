"""Compare the native futures-option CLI against QuantLib 1.44."""
import csv
from datetime import date, timedelta
import io
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys

import QuantLib as ql


def run(exe, cases):
    lines = [str(len(cases))]
    for today, expiry, delivery, future, discount, style, legs in cases:
        lines.append(' '.join(map(str, (today, expiry, delivery, future, discount, style, len(legs)))))
        lines.extend(' '.join(map(str, leg)) for leg in legs)
    output = subprocess.run([exe], input='\n'.join(lines)+'\n', text=True,
                            capture_output=True, check=True).stdout
    return list(csv.DictReader(io.StringIO(output)))


def check(exe):
    today = date(2026,1,1)
    legs = [(s, 0, v) for s,v in itertools.product((1,-1), (.05,.20,.80))]
    cases = []
    for f, days, rate, style in itertools.product((23.,100.,5400.), (1,30,91,365), (-.03,0.,.05), (1,2)):
        expiry = today + timedelta(days=days)
        d = math.exp(-rate*days/365)
        strip = [(s, f*ratio, v) for ratio in (.45,.75,.95,.99999999,1.,1.00000001,1.05,1.25,2.0)
                 for s,_,v in legs]
        cases.append((today,expiry,expiry+timedelta(days=79),f,d,style,strip))
    rows = iter(run(exe,cases))
    mx = dict.fromkeys(['price','delta','gamma','vega'],0.)
    n = 0
    for a,b,c,f,d,mt,items in cases:
        t = (b-a).days/365
        if mt == 2:
            d = 1.
        for s,k,v in items:
            calc = ql.BlackCalculator(ql.PlainVanillaPayoff(s,k),f,v*math.sqrt(t),d)
            expected = (calc.value(),calc.deltaForward(),calc.gammaForward(),calc.vega(t))
            row = next(rows)
            assert row['status'] == '0'
            for key, e in zip(mx,expected):
                mx[key] = max(mx[key], abs(float(row[key])-e))
            n += 1
    assert next(rows,None) is None
    assert max(mx.values()) < 1e-10, mx

    def qdate(d):
        return ql.Date(d.day,d.month,d.year)

    expected_results = []
    for rate in (-.03,.0,.05):
        for days in (30,91,365):
            t, f, v = days/365,100.,.24
            expiry = today + timedelta(days=days)
            delivery = expiry + timedelta(days=79)
            d = math.exp(-rate*t)
            ql.Settings.instance().evaluationDate = qdate(today)
            dc = ql.Actual365Fixed()
            q = ql.QuoteHandle(ql.SimpleQuote(f))
            r = ql.YieldTermStructureHandle(ql.FlatForward(qdate(today),rate,dc))
            vol = ql.BlackVolTermStructureHandle(ql.BlackConstantVol(qdate(today),ql.NullCalendar(),v,dc))
            process = ql.BlackProcess(q,r,vol)
            strip = [(side,100.,v) for side in (1,-1)]
            native = run(exe,[(today,expiry,delivery,f,d,1,strip)])
            for (side,k,_), row in zip(strip,native):
                o = ql.VanillaOption(ql.PlainVanillaPayoff(side,k),ql.EuropeanExercise(qdate(expiry)))
                o.setPricingEngine(ql.AnalyticEuropeanEngine(process))
                expected_results.append(abs(o.NPV()-float(row['price'])))
    assert max(expected_results) < 1e-12

    expiry = date(2026,4,2)
    delivery = date(2026,6,20)
    f, d, v = 100., math.exp(-.05*91/365), .24
    strip = [(1,100.,v)]
    a,b,c = run(exe,[(today,expiry,delivery,f,d,1,strip),
                     (today,expiry,delivery,f,d,2,strip),
                     (today,delivery,delivery,f,math.exp(-.05*170/365),1,strip)])
    return dict(quantlib_version=ql.__version__, black_calculator_rows=n, max_abs_error=mx,
                black_process_rows=len(expected_results), black_process_max_pv_error=max(expected_results),
                example=dict(premium_pv=float(a['price']), daily_margined_quote=float(b['price']),
                             wrong_option_expiry_at_delivery_pv=float(c['price'])))


if __name__ == '__main__':
    result = json.dumps(check(sys.argv[1]), indent=2) + '\n'
    Path(sys.argv[2]).write_text(result)
    print(result)
