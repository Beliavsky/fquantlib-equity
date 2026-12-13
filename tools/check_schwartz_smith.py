"""Verify loadings, terminal covariance and European strips from the native CLI."""
import argparse
import csv
from datetime import date, timedelta
import io
import itertools
import json
from math import exp, sqrt
from pathlib import Path
import subprocess

import numpy as np
from scipy.integrate import quad

from check_futures_spread import conditional_value, quantlib_strip, reference

TODAY = date(2026, 1, 1)
STRIKES = [(side, 78., 75., ks) for ks in [0., 3., 10.] for side in [1, -1]]


def integrals(k, short, long, rho, horizon, d1, d2):
    def covariance(a, b):
        def integrand(s):
            a1 = short*exp(-k*(a-s))
            b1 = short*exp(-k*(b-s))
            return a1*b1 + (a1+b1)*rho*long + long*long
        return quad(integrand, 0., horizon, epsabs=1e-14, epsrel=1e-13)[0]

    def exchange_var(s):
        return (short*(exp(-k*(d1-s))-exp(-k*(d2-s))))**2

    return (covariance(d1, d1), covariance(d2, d2), covariance(d1, d2),
            quad(exchange_var, 0., horizon, epsabs=1e-14, epsrel=1e-13)[0])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('executable', type=Path)
    parser.add_argument('--json', type=Path)
    args = parser.parse_args()
    f1, f2, df = 78., 75., .99
    near, next_month, deferred = 120, 151, 455
    models = [(1.7,.38,.15,.25), (0.,.24,.18,.0), (8.,.50,.20,-.65), (.08,.23,.14,-.5)]
    horizons, deliveries = [30, 90, 180], [181, 211, 271, 365, 545]
    curve = [(im, h, a, b, STRIKES) for im in range(len(models)) for h in horizons
             for a,b in itertools.combinations_with_replacement(deliveries,2)]
    examples = [(0, 90, near, b, STRIKES) for b in (next_month, deferred)]
    cases = curve + examples
    lines = [str(len(cases))]
    for im, h, a, b, strikes in cases:
        exp_day, d1, d2 = [TODAY+timedelta(days=days) for days in (h,a,b)]
        lines.append(f'{TODAY} {exp_day} {d1} {d2} {f1} {f2} {df} 1 {" ".join(map(str,models[im]))} {len(strikes)}')
        lines.extend(' '.join(map(str, k)) for k in strikes)
    stamp = '\n'.join(lines)+'\n'
    result = subprocess.run([str(args.executable.resolve())], input=stamp, text=True, check=True, capture_output=True)
    observed = list(csv.DictReader(io.StringIO(result.stdout)))
    assert len(observed) == sum(len(case[-1]) for case in cases)
    matrices, outputs = {}, []
    errs = {key: 0. for key in ('first_stddev','second_stddev','covariance','correlation','outright','exchange',
                                'kirk_vs_quantlib','two_conditional_references','kirk_vs_reference')}
    index = 0
    for i,(im,h,a,b,strikes) in enumerate(cases,1):
        t,d1,d2 = h/365,a/365,b/365
        v1,v2,cov,wex2 = integrals(*models[im],t,d1,d2)
        w1,w2 = sqrt(v1),sqrt(v2)
        rho = min(1.,max(-1.,cov/(w1*w2)))
        ql = quantlib_strip(f1,f2,w1/sqrt(t),w2/sqrt(t),rho,h,df,[(side,ks) for side,_,_,ks in strikes])
        # QL's subtractive variance can report a spurious ~1e-7 at exact degeneracy.
        for (side,k1,k2,ks),kirk_q in zip(strikes,ql):
            row = observed[index]
            index += 1
            assert int(row['case']) == i and int(row['side']) == side
            for field in ('cov_status','status1','status2','spread_status'):
                assert int(row[field]) == 0, row
            for field,x in [('first_stddev',w1),('second_stddev',w2),('covariance',cov),('correlation',rho)]:
                errs[field] = max(errs[field], abs(float(row[field])-x))
            p1,p2,spread = map(float, [row['outright1'],row['outright2'],row['kirk']])
            errs['outright'] = max(errs['outright'], abs(p1-df*conditional_value(side,f1,k1,w1)),
                                    abs(p2-df*conditional_value(side,f2,k2,w2)))
            if ks == 0.:
                x = df*conditional_value(side,f1,f2,sqrt(wex2))
                errs['exchange'] = max(errs['exchange'],abs(spread-x))
            else:
                errs['kirk_vs_quantlib'] = max(errs['kirk_vs_quantlib'],abs(spread-kirk_q))
            ref, gap = reference(side,ks,f1,f2,w1,w2,rho,df)
            errs['two_conditional_references'] = max(errs['two_conditional_references'],gap)
            errs['kirk_vs_reference'] = max(errs['kirk_vs_reference'],abs(spread-ref))
            outputs.append(dict(model=im,horizon_days=h,first_delivery_days=a,second_delivery_days=b,side=side,
                                spread_strike=ks,first_annual_vol=w1/sqrt(t),second_annual_vol=w2/sqrt(t),
                                log_correlation=float(row['correlation']),outright1=p1,outright2=p2,
                                spread=spread,spread_reference=ref))
            if i <= len(curve):
                mat = matrices.setdefault((im,h), np.zeros((len(deliveries),len(deliveries))))
                ai,bi = deliveries.index(a),deliveries.index(b)
                mat[ai,bi] = mat[bi,ai] = float(row['covariance'])
    min_eig = 0.
    for im in range(len(models)):
        prev = np.zeros((len(deliveries),len(deliveries)))
        for h in horizons:
            mat = matrices[(im,h)]
            min_eig = min(min_eig, float(np.linalg.eigvalsh(mat-prev)[0]))
            prev = mat
    for key,max_err in errs.items():
        if key != 'kirk_vs_reference':
            assert max_err < 1e-10, (key,max_err)
    assert min_eig > -1e-13, min_eig
    info = dict(option_rows=len(outputs), maximum_errors=errs, min_covariance_increment_eigenvalue=min_eig,
                examples=outputs[-sum(len(case[-1]) for case in examples):])
    if args.json:
        args.json.write_text(json.dumps(info | {'rows':outputs}, indent=2)+'\n', encoding='utf-8')
    print(json.dumps(info, indent=2))


if __name__ == '__main__':
    main()
