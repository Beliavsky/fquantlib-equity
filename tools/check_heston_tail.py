"""Verify/benchmark the shared real-axis Heston tail port against QuantLib 1.44."""
import argparse
import csv
import io
import json
import math
from pathlib import Path
import re
import statistics
import subprocess

import QuantLib as ql

from check_heston_cos import BASE, STEEP

STRONG = (.01, .4, .015, 1.5, -.85)
S = 100.


def native(exe, method, days, p, options, repeats, rate, carry, tol):
    header = [S, days / 365, rate, carry, *p, tol, len(options), repeats]
    data = ' '.join(map(str, header)) + '\n' + ''.join(f'{side} {k}\n' for side, k in options)
    r = subprocess.run([exe, method], input=data, capture_output=True, text=True, check=True, timeout=150)
    first, rows = r.stdout.split('\n', 1)
    m = re.fullmatch(r'# method=\w+,cpu_seconds=\s*(\S+),evaluations=(\d+),fallbacks=(\d+)', first)
    if m is None:
        raise AssertionError(first)
    vals = list(csv.DictReader(io.StringIO(rows)))
    assert len(vals) == len(options) and all(int(x['status']) == 0 for x in vals)
    return [float(x['price']) for x in vals], float(m[1])/repeats, int(m[2]), int(m[3])


def reference(days, params, options, r, q, methods):
    today = ql.Date(15, 1, 2026)
    ql.Settings.instance().evaluationDate = today
    dc = ql.Actual365Fixed()
    discount = ql.YieldTermStructureHandle(ql.FlatForward(today, r, dc))
    div = ql.YieldTermStructureHandle(ql.FlatForward(today, q, dc))
    s = ql.QuoteHandle(ql.SimpleQuote(S))
    model = ql.HestonModel(ql.HestonProcess(discount, div, s, *params))
    engines = {
        name: ql.AnalyticHestonEngine(model, getattr(ql.AnalyticHestonEngine, name),
                                     ql.FourierIntegration.gaussLobatto(1e-11, 1e-13, 200000), 1e-14)
        for name in methods
    }
    prices = {k: [] for k in engines}
    evaluations = {k: 0 for k in engines}
    for side, strike in options:
        option = ql.VanillaOption(ql.PlainVanillaPayoff(side, strike), ql.EuropeanExercise(today+days))
        for name, engine in engines.items():
            option.setPricingEngine(engine)
            prices[name].append(option.NPV())
            evaluations[name] += engine.numberOfEvaluations()
    return prices, evaluations


def independent_strong_calls():
    """Direct, uncorrected two-probability inversion via the Little Trap form."""
    import cmath
    from scipy.integrate import quad

    t = 2.
    v0, kappa, theta, sigma, rho = STRONG

    def integrand(u, k, j):
        beta = kappa - (j == 1)*rho*sigma - 1j*rho*sigma*u
        d = cmath.sqrt(beta*beta + sigma*sigma*(u*u-1j*j*u))
        g = (beta-d)/(beta+d)
        e = cmath.exp(-d*t)
        c = kappa*theta/(sigma*sigma)*((beta-d)*t-2*cmath.log((1-g*e)/(1-g)))
        b = (beta-d)/(sigma*sigma)*(1-e)/(1-g*e)
        return cmath.exp(c+v0*b+1j*u*math.log(S/k)).imag/u

    def probability(k, j):
        cutoffs = (0, 16, 64, 256, 1024, 2048, 4096)
        intervals = zip(cutoffs[:-1], cutoffs[1:])
        return .5 + math.fsum(quad(integrand, a, b, args=(k, j), epsabs=2e-13, epsrel=2e-13,
                                    limit=800)[0] for a, b in intervals)/math.pi

    return [S*probability(k, 1)-k*probability(k, -1) for k in (70, 100, 130)]


def selector(days, params):
    v0, kappa, theta, sigma, rho = params
    t = days/365
    c = v0+t*kappa*theta
    h = c*math.sqrt(1-rho*rho)/sigma
    g = ((kappa-.5*rho*sigma)*c+kappa*theta*math.log(4*(1-rho*rho)))/(sigma*sigma)
    return 'AsymptoticChF' if t>.15 and h<.15 and g<.1 else 'AngledContour'


def max_gap(a, b):
    return max(abs(x-y) for x,y in zip(a,b,strict=True))


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('exe',type=Path)
    ap.add_argument('--quick',action='store_true',help='one timing sample and fewer repeats')
    args = ap.parse_args()
    if ql.__version__ != '1.44':
        ap.error('Use QuantLib 1.44.')
    exe = str(args.exe.resolve())
    result = []
    for name, days, p, strikes, r, q in [
        ('original_steep',730,STEEP,range(65,146),.04,.02),
        ('typical_year',365,BASE,range(70,131),.04,.02),
        ('short_wings',1,STEEP,[50,70,90,97,100,103,110,130,180],.04,.02),
        ('positive_rho',365,(.045,1.1,.05,.65,.65),range(75,126,5),.03,.02),
        ('signed_carry',540,(.06,.8,.07,.85,-.7),range(65,141,5),-.01,.04),
        ('slow_decay_witness',730,STRONG,[70,100,130],0.,0.),
    ]:
        options=[(side,k) for k in strikes for side in (-1,1)]
        is_witness = name == 'slow_decay_witness'
        ql_modes = ['AsymptoticChF','OptimalCV'] if name != 'short_wings' else ['OptimalCV']
        ref, ql_evals = reference(days,p,options,r,q,ql_modes)
        expected = ref['OptimalCV']
        if 'AsymptoticChF' in ref:
            assert max_gap(ref['AsymptoticChF'],expected) <= 2e-8,(name,max_gap(ref['AsymptoticChF'],expected))
        methods = ['tail'] if is_witness else ['tail','fourier','cos']
        repeats = (1 if is_witness else 1 if args.quick else 10)
        runs={method: [] for method in methods}
        for i in range(1 if args.quick else 3):
            for method in methods if i%2==0 else methods[::-1]:
                runs[method].append(native(exe,method,days,p,options,repeats,r,q,1e-9))
        row = {'scenario':name,'quotes':len(options),'quantlib_auto_branch':selector(days,p),
               'quantlib_evals':ql_evals,'native':{}}
        for method, obs in runs.items():
            all_prices = [v[0] for v in obs]
            errs = [max_gap(p,expected) for p in all_prices]
            fwd = S*math.exp((r-q)*days/365)
            df = math.exp(-r*days/365)
            for prices in all_prices:
                assert all(abs(v-e)<1e-9*df*max(fwd,k)+2e-9 for v,e,(_,k) in zip(prices,expected,options,strict=True)), (
                    name,method,max(errs))
                assert all(x>=0 for x in prices)
                assert all(abs((prices[i+1]-prices[i])-df*(fwd-options[i][1]))<2e-8
                           for i in range(0,len(prices),2)), (name,method,'parity')
            assert all(v[2:]==obs[0][2:] for v in obs)
            row['native'][method] = dict(max_price_error=max(errs),
                median_microseconds=statistics.median(v[1] for v in obs)*1e6,
                evaluations=obs[0][2],fallbacks=obs[0][3])
        if is_witness:
            row['independent_direct_gap'] = max_gap(runs['tail'][0][0][1::2],independent_strong_calls())
            assert row['independent_direct_gap'] < 2e-9,row
        if name=='original_steep':
            # This is the existing COS fallback fixture, not a tuned new panel.
            assert row['native']['tail']['fallbacks']==0
            assert row['native']['cos']['fallbacks']==len(options)
        result.append(row)
    print(json.dumps(dict(quantlib='1.44',tolerance=1e-9,cases=result),indent=2))


if __name__=='__main__':
    main()
