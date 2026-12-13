"""Match QuantLib, then check replication against independently integrated payoffs."""
import csv
import io
import itertools
import json
import math
from pathlib import Path
import subprocess
import sys

from scipy.integrate import quad
from scipy.stats import norm


def black(f, k, discount, sd, is_call):
    z = math.log(f / k) / sd
    if is_call:
        return discount * (f * norm.cdf(z + sd / 2) - k * norm.cdf(z - sd / 2))
    return discount * (k * norm.cdf(-z + sd / 2) - f * norm.cdf(-z - sd / 2))


def run_native(exe, cases):
    lines = [str(len(cases))]
    for s, f, d, t, dk, pv, n, ps, pp, cs, cp in cases:
        lines.append(' '.join(map(str, (s, f, d, t, dk, pv, n, len(ps), len(cs)))))
        lines.extend(f'{k:.17g} {p:.17g}' for k, p in zip(ps + cs, pp + cp))
    data = '\n'.join(lines) + '\n'
    output = subprocess.run([exe], input=data, text=True, capture_output=True, check=True).stdout
    rows = list(csv.DictReader(io.StringIO(output)))
    assert len(rows) == len(cases)
    return rows, data


def ql_check(native, ql):
    cases, ql_lines = [], []
    for j, (s, q, r, days, shape, kind) in enumerate(itertools.product(
            (100., 167.), (0., 0.04), (-0.012, 0.05), (30, 90, 365),
            ('flat', 'skew'), ('even', 'irregular', 'one'))):
        t = days / 365
        d = math.exp(-r*t)
        f = s*math.exp(-q*t)/d
        left, right, dk = {
            'even': ([.50,.55,.60,.65,.70,.75,.80,.85,.90,.95,1.],
                     [1.,1.05,1.10,1.15,1.20,1.25,1.30,1.35], .05),
            'irregular': ([.37,.61,.67,.84,1.], [1.,1.01,1.18,1.34,1.79], .087),
            'one': ([1.], [1.], .05),
        }[kind]
        ps, cs, dk = [s*x for x in left], [s*x for x in right], s*dk
        vol = lambda k: 0.2 if shape == 'flat' else 0.4 - 0.2*k/s
        pp = [black(f,k,d,vol(k)*math.sqrt(t),False) for k in ps]
        cp = [black(f,k,d,vol(k)*math.sqrt(t),True) for k in cs]
        n = (-1)**j*50000.
        cases.append((s,f,d,t,dk,.04,n,ps,pp,cs,cp))
        ql_lines.append(' '.join(map(str, (s,r,q,days,dk,.04,n,len(ps),len(cs)))))
        ql_lines.extend(f'{k:.17g} {vol(k):.17g}' for k in ps + cs)
    rows, _ = run_native(native, cases)
    values = subprocess.run([ql], input='\n'.join(ql_lines)+'\n', capture_output=True,
                            text=True, check=True).stdout.splitlines()
    assert len(values) == len(rows)
    ev, ep = [], []
    for row, line in zip(rows, values):
        v, p = map(float, line.split())
        # Very sparse strips and a distant split can give negative estimates.
        assert int(row['ql_status']) == (0 if v >= 0 else 2)
        ev.append(abs(float(row['ql_variance'])-v))
        ep.append(abs(float(row['ql_pv'])-p))
    assert max(ev) < 2e-13 and max(ep) < 1e-8
    return dict(cases=len(rows), max_variance_error=max(ev), max_pv_error=max(ep))


def piecewise_expectation(f, t, ps, cs, dk, components):
    b = cs[0]
    def g(x):
        h = (x - b) / b
        return (2/t)*(h - math.log1p(h))

    knots = [ps[0]-dk, *ps, *cs[1:], cs[-1]+dk]
    p = [g(x) for x in knots]
    slopes = [(y-x)/(v-u) for x, y, u, v in zip(p, p[1:], knots, knots[1:])]
    # Integrate each linear piece in lognormal-normal coordinates. Use the
    # first and last slopes outside the synthetic end knots; do not clamp.
    knots = [0., *knots[1:-1], math.inf]
    value = 0.
    for prob, m, vol in components:
        sd = vol*math.sqrt(t)
        logmean = math.log(m)-sd**2/2
        for a, b, slope, p0, x0 in zip(knots, knots[1:], slopes, p, [ps[0]-dk,*ps,*cs[1:]]):
            za = max(-13., (math.log(a)-logmean)/sd) if a else -13.
            zb = min(13., (math.log(b)-logmean)/sd) if math.isfinite(b) else 13.
            if za < zb:
                value += prob*quad(lambda z: (p0+slope*(math.exp(logmean+sd*z)-x0))*norm.pdf(z),
                                   za, zb, epsabs=1e-13)[0]
    boundary = cs[0]
    h = (f-boundary)/boundary
    return value+(2/t)*(math.log1p(h)-h)


def independent_check(exe):
    t, s, r, q = 1., 100., .04, .03
    d, f = math.exp(-r*t), s*math.exp((r-q)*t)
    cases, labels, expected = [], [], []
    for label, components in [
        ('flat_20pct', [(1.,f,.20)]),
        ('downside_mixture', [(.12,.65*f,.42),(.88,(1-.12*.65)/.88*f,.18)]),
    ]:
        exact = -2/t*sum(w*(math.log(m/f)-vol**2*t/2) for w,m,vol in components)
        for grid, lo, hi, dk in [('wide_fine',20,250,1), ('wide_coarse',20,250,5),
                                 ('narrow_fine',85,115,1), ('narrow_coarse',85,115,5),
                                 ('missing_left',85,250,1), ('missing_right',20,115,1)]:
            ps = list(range(lo,101,dk))
            cs = list(range(100,hi+1,dk))
            pp = [sum(w*black(m,k,d,v*math.sqrt(t),False) for w,m,v in components) for k in ps]
            cp = [sum(w*black(m,k,d,v*math.sqrt(t),True) for w,m,v in components) for k in cs]
            cases.append((s,f,d,t,dk,.04,50000,ps,pp,cs,cp))
            labels.append((label,grid,exact))
            expected.append(piecewise_expectation(f,t,ps,cs,dk,components))
    rows, _ = run_native(exe, cases)
    table = []
    for (label,grid,exact), target, row in zip(labels, expected, rows):
        v = float(row['variance'])
        assert int(row['status']) == 0 and abs(v-target) < 1e-12
        table.append(dict(model=label, grid=grid, replication=v, independent_piecewise=target,
                          continuous_log_contract=exact, implied_vol_pct=100*math.sqrt(v),
                          reference_vol_pct=100*math.sqrt(exact), ql_variance=float(row['ql_variance'])))
    return table


def make_demo(exe, path):
    s, t, r = 100., 90/365, .05
    d = math.exp(-r*t)
    f = s/d
    ps, cs = list(range(50,101,5)), list(range(100,136,5))
    pp = [black(f,k,d,(.4-.002*k)*math.sqrt(t),False) for k in ps]
    cp = [black(f,k,d,(.4-.002*k)*math.sqrt(t),True) for k in cs]
    rows, data = run_native(exe, [(s,f,d,t,5.,.04,50000.,ps,pp,cs,cp)])
    assert abs(float(rows[0]['variance'])-.04189) < .0001
    path.write_text(data)
    return rows[0]


if __name__ == '__main__':
    exe, ref, output, demo = sys.argv[1:]
    result = dict(quantlib=ql_check(exe,ref), independent=independent_check(exe),
                  published_example=make_demo(exe,Path(demo)))
    text = json.dumps(result, indent=2) + '\n'
    Path(output).write_text(text)
    print(text)
