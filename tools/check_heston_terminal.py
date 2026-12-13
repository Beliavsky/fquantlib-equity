"""QuantLib 1.41 log-distribution comparisons and independent Riccati oracle."""
import argparse
import csv
from io import StringIO
from math import exp, log, pi
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.integrate import simpson
from scipy.optimize import brentq
import QuantLib as ql


def read(exe, panel):
    p = subprocess.run([exe, panel], check=True, capture_output=True, text=True)
    rows = list(csv.DictReader(StringIO(p.stdout)))
    assert all(r["status"] == "ok" for r in rows)
    return rows


def riccati(z, t, model):
    v0, k, theta, sigma, rho = model
    a = np.zeros_like(z, dtype=complex)
    b = np.zeros_like(a)
    g = rho * sigma * z - k
    d = .5 * (z*z - z)
    h = t / 1200

    def f(y):
        return .5*sigma*sigma*y*y + g*y + d

    for _ in range(1200):
        p = f(b)
        b2 = b + h*p/2
        q = f(b2)
        b3 = b + h*q/2
        r = f(b3)
        b4 = b + h*r
        s = f(b4)
        a += (k*theta*h/6)*(b + 2*b2 + 2*b3 + b4)
        b += (h/6)*(p + 2*q + 2*r + s)
    return np.exp(a + v0*b)


def oracle(rows):
    f, t = 103., .75
    model = (.03, 1.4, .055, .72, -.65)
    u = np.arange(6145) / 16
    cf = riccati(1j*u, t, model)
    v0, k, theta, *_ = model
    integrated = theta*t + (v0-theta)*(-np.expm1(-k*t))/k

    def eval_at(x):
        y = x - log(f)
        z = np.exp(-1j*u*y)*cf
        signal = np.r_[-integrated/2-y, z[1:].imag/u[1:]]
        return .5-simpson(signal, x=u)/pi, simpson(z.real, x=u)/pi

    largest = [0., 0., 0.]
    for row in rows:
        x = float(row["log_spot"])
        c, d = eval_at(x)
        if row["mode"] == "0":
            ec = abs(c - float(row["cdf"]))
            ed = abs(d - float(row["log_density"]))
            assert ec < 3e-9 and ed < 3e-8, (row, c, d)
            largest[0] = max(largest[0], ec)
            largest[1] = max(largest[1], ed)
        else:
            p = float(row["input"])
            x_exact = brentq(lambda x: eval_at(x)[0]-p, log(5), log(400), xtol=1e-12)
            assert abs(c-p) < 1.1e-9, (row, c)
            largest[2] = max(largest[2], abs(exp(x_exact)-exp(x)))
    print("Independent Riccati-ODE fixture (14 cases), max CDF/log-density/spot quantile error:", largest)


def quantlib_calc(s, t, r, q, p):
    v0, k, theta, sigma, rho = p
    d = ql.Date(3, 3, 2025)
    dc = ql.Actual365Fixed()
    rf = ql.YieldTermStructureHandle(ql.FlatForward(d, r, dc))
    yf = ql.YieldTermStructureHandle(ql.FlatForward(d, q, dc))
    p = ql.HestonProcess(rf, yf, ql.QuoteHandle(ql.SimpleQuote(s)), v0, k, theta, sigma, rho)
    return ql.HestonRNDCalculator(p, 2e-9, 250000)


def comparison(exe):
    cases = [
        (100., .75, -log(.96)/.75, -log(.9888)/.75, (.03, 1.4, .055, .72, -.65)),
        (80., .2, .03, .012, (.04, 2., .06, .32, .25)),
        (123., 2.5, -.021, .025, (.025, .85, .032, .51, -.52)),
        (100., 5., .035, .017, (.09, 3., .05, .4, .85)),
        (5000., 1./52, .04, .015, (.022, 1.7, .033, .5, -.7)),
        (54., 3.3, .04, .01, (.025, .75, .05, .07, -.96)),
    ]
    cmax = dmax = qmax = probmax = 0.
    counts = [0, 0]
    lines, refs = [], []
    for s, t, r, q, p in cases:
        calc = quantlib_calc(s, t, r, q, p)
        f = s * exp((r-q)*t)
        v0, kappa, theta, _, _ = p
        std = (theta*t+(v0-theta)*(-np.expm1(-kappa*t))/kappa)**.5
        for m in [-2., -1., -.5, 0., .5, 1., 2.]:
            spot = f * exp(m*std)
            lines.append((0, spot, f, t, *p))
            refs.append((calc, t))
        for prob in [.001, .01, .1, .5, .9, .99, .999]:
            lines.append((1, prob, f, t, *p))
            refs.append((calc, t))
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / 'panel.txt'
        path.write_text(str(len(lines))+'\n' + '\n'.join(' '.join(str(v) for v in row) for row in lines)+'\n')
        rows = read(exe, path)
    assert len(rows)==len(lines)
    for row, (calc,t) in zip(rows, refs):
        mode = int(row["mode"])
        counts[mode] += 1
        x = float(row["log_spot"])
        if mode == 0:
            c = abs(calc.cdf(x,t)-float(row["cdf"]))
            d = abs(calc.pdf(x,t)-float(row["log_density"]))
            assert c < 7e-8 and d < 3e-7, (row,c,d)
            cmax,dmax = max(cmax,c),max(dmax,d)
        else:
            p = float(row["input"])
            q = abs(calc.invcdf(p,t)-x)
            e = abs(calc.cdf(x,t)-p)
            assert q < 2e-6 and e < 8e-9, (row,q,e)
            qmax,probmax = max(qmax,q),max(probmax,e)
    print(f"QuantLib {ql.__version__}: {counts}, max CDF {cmax:.3g}, log-density {dmax:.3g}, "
          f"log-quantile {qmax:.3g}, quantile probability residual {probmax:.3g}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("exe", type=lambda x: Path(x).resolve())
    a = p.parse_args()
    oracle(read(a.exe, Path("fixtures/heston_terminal_panel.txt")))
    comparison(a.exe)


if __name__ == "__main__":
    main()
