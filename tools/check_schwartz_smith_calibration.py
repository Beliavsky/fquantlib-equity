"""Independent synthetic covariance and price fixtures; scipy is test-only."""
import argparse
import subprocess
from math import exp, log, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr
from scipy.optimize import least_squares

TODAY = 739500
MODEL = (1.2, 0.38, 0.21, -0.33)
DELIVERIES = [122, 243, 365, 486, 730]
FUTURES = dict(zip(DELIVERIES, [78, 76, 75, 73, 71]))


def moments(t, u, v, model):
    k, short, long, rho = model

    def cov(a, b):
        return quad(lambda s: short**2 * exp(-k * (a+b-2*s)) + long**2 +
                    rho*short*long*(exp(-k*(a-s))+exp(-k*(b-s))), 0, t,
                    epsabs=5e-15)[0]

    return cov(u, u), cov(v, v), cov(u, v)


def price(days, i, j, strike, side, model=MODEL):
    t, u, v = np.array([days, i, j])/365
    va, vb, cab = moments(t, u, v, model)
    df = exp(-0.04*t)
    f, g = FUTURES[i], FUTURES[j]
    a, b = cab/sqrt(vb), sqrt(vb)
    w = sqrt(va-a*a)

    def integrand(z):
        fz, gz = f*exp(a*z-a*a/2), g*exp(b*z-vb/2)
        kz = gz + strike
        if kz <= 0:
            call = fz-kz
        else:
            d1 = log(fz/kz)/w+w/2
            call = fz*ndtr(d1)-kz*ndtr(d1-w)
        return (call if side == 1 else call-fz+kz)*exp(-z*z/2)/sqrt(2*np.pi)

    return df * quad(integrand, -13, 13, epsabs=2e-12, epsrel=2e-12)[0]


def fixture(model=MODEL):
    vs = []
    ss = []
    hs = []
    for days in [45, 91]:
        t = days/365
        for i in DELIVERIES:
            va, _, _ = moments(t, i/365, i/365, model)
            vs.append((TODAY+days, TODAY+i, sqrt(va/t), 0.005))
        for target, pairs in [(ss, [(122, 243), (243, 365), (365, 486)]),
                              (hs, [(122, 730), (243, 486), (365, 730)])]:
            for i, j in pairs:
                for k, side in [(0, 1), (5, 1), (-4, -1)]:
                    target.append((TODAY+days, TODAY+i, TODAY+j, 1, FUTURES[i], FUTURES[j],
                                   exp(-0.04*t), side, k, price(days, i, j, k, side, model), 0.03))
    rows = [(TODAY, len(vs), len(ss), len(hs)), *vs, *ss, *hs]
    return "\n".join(" ".join(map(str, row)) for row in rows)+"\n"


def run(exe, data, model):
    result = subprocess.run([exe], input=data, text=True, check=True, capture_output=True)
    rows = [line.split(",") for line in result.stdout.splitlines()]
    assert len(rows) == 20
    np.testing.assert_allclose(np.array(rows[0][1:], float), model, rtol=0, atol=1e-7)
    assert rows[1][1:4] == ["0", "4", "F"]
    assert float(rows[1][-1]) < 1e-7
    error = max(abs(float(row[-1])) for row in rows[2:])
    assert error < 1e-8
    return error


def noisy_fit(exe, data):
    """Perturb mids deterministically and independently minimize the same objective."""
    header, *rows = [line.split() for line in data.splitlines()]
    nv, ns, _ = map(int, header[1:])
    vol = np.array(rows[:nv], float)
    spr = np.array(rows[nv:nv+ns], float)
    vol[:, 2] += 0.003*np.sin(np.arange(nv))
    spr[:, 9] += 0.02*(1+np.cos(np.arange(ns)))

    def residual(model):
        a = []
        b = []
        for expiry, delivery, target, scale in vol:
            t, d = (np.array([expiry, delivery])-TODAY)/365
            va, _, _ = moments(t, d, d, model)
            a.append((sqrt(va/t)-target)/scale)
        for expiry, i, j, _, _, _, _, side, k, target, scale in spr:
            p = price(expiry-TODAY, i-TODAY, j-TODAY, k, side, model)
            b.append((p-target)/scale)
        return np.array(a+b)

    for row, value in zip(rows[:nv], vol[:, 2]):
        row[2] = str(value)
    for row, value in zip(rows[nv:nv+ns], spr[:, 9]):
        row[9] = str(value)
    new_data = "\n".join(" ".join(row) for row in [header, *rows])+"\n"
    r = subprocess.run([exe], input=new_data, text=True, check=True, capture_output=True)
    rows_out = [line.split(",") for line in r.stdout.splitlines()]
    ref = least_squares(residual, MODEL, bounds=([.001,.0001,.0001,-.999], [30,3,3,.999]),
                        gtol=1e-10, ftol=1e-10, xtol=1e-10)
    assert ref.success and rows_out[1][1:4] == ["0", "4", "F"]
    rms = np.sqrt(np.mean(ref.fun**2))
    np.testing.assert_allclose(np.array(rows_out[0][1:], float), ref.x, rtol=0, atol=2e-6)
    assert abs(float(rows_out[1][4])-rms) < 1e-9
    return rms


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe")
    ap.add_argument("--write", type=Path)
    args = ap.parse_args()
    data = fixture()
    if args.write:
        args.write.write_text(data)
    if args.exe:
        models = [MODEL, (0.47, 0.29, 0.14, 0.57), (3.8, 0.43, 0.18, -0.72)]
        errors = [run(args.exe, fixture(model), model) for model in models]
        print(f"{18*len(models)} held-out premiums, worst absolute error {max(errors):.9g}")
        print(f"Noisy panel scaled RMS agrees with independent SciPy fit: {noisy_fit(args.exe, data):.9g}")
