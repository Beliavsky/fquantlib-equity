#!/usr/bin/env python3
"""Independent QuantLib anchors and paired QE time-discretization check."""
import csv
import math
import subprocess
import sys

import numpy as np
import QuantLib as ql
from scipy.special import ndtr


def process(spot, r, q, model):
    today = ql.Date(5, ql.December, 2026)
    ql.Settings.instance().evaluationDate = today
    dc = ql.Actual365Fixed()
    rate = ql.YieldTermStructureHandle(ql.FlatForward(today, r, dc))
    div = ql.YieldTermStructureHandle(ql.FlatForward(today, q, dc))
    return today, ql.HestonProcess(
        rate, div, ql.QuoteHandle(ql.SimpleQuote(spot)), *model, ql.HestonProcess.QuadraticExponentialMartingale
    )


def check_step_fixtures():
    _, p = process(100, 0.03, 0.012, (0.032, 1.4, 0.045, 0.55, -0.72))
    fixtures = [
        (0.032, 0.05, -0.7, 102.898151731695, 0.0164673824661),
        (0.001, 0.25, -0.5, 102.821591408438, 0.0),
        (0.001, 0.25, 1.5, 95.810596690396, 0.0517057477466),
    ]
    for v, dt, zv, want_s, want_v in fixtures:
        s2, v2 = p.evolve(0.0, ql.Array([100, v]), dt, ql.Array([0.25, zv]))
        assert abs(s2 - want_s) < 2e-11 and abs(v2 - want_v) < 8e-14, (dt, s2, v2)


def analytic(side, s, k, days, r, q, model):
    today, p = process(s, r, q, model)
    option = ql.VanillaOption(
        ql.PlainVanillaPayoff(ql.Option.Call if side == "C" else ql.Option.Put, k),
        ql.EuropeanExercise(today + days),
    )
    option.setPricingEngine(ql.AnalyticHestonEngine(ql.HestonModel(p), 128))
    return option.NPV()


def conditional_payoff(side, s, k, t, r, q, model, z):
    """Freeze variance draws and integrate out the independent spot normals."""
    v0, kappa, theta, volvol, rho = model
    dt = t / z.shape[1]
    decay = math.exp(-kappa * dt)
    drop = -math.expm1(-kappa * dt)
    k1 = 0.5 * dt * (kappa * rho / volvol - 0.5) - rho / volvol
    k2 = k1 + 2 * rho / volvol
    k34 = 0.5 * dt * (1 - rho**2)
    mgf_a = k2 + 0.5 * k34
    v = np.full(len(z), v0)
    loc = np.full(len(z), (r - q) * t)
    rvar = np.zeros(len(z))
    for draw in z.T:
        m = theta * drop + v * decay
        psi = (volvol**2 / kappa) * drop * (v * decay + 0.5 * theta * drop) / m**2
        quad = psi < 1.5
        ex = ~quad
        nxt, log_mgf = np.zeros_like(v), np.zeros_like(v)
        with np.errstate(invalid="raise", divide="raise", over="raise"):
            x = 2 / psi[quad]
            b2 = x - 1 + np.sqrt(x * (x - 1))
            a = m[quad] / (1 + b2)
            nxt[quad] = a * (np.sqrt(b2) + draw[quad])**2
            g = 1 - 2 * a * mgf_a
            log_mgf[quad] = mgf_a * b2 * a / g - 0.5 * np.log(g)
            w = 2 / (1 + psi[ex])
            beta = w / m[ex]
            tail = ndtr(-draw[ex])
            nxt[ex] = np.maximum(0, np.log(w / tail) / beta)
            log_mgf[ex] = np.log(1 - w + beta * w / (beta - mgf_a))
        loc += k1 * v + k2 * nxt - ((k1 + 0.5 * k34) * v + log_mgf)
        rvar += k34 * (v + nxt)
        v = nxt
    fwd = s * np.exp(loc + 0.5 * rvar)
    width = np.sqrt(rvar)
    sign = 1 if side == "C" else -1
    result = np.maximum(0.0, sign * (fwd - k))
    nz = width > 0
    h = np.log(fwd[nz] / k) / width[nz]
    result[nz] = sign * (fwd[nz] * ndtr(sign * (h + 0.5 * width[nz]))
                         - k * ndtr(sign * (h - 0.5 * width[nz])))
    return np.exp(-r * t) * result


def main(binary):
    check_step_fixtures()
    print("QuantLib QE: quadratic, zero atom and exponential-tail step fixtures verified")
    cases = [
        ("C", 100, 100, 182, 0.03, 0.012, (0.032, 1.4, 0.045, 0.55, -0.72)),
        ("P", 100, 105, 365, 0.04, 0.000, (0.04, 2, 0.04, 0.30, -0.55)),
        ("P", 100, 95, 274, 0.02, 0.020, (0.02, 0.8, 0.05, 0.50, 0.55)),
        ("C", 100, 105, 122, 0.03, 0.005, (0.010, 0.8, 0.045, 0.90, -0.8)),
    ]
    for i, (side, s, k, days, r, q, model) in enumerate(cases):
        ref = analytic(side, s, k, days, r, q, model)
        args = [side, s, k, days / 365, r, q, *model]
        out = subprocess.check_output(
            [binary, *map(str, args), "--paths=262144", "--steps=96", f"--seed={52+i}"], text=True
        )
        row = next(csv.DictReader(out.splitlines()))
        price, se = (float(row[name]) for name in ("price", "standard_error"))
        print(f"Direct MC {i+1}: {price:.8f}; QuantLib {ref:.8f}; SE {se:.8f}")
        assert abs(price - ref) < 4 * se + 0.02, (price, ref, se)

    # Build each coarse variance normal by aggregating the corresponding fine
    # normals, so the difference has its own paired sampling error.
    side, s, k, days, r, q, model = cases[-1]
    z = np.random.default_rng(15).standard_normal((262144, 32))
    panels = []
    for steps in (1, 4, 32):
        used = z.reshape(len(z), steps, -1).sum(axis=-1) / math.sqrt(32 / steps)
        v = conditional_payoff(side, s, k, days / 365, r, q, model, used)
        panels.append(v)
        print(f"Conditional check, {steps:2d} steps: {v.mean():.8f}; SE {v.std(ddof=1)/np.sqrt(len(v)):.8f}")
    for steps, coarse in zip((1, 4), panels):
        d = panels[-1] - coarse
        print(f"Paired 32 minus {steps} steps: {d.mean():+.8f}; SE {d.std(ddof=1)/np.sqrt(len(d)):.8f}")
    ref = analytic(side, s, k, days, r, q, model)
    fine = panels[-1]
    assert abs(fine.mean() - ref) <= 4 * fine.std(ddof=1) / np.sqrt(len(fine)) + .03


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("usage: compare_quantlib_heston_mc.py path/to/heston_mc_vanilla")
    main(sys.argv[1])
