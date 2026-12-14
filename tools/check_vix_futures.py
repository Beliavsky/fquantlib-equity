"""Reference Heston VIX futures and VIX calls by integrating against the
noncentral chi-square law of v_T (SciPy), and compare with the vix_futures CLI.

Run from the repository root:  python tools/check_vix_futures.py
"""
import csv
import io
import subprocess
import sys

import numpy as np
from scipy import integrate, stats

TAU = 30 / 365
CASES = [  # v0, kappa, theta, sigma, maturity
    (0.04, 1.5, 0.04, 0.5, 0.25),
    (0.02, 3.0, 0.05, 0.8, 0.5),
    (0.09, 0.5, 0.03, 0.3, 1.0),
    (0.04, 2.0, 0.04, 1.2, 0.1),  # 4 kappa theta / sigma^2 = 0.22: density singular at 0
]


def reference(v0, kappa, theta, sigma, t):
    a = (1 - np.exp(-kappa * TAU)) / (kappa * TAU)
    b = theta * (1 - a)
    c = sigma**2 * (1 - np.exp(-kappa * t)) / (4 * kappa)
    dist = stats.ncx2(4 * kappa * theta / sigma**2, v0 * np.exp(-kappa * t) / c)
    f = lambda x: np.sqrt(a * c * x + b) * dist.pdf(x)
    hi = dist.ppf(1 - 1e-15)
    edges = np.linspace(0, hi, 50)
    total = sum(integrate.quad(f, lo, up, limit=200, epsabs=0, epsrel=1e-13)[0]
                for lo, up in zip(edges[:-1], edges[1:]))
    total += integrate.quad(f, hi, np.inf, limit=200)[0]
    return 100 * total


OPTION_CASES = [  # v0, kappa, theta, sigma, maturity, rate, strikes
    (0.04, 1.5, 0.04, 0.5, 0.25, 0.03, (12.0, 15.0, 20.0, 30.0, 50.0)),
    (0.04, 3.0, 0.04, 1.0, 1 / 52, 0.03, (15.0, 20.0, 30.0)),
    (0.04, 2.0, 0.04, 1.2, 0.1, 0.03, (10.0, 15.0, 25.0, 40.0)),
]


def reference_call(v0, kappa, theta, sigma, t, rate, strike):
    a = (1 - np.exp(-kappa * TAU)) / (kappa * TAU)
    b = theta * (1 - a)
    c = sigma**2 * (1 - np.exp(-kappa * t)) / (4 * kappa)
    dist = stats.ncx2(4 * kappa * theta / sigma**2, v0 * np.exp(-kappa * t) / c)
    lower = max(((strike / 100) ** 2 - b) / a / c, 0.0)
    f = lambda x: (100 * np.sqrt(a * c * x + b) - strike) * dist.pdf(x)
    edges = np.linspace(lower, max(dist.ppf(1 - 1e-16), lower + 50), 80)
    total = sum(integrate.quad(f, lo, up, limit=300, epsabs=0, epsrel=1e-13)[0]
                for lo, up in zip(edges[:-1], edges[1:]))
    total += integrate.quad(f, edges[-1], np.inf, limit=300)[0]
    return np.exp(-rate * t) * total


def main():
    worst = 0.0
    for v0, kappa, theta, sigma, t in CASES:
        text = f"heston\n{v0} {kappa} {theta} {sigma}\n1\n{t}\n"
        out = subprocess.run(["fpm", "run", "--profile", "release", "vix_futures"], input=text,
                             capture_output=True, text=True, check=True).stdout
        row = next(csv.DictReader(io.StringIO(out)))
        ref = reference(v0, kappa, theta, sigma, t)
        rel = abs(float(row["price"]) - ref) / ref
        worst = max(worst, rel)
        print(f"{(v0, kappa, theta, sigma, t)}  reference {ref:.15f}  CLI {float(row['price']):.15f}  rel {rel:.1e}")
    for v0, kappa, theta, sigma, t, rate, strikes in OPTION_CASES:
        text = (f"heston_option\n{v0} {kappa} {theta} {sigma}\n{t!r} {rate} {len(strikes)}\n"
                + " ".join(map(str, strikes)) + "\n")
        out = subprocess.run(["fpm", "run", "--profile", "release", "vix_futures"], input=text,
                             capture_output=True, text=True, check=True).stdout
        for row, strike in zip(csv.DictReader(io.StringIO(out)), strikes):
            ref = reference_call(v0, kappa, theta, sigma, t, rate, strike)
            rel = abs(float(row["call"]) - ref) / ref
            worst = max(worst, rel)
            print(f"call {(v0, kappa, theta, sigma, round(t, 6))} K={strike:g}  reference {ref:.15g}  "
                  f"CLI {float(row['call']):.15g}  rel {rel:.1e}")
    print(f"worst relative difference {worst:.1e}")
    return 0 if worst < 1e-9 else 1


if __name__ == "__main__":
    sys.exit(main())
