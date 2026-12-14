"""Reference Heston VIX futures by integrating sqrt(a v_T + b) against the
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
    print(f"worst relative difference {worst:.1e}")
    return 0 if worst < 1e-9 else 1


if __name__ == "__main__":
    sys.exit(main())
