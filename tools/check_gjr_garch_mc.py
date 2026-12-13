"""Check the native strip against independent quadrature and simulation."""
import csv
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr

from check_gjr_garch import simulate


def native(exe, s, df, qdf, n, pars, strikes, sides, pairs, seed):
    with tempfile.TemporaryDirectory() as folder:
        src = Path(folder) / "strip.txt"
        src.write_text(
            f"{len(strikes)} {n} {s:.17g} {df:.17g} {qdf:.17g} {pairs} {seed}\n"
            + " ".join(map(str, pars)) + "\n"
            + "".join(f"{side} {k}\n" for side, k in zip(sides, strikes, strict=True)),
            encoding="ascii",
        )
        rows = list(csv.DictReader(subprocess.check_output([exe, str(src)], text=True).splitlines()))
    assert len(rows) == len(strikes)
    assert all(int(x["status"]) == 0 and int(x["pairs"]) == pairs for x in rows), rows
    return np.array([[float(x["price"]), float(x["standard_error"])] for x in rows])


def normals(index, seed):
    """Independent integer implementation of the published Philox2x32-10 rounds."""
    x, y = index, 31
    mask = (1 << 32) - 1
    for _ in range(10):
        prod = x * 0xD256D193
        x, y = (prod >> 32) ^ y ^ seed, prod & mask
        seed = (seed + 0x9E3779B9) & mask
    r = math.sqrt(-2 * math.log((x+0.5) / (1 << 32)))
    phase = math.tau * ((y+0.5) / (1 << 32))
    return r*math.cos(phase), r*math.sin(phase)


def path_price(z, s, df, qdf, p, strike, side):
    h, omega, alpha, beta, gamma, lam = p
    x = math.log(s * qdf / df)
    for shock in z:
        x += math.sqrt(h)*shock-h/2
        u = shock-lam
        h = omega + h*(beta+(alpha + (gamma if u < 0 else 0))*u*u)
    f = math.exp(x)
    d1 = (math.log(f/strike)+h/2)/math.sqrt(h)
    d2 = d1-math.sqrt(h)
    if side == "C":
        return df*(f*ndtr(d1)-strike*ndtr(d2))
    return df*(strike*ndtr(-d2)-f*ndtr(-d1))


def main():
    exe = str(Path(sys.argv[1]).resolve())
    p = (0.00036, 9e-6, .08, .80, .12, -.15)
    strikes = [95., 100., 105., 110.]
    sides = list("PPCC")
    seed = 0xFFFFFFFE
    for steps in [2, 3, 4, 7]:
        observed = native(exe, 100., .991, .998, steps, p, strikes, sides, 17, seed)
        samples = []
        for i in range(17):
            z = np.array([x for j in range(steps//2) for x in normals(i*1260+j, seed)])[:steps-1]
            samples.append([
                .5*(path_price(z,100.,.991,.998,p,k,s)+path_price(-z,100.,.991,.998,p,k,s))
                for k, s in zip(strikes,sides,strict=True)
            ])
        expected = np.stack((np.mean(samples,axis=0), np.std(samples,axis=0,ddof=1)/math.sqrt(17)), axis=1)
        np.testing.assert_allclose(observed, expected, rtol=0, atol=2e-13)
    print("16 fixed-seed price and paired-SE checks passed", flush=True)

    max_z = 0.
    df, qdf = .998, .999
    ks, ss = [95., 98., 100., 100., 102., 105.], list("PPPCCC")
    observed = native(exe, 100., df, qdf, 2, p, ks, ss, 262144, 143)
    for (price,se), k, s in zip(observed,ks,ss,strict=True):
        lam = p[-1]
        def f(z):
            return path_price([z],100.,df,qdf,p,k,s)*math.exp(-z*z/2)/math.sqrt(2*math.pi)
        exact = quad(f,-14,lam,epsabs=5e-13)[0]+quad(f,lam,14,epsabs=5e-13)[0]
        z = abs(price-exact)/se
        max_z = max(max_z,z)
        assert z < 5, (k,s,price,exact,se,z)
    print(f"6 independent two-step quadrature prices: max {max_z:.3f} SE", flush=True)

    print("case,steps,side,strike,native,native_se,python,python_se,combined_se_gap", flush=True)
    for case, pars in enumerate([(0.00016, 2e-6, .024, .93, .03, .1),p]):
        for n in [5,21,63,180]:
            df, qdf = math.exp(-.04*n/365), math.exp(-.015*n/365)
            ks = [80.,90.,95.,100.,100.,105.,110.,120.]
            ss = list("PPPPCCCC")
            obs = native(exe,100.,df,qdf,n,pars,ks,ss,262144,2026+case)
            ref = simulate(100.,df,qdf,n,pars,ks,ss,262144,81307+n+case*101)
            for i,(k,s) in enumerate(zip(ks,ss,strict=True)):
                pr,se = obs[i]
                py,pse = ref[i]
                denom = math.hypot(se,pse)
                z = abs(pr-py)/max(denom,1e-6)
                assert z < 5, (case,n,s,k,pr,se,py,pse,z)
                print(f"{case},{n},{s},{k:g},{pr:.9f},{se:.9f},{py:.9f},{pse:.9f},{z:.4f}",flush=True)


if __name__ == "__main__":
    main()
