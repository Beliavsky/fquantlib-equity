"""Independent CIR term-price and theta checks; run with the cir_equity app."""
import csv
import math
from pathlib import Path
import subprocess
import sys

import numpy as np
from scipy.integrate import quad
from scipy.special import ndtr

from check_cir_equity import BASIC, cir_transform, european, ql


def native(exe, t, p, regimes, opts, early=None, cash=None, pre=True, grid=(448, 112, 420)):
    header = [100, t, 0, 0, *p, *grid, int(early is not None), int(cash is not None), 0, int(pre), len(opts)]
    rows = [header, [len(regimes)], *regimes]
    if early is not None:
        rows.append([early])
    if cash is not None:
        rows.append(cash)
    rows += opts
    body = "".join(" ".join(map(str, row))+"\n" for row in rows)
    call = subprocess.run([exe, "--term", "--theta"], input=body, text=True, capture_output=True, check=True, timeout=180)
    line, *values = call.stdout.splitlines()
    assert line.startswith("# bond_discount="), call.stdout
    res = list(csv.DictReader(values))
    assert len(res) == len(opts) and all(int(r["status"]) == 0 for r in res), call.stdout
    return [(float(r["price"]), float(r["theta"])) for r in res]


def integrals(regimes, a, b):
    cumq = cumv = left = 0.
    for right, q, v in regimes:
        w = max(0., min(b, right)-max(a, left))
        cumq += w*q
        cumv += w*v*v
        left = right
    return cumq, cumv


def eq_european(t, params, regimes, side, k):
    q, var = integrals(regimes, 0., t)
    return european(t, q/t, math.sqrt(var/t), params, side, k)


def black(s, k, b, q, var, side):
    f = s*math.exp(-q)/b
    if s <= 0:
        return 0. if side == 1 else b*k
    sd = math.sqrt(var)
    d1 = math.log(f/k)/sd+sd/2
    return b*side*(f*ndtr(side*d1)-k*ndtr(side*(d1-sd)))


def bermudan(params, regimes, side, k, t, early, cash, pre):
    b1, b2 = (float(cir_transform(u, params)) for u in (early, t))
    q1, var1 = integrals(regimes, 0., early)
    q2, var2 = integrals(regimes, early, t)

    def integrand(z):
        before = 100/b1*math.exp(-q1-.5*var1+math.sqrt(var1)*z)
        after = max(0., before-cash)
        payoff = max(0., side*((before if pre else after)-k))
        continuation = black(after, k, b2/b1, q2, var2, side)
        return max(payoff, continuation)*math.exp(-z*z/2)/math.sqrt(2*math.pi)

    return b1*quad(integrand, -11, 11, epsabs=2e-10, limit=280)[0]


def analytic_ql(t, p, regimes, side, k):
    q, v = integrals(regimes, 0., t)
    d = float(cir_transform(t,p))
    f = 100*math.exp(-q)/d
    return ql.BlackCalculator(ql.PlainVanillaPayoff(side,k),f,math.sqrt(v),d).value()


def main():
    exe = str(Path(sys.argv[1]).resolve())
    t = 2.
    regime_a = [(1., .015, .16), (2., .055, .32)]
    regime_b = [(1., .055, .32), (2., .015, .16)]
    opts = [(-1,85), (1,100), (-1,100), (1,115)]
    dparams = (*BASIC[:3], 0., 0.)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(["case", "side", "strike", "price", "reference", "price_error", "theta", "theta_reference"])
    eps = 1.e-6
    def check(case, o, y, value, tolerance, dtheta="", ttol=None):
        writer.writerow([case, *o, y[0], value, y[0]-value, y[1], dtheta])
        sys.stdout.flush()
        assert abs(y[0]-value)<tolerance, (case, o, y[0], value)
        if ttol is not None:
            assert abs(y[1]-dtheta)<ttol, (case,o,y[1],dtheta)

    for case, regimes in (("late_high", regime_a), ("early_high",regime_b)):
        shifted = [(u-eps,q,v) for u,q,v in regimes]
        for tag, p in (("deterministic",dparams), ("affine_cir",BASIC)):
            result = native(exe,t,p,regimes,opts)
            for o,y in zip(opts,result,strict=True):
                value=eq_european(t,p,regimes,*o)
                rolled=eq_european(t-eps,p,shifted,*o)
                if tag=="deterministic":
                    direct=analytic_ql(t,p,regimes,*o)
                    assert abs(value-direct)<1.e-9
                check(case+"_"+tag,o,y,value,3.e-9 if tag=="deterministic" else .002,
                      (rolled-value)/eps,2.e-5 if tag=="deterministic" else .012)
        for pre in True,False:
            results=native(exe,t,dparams,regimes,opts,early=1.,cash=(1.,10.),pre=pre)
            for o,y in zip(opts,results,strict=True):
                value=bermudan(dparams,regimes,*o,t,1.,10.,pre)
                check(case+("_pre" if pre else "_post"),o,y,value,.004)
    # A regime which starts strictly after maturity must be irrelevant.
    y=native(exe,1.,BASIC,regime_a,[(1,100)])[0]
    z=native(exe,1.,BASIC,[regime_a[0]],[(1,100)])[0]
    np.testing.assert_array_equal(y,z)


if __name__=="__main__":
    main()
