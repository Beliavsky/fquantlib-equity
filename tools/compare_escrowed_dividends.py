"""Independent QuantLib 1.41 plus one-decision SciPy quadrature checks."""
from argparse import ArgumentParser
import csv
from io import StringIO
from itertools import product
from math import exp, log, pi, sqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

import QuantLib as ql
from scipy.integrate import quad
from scipy.special import ndtr


def black(side, X, K, h, r, q, vol):
    if X == 0 or K <= 0:
        return max(side * (X * exp(-q * h) - K * exp(-r * h)), 0.)
    sigma = vol * sqrt(h)
    d1 = (log(X / K) + (r - q) * h) / sigma + .5 * sigma
    d2 = d1 - sigma
    return side * (X * exp(-q * h) * ndtr(side * d1) - K * exp(-r * h) * ndtr(side * d2))


def one_decision(side, s, k, days, r, q, vol, divs, decision, pre=True):
    tau, t = decision / 365, days / 365
    carry = r - q
    initial = s - sum(d * exp(-carry * (date / 365)) for date, d in divs)
    reserve = sum(d * exp(-carry * ((date - decision) / 365)) for date, d in divs
                  if date > decision or (pre and date == decision))

    def payoff(z):
        x = initial * exp((carry - .5 * vol**2) * tau + vol * sqrt(tau) * z)
        continue_ = black(side, x, k, t - tau, r, q, vol)
        return max(side * (x + reserve - k), continue_) * exp(-.5 * z*z) / sqrt(2*pi)

    return exp(-r * tau) * quad(payoff, -12, 12, epsabs=1.e-10, epsrel=1.e-10, limit=256)[0]


def quantlib_price(side, style, s, k, days, r, q, sig, divs, exercise):
    today = ql.Date(3, 3, 2025)
    ql.Settings.instance().evaluationDate = today
    dc = ql.Actual365Fixed()
    df = ql.YieldTermStructureHandle(ql.FlatForward(today, r, dc))
    yf = ql.YieldTermStructureHandle(ql.FlatForward(today, q, dc))
    vol = ql.BlackVolTermStructureHandle(ql.BlackConstantVol(today, ql.NullCalendar(), sig, dc))
    spot = ql.QuoteHandle(ql.SimpleQuote(s))
    process = ql.BlackScholesMertonProcess(spot, yf, df, vol)
    expiry = today + days
    payoff = ql.PlainVanillaPayoff(ql.Option.Call if side == 1 else ql.Option.Put, k)
    sched = [ql.FixedDividend(amount, today + date) for date, amount in divs]
    if style == 0:
        ex = ql.EuropeanExercise(expiry)
    elif style == 1:
        ex = ql.AmericanExercise(today, expiry)
    else:
        ex = ql.BermudanExercise([today + date for date in exercise] + [expiry])
    option = ql.VanillaOption(payoff, ex)
    option.setPricingEngine(ql.FdBlackScholesVanillaEngine(
        process, sched, 1400, 1000, 2, ql.FdmSchemeDesc.CrankNicolson(),
        False, 0., ql.FdBlackScholesVanillaEngine.Escrowed))
    return option.NPV()


def panel(exe, cases, space, time):
    with TemporaryDirectory() as tmp:
        f = Path(tmp) / "case.txt"
        with f.open("w") as stream:
            print(len(cases), space, time, file=stream)
            for side, style, s, k, days, r, q, vol, divs, decisions in cases:
                print(side, style, s, k, format(days/365, ".17g"), r, q, vol, len(divs), len(decisions), -1, file=stream)
                for d, a in divs:
                    print(format(d/365, ".17g"), a, file=stream)
                for e in decisions:
                    print(format(e/365, ".17g"), file=stream)
        p = run([str(exe.resolve()), str(f)], check=True, capture_output=True, text=True)
        rows = list(csv.DictReader(StringIO(p.stdout)))
    assert len(rows) == len(cases)
    assert all(r["price_status"] == "ok" for r in rows)
    return [float(row["escrowed_price"]) for row in rows]


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("exe", type=Path)
    a = p.parse_args()
    cases = [(side, style, 100., k, 365, r, q, v, divs, [100, 220] if style == 2 else [])
             for side, style, k, (r, q, v, divs) in product([-1, 1], range(3), [85., 97., 110.], [
                 (.06, .018, .24, [(96, 5.), (243, 8.)]),
                 (.025, .04, .37, [(130, 10.)]),
                 (-.02, .015, .20, [(180, 3.5)])])]
    # The decision is exactly on the dividend date. A separate off-date
    # fixture checks the approach to that instant from the post-ex side.
    coincident = [(side, 2, 100., k, 365, .05, .02, .26, [(180, 12.)], [day])
                  for side, k, day in product([-1, 1], [82., 100., 112.], [180, 181])]
    ours = panel(a.exe, cases + coincident, 1200, 2200)
    ql_err = [[], [], []]
    for case, got in zip(cases, ours):
        ref = quantlib_price(*case)
        style = case[1]
        err = abs(got - ref)
        ql_err[style].append(err)
        assert err < [.003, .013, .004][style], (case, got, ref, err)
    sc_err = []
    for case, got in zip(coincident, ours[len(cases):]):
        side, _, s, k, days, r, q, vol, divs, ex = case
        ref = one_decision(side, s, k, days, r, q, vol, divs, ex[0])
        sc_err.append(abs(got - ref))
        assert abs(got - ref) < .004, (case, got, ref)
    print("QuantLib checks (European, American, Bermudan):", [len(e) for e in ql_err],
          "max per-share difference:", [round(max(e), 8) for e in ql_err])
    print("Independent one-decision checks:", len(sc_err), "max per-share difference:", max(sc_err))
    call = next(c for c in coincident if c[0] == 1 and c[3] == 100 and c[-1] == [180])
    side, _, s, k, days, r, q, vol, divs, ex = call
    print("ATM call exercise on ex-date, pre/post:",
          one_decision(side, s, k, days, r, q, vol, divs, ex[0]),
          one_decision(side, s, k, days, r, q, vol, divs, ex[0], pre=False))


if __name__ == "__main__":
    main()
