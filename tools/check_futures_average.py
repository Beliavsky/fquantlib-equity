"""Independent two-fixing quadrature and QuantLib 1.44 MC comparisons."""
import argparse
import csv
import io
import subprocess
from math import exp, log, pi, sqrt

import QuantLib as ql
from scipy.integrate import quad
from scipy.special import ndtr

TODAY = 739500
QLTODAY = ql.Date(19, 8, 2025)
EXPIRY = 91
DF = .99
F = 75.


def compare_native(exe, fix, past, total, vol, strikes, control=True, pairs=100000):
    n = len(strikes)
    lines = [f"{TODAY} {TODAY+EXPIRY} {TODAY+120} 1 {F} {DF} {vol}",
             f"{past} {total} {len(fix)} {pairs} 2026 {control} {n}"]
    if fix:
        lines.append(" ".join(str(TODAY+d) for d in fix))
    lines += [f"{side} {k}" for side, k in strikes]
    r = subprocess.run([exe], input="\n".join(lines)+"\n", text=True,
                       capture_output=True, check=True)
    assert not r.stderr, r.stderr
    rows = list(csv.DictReader(io.StringIO(r.stdout)))
    assert len(rows) == n
    assert all(int(row["status"]) == 0 for row in rows)
    return [(float(row["price"]), float(row["standard_error"])) for row in rows]


def ql_reference(fix, past, total, vol, strikes):
    dc = ql.Actual365Fixed()
    ql.Settings.instance().evaluationDate = QLTODAY
    r = ql.YieldTermStructureHandle(ql.FlatForward(QLTODAY, -log(DF)*365/EXPIRY, dc))
    bvol = ql.BlackVolTermStructureHandle(ql.BlackConstantVol(QLTODAY, ql.NullCalendar(), vol, dc))
    process = ql.BlackScholesMertonProcess(ql.QuoteHandle(ql.SimpleQuote(F)), r, r, bvol)
    engine = ql.MCDiscreteArithmeticAPEngine(process, "pseudorandom", antitheticVariate=True,
                                             requiredSamples=180000, seed=617)
    exercise = ql.EuropeanExercise(QLTODAY+EXPIRY)
    for side, k in strikes:
        option = ql.DiscreteAveragingAsianOption(ql.Average.Arithmetic, total, past,
                    [QLTODAY+d for d in fix], ql.PlainVanillaPayoff(side, k), exercise)
        option.setPricingEngine(engine)
        yield option.NPV(), option.errorEstimate()


def scipy_two_fixings(fix, past, total, vol, side, k):
    t, end = [d/365 for d in fix]
    n = past+2
    sd = vol*sqrt(end-t)

    def integrand(z):
        f = F*exp(vol*sqrt(t)*z-0.5*vol**2*t)
        k2 = n*k-total-f
        if k2 <= 0:
            val = f-k2 if side == 1 else 0.
        else:
            d1 = log(f/k2)/sd+sd/2
            d2 = d1-sd
            val = side*(f*ndtr(side*d1)-k2*ndtr(side*d2))
        return val*exp(-z*z/2)/sqrt(2*pi)

    return DF/n*quad(integrand, -12, 12, epsabs=1e-11)[0]


def main(exe):
    strikes = [(s, k) for k in [70, 74, 78] for s in [1, -1]]
    ql_z, scipy_z, ratios = [], [], []
    for fix, past, total, vol in [
        ([20, 34, 48, 62, 75], 3, 219., .4),
        ([7, 12, 19, 27, 33], 0, 0., .28),
        ([0, 17, 39, 75], 2, 153., .67),
        ([10, 65], 3, 219., .4),
        ([10, 88], 0, 0., .85),
    ]:
        f = compare_native(exe, fix, past, total, vol, strikes)
        q = list(ql_reference(fix, past, total, vol, strikes))
        for (p, e), (ref, er) in zip(f, q):
            ql_z.append(abs(p-ref)/sqrt(e*e+er*er))
        if len(fix) == 2:
            for (s, k), (p, e) in zip(strikes, f):
                ref = scipy_two_fixings(fix, past, total, vol, s, k)
                scipy_z.append(abs(p-ref)/e)
        raw = compare_native(exe, fix, past, total, vol, strikes, control=False)
        ratios += [e0/e for (_, e0), (_, e) in zip(raw, f)]
    assert max(ql_z) < 4.5
    assert max(scipy_z) < 4.5
    print(f"{len(ql_z)} QuantLib MC premiums: worst difference {max(ql_z):.4f} combined SE")
    print(f"{len(scipy_z)} independent quadrature premiums: worst difference {max(scipy_z):.4f} native SE")
    print(f"Geometric control: {min(ratios):.2f}x–{max(ratios):.2f}x standard error reduction")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--exe", required=True)
    main(parser.parse_args().exe)
