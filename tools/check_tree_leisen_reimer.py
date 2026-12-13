"""Check the LR port against QuantLib and compare CRR and LR at matched price tolerances."""
import argparse
import csv
from dataclasses import asdict, dataclass
from io import StringIO
import json
from pathlib import Path
from statistics import median
import subprocess

import QuantLib as ql

STEPS = (9, 17, 25, 33, 49, 65, 97, 129, 193, 257, 385, 513, 769, 1025, 1537)


@dataclass(frozen=True)
class Contract:
    side: int
    american: bool
    days: int
    r: float
    q: float
    vol: float
    k: float
    s: float = 100.


def native(exe, jobs):
    lines = [str(len(jobs))]
    for c, method, n in jobs:
        lines.append(f"{c.side} {method} {int(c.american)} {n} {c.s} {c.k} "
                     f"{c.days/365:.17g} {c.r} {c.q} {c.vol}")
    s = subprocess.check_output([exe], input="\n".join(lines) + "\n", text=True)
    out = list(csv.DictReader(StringIO(s)))
    assert len(out) == len(jobs) and all(int(row["status"]) == 0 for row in out), s[:800]
    return [(float(row["price"]), int(row["steps"])) for row in out]


def instrument(c, today):
    dc = ql.Actual365Fixed()
    quote = ql.QuoteHandle(ql.SimpleQuote(c.s))
    rf = ql.YieldTermStructureHandle(ql.FlatForward(today, c.r, dc))
    div = ql.YieldTermStructureHandle(ql.FlatForward(today, c.q, dc))
    vol = ql.BlackVolTermStructureHandle(ql.BlackConstantVol(today, ql.NullCalendar(), c.vol, dc))
    process = ql.BlackScholesMertonProcess(quote, div, rf, vol)
    ex = ql.AmericanExercise(today, today + c.days) if c.american else ql.EuropeanExercise(today + c.days)
    side = ql.Option.Call if c.side == 1 else ql.Option.Put
    opt = ql.VanillaOption(ql.PlainVanillaPayoff(side, c.k), ex)
    return opt, process


def first_sustained(prices, ref, uncertainty, tolerance):
    """First tested step count meeting tolerance at that and all later tested grids."""
    accepted = None
    for (price, n) in reversed(prices):
        if abs(price-ref) + uncertainty > tolerance:
            break
        accepted = n
    return accepted


def cli_summary(rows, tolerance):
    out = {}
    for exercise, pred in {
        "european": lambda c: not c["american"],
        "american_put": lambda c: c["american"] and c["side"] == -1,
        "american_call": lambda c: c["american"] and c["side"] == 1,
    }.items():
        data = [row["matched_tolerance"][str(tolerance)] for row in rows if pred(row["case"])]
        both = [d for d in data if d["crr"] is not None and d["lr"] is not None]
        out[exercise] = {
            "cases": len(data),
            "converged_crr": sum(d["crr"] is not None for d in data),
            "converged_lr": sum(d["lr"] is not None for d in data),
            "paired_cases": len(both),
            "paired_median_steps_crr": median(d["crr"] for d in both) if both else None,
            "paired_median_steps_lr": median(d["lr"] for d in both) if both else None,
            "lr_fewer": sum(d["lr"] < d["crr"] for d in both),
            "crr_fewer": sum(d["crr"] < d["lr"] for d in both),
        }
    return out


def run(exe):
    cases = [
        Contract(side, american, days, r, q, vol, k)
        for american in (False, True)
        for side in (-1, 1)
        for days in (30, 365, 730)
        for r, q, vol in ((.04, 0., .20), (.06, .02, .35), (.03, .07, .25))
        for k in (80., 95., 100., 110.)
    ]
    jobs = [(c, method, n) for c in cases for method in (1, 3) for n in STEPS]
    vals = native(exe, jobs)
    today = ql.Date(2, 1, 2025)
    ql.Settings.instance().evaluationDate = today
    rows = []
    max_ql = 0.
    for c, base in zip(cases, range(0, len(vals), 2*len(STEPS)), strict=True):
        opt, process = instrument(c, today)

        def price(engine):
            opt.setPricingEngine(engine)
            return opt.NPV()

        if c.american:
            low = price(ql.FdBlackScholesVanillaEngine(process, 1000, 1400, 2))
            ref = price(ql.FdBlackScholesVanillaEngine(process, 2000, 2400, 2))
            uncertainty = abs(ref-low)
            if uncertainty > .0002:
                low = price(ql.FdBlackScholesVanillaEngine(process, 6000, 2600, 2))
                ref = price(ql.FdBlackScholesVanillaEngine(process, 12000, 3200, 2))
                uncertainty = abs(ref-low)
        else:
            ref = price(ql.AnalyticEuropeanEngine(process))
            uncertainty = 0.
        crr = vals[base:base+len(STEPS)]
        lr = vals[base+len(STEPS):base+2*len(STEPS)]
        qlp = {}
        for n in (17, 65, 257):
            p = price(ql.BinomialVanillaEngine(process, "lr", n))
            qlp[n] = p
            max_ql = max(max_ql, abs(p-lr[STEPS.index(n)][0]))
        matched = {str(tol): {"crr": first_sustained(crr, ref, uncertainty, tol),
                              "lr": first_sustained(lr, ref, uncertainty, tol)}
                   for tol in (.01, .001)}
        rows.append(dict(case=asdict(c), ref=ref, ref_gap=uncertainty, native_crr=crr,
                         native_lr=lr, quantlib_lr=qlp, matched_tolerance=matched))

    assert max_ql < 2.e-8, max_ql
    max_fd_gap = max(row["ref_gap"] for row in rows)
    assert max_fd_gap < .0004, max_fd_gap
    even = native(exe, [(c, 3, n) for c in cases[:16] for n in (32, 33)])
    assert all(a == b and a[1] == 33 for a, b in zip(even[::2], even[1::2], strict=True))
    return dict(steps=STEPS, max_quantlib_error=max_ql, same_lattice_checks=3*len(rows),
                max_fd_grid_gap=max_fd_gap, summary={str(tol): cli_summary(rows, tol)
                                                   for tol in (.01, .001)}, rows=rows)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("exe", type=Path)
    p.add_argument("--output", type=Path)
    args = p.parse_args()
    if ql.__version__ != "1.44":
        raise SystemExit("Expected QuantLib 1.44")
    report = run(str(args.exe.resolve(strict=True)))
    print("Same-lattice count", report["same_lattice_checks"], "max error", report["max_quantlib_error"])
    print("Maximum American reference refinement gap", report["max_fd_grid_gap"])
    print(json.dumps(report["summary"], indent=2))
    if args.output:
        args.output.write_text(json.dumps(report, allow_nan=False, indent=2) + "\n")


if __name__ == "__main__":
    main()
