"""QuantLib 1.41 accuracy oracle and paired Fortran CPU-time benchmark."""
import csv
import math
import re
import statistics
import subprocess
import sys
from pathlib import Path

import QuantLib as ql

SPOT, RATE, YIELD = 100., .04, .02
BASE = (.04, 1.5, .04, .35, -.65)
BENIGN = (.04, 2., .05, .20, -.25)
STEEP = (.06, .7, .05, .80, -.80)


def native(exe, method, expiry, model, options, repeats, tol=1e-9):
    header = [SPOT, expiry / 365, RATE, YIELD, *model, tol, len(options), repeats]
    data = " ".join(map(str, header)) + "\n" + "".join(f"{side} {k}\n" for side, k in options)
    p = subprocess.run([exe, method], input=data, capture_output=True, text=True, timeout=180, check=True)
    line, *rows = p.stdout.splitlines()
    match = re.fullmatch(r"# method=\w+,cpu_seconds=\s*(\S+),evaluations=(\d+),fallbacks=(\d+)", line)
    if not match:
        raise AssertionError(line)
    records = list(csv.DictReader(rows))
    assert len(records) == len(options)
    assert all(int(row["status"]) == 0 for row in records), [r for r in records if int(r["status"]) != 0]
    return [float(r["price"]) for r in records], float(match[1]), int(match[2]), int(match[3])


def oracles(expiry, params, options):
    date = ql.Date(15, 1, 2026)
    ql.Settings.instance().evaluationDate = date
    dc = ql.Actual365Fixed()
    r = ql.YieldTermStructureHandle(ql.FlatForward(date, RATE, dc))
    q = ql.YieldTermStructureHandle(ql.FlatForward(date, YIELD, dc))
    s = ql.QuoteHandle(ql.SimpleQuote(SPOT))
    p = ql.HestonProcess(r, q, s, *params)
    model = ql.HestonModel(p)
    exact = ql.AnalyticHestonEngine(model, 1e-11, 100000)
    cos = ql.COSHestonEngine(model, 16., 200)
    out = []
    for side, k in options:
        opt = ql.VanillaOption(ql.PlainVanillaPayoff(side, k), ql.EuropeanExercise(date + expiry))
        opt.setPricingEngine(exact)
        v = opt.NPV()
        opt.setPricingEngine(cos)
        out.append((v, opt.NPV()))
    return out


def main():
    if len(sys.argv) not in (2, 3):
        raise SystemExit("usage: python check_heston_cos.py HESTON_COS_STRIP [repeats_per_trial]")
    if ql.__version__ != '1.41':
        raise SystemExit("Use QuantLib 1.41.")
    exe = str(Path(sys.argv[1]).resolve())
    repeats = int(sys.argv[2]) if len(sys.argv) == 3 else 250
    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow(("scenario", "days", "options", "repeats", "cos_fallbacks", "fourier_fallbacks",
                "cos_eval", "fourier_eval", "cos_max_error", "fourier_max_error",
                "quantlib_cos_max_error", "cos_us", "fourier_us", "fourier_over_cos"))
    for name, expiry, model, strikes in (
        ("typical_one_year", 365, BASE, range(70, 131)),
        ("otm_one_year", 365, BASE, range(70, 131)),
        ("benign_quarter", 91, BENIGN, range(70, 131)),
        ("typical_one_week", 7, BASE, range(90, 111)),
        ("typical_three_years", 1095, BASE, range(65, 146)),
        ("steep_long", 730, STEEP, range(65, 146)),
        ("one_day_far_wings", 1, STEEP, [50, 70, 90, 97, 100, 103, 110, 130, 180]),
    ):
        fwd = SPOT * math.exp((RATE - YIELD) * expiry / 365)
        if name.startswith("otm_"):
            options = [(-1 if k < fwd else 1, k) for k in strikes]
        else:
            options = [(side, k) for k in strikes for side in (-1, 1)]
        ref = oracles(expiry, model, options)
        nrep = min(repeats, 5) if name in ("steep_long", "one_day_far_wings") else repeats
        runs = {m: [] for m in ("cos", "fourier")}
        for i in range(3):
            for m in (("cos", "fourier") if i % 2 == 0 else ("fourier", "cos")):
                runs[m].append(native(exe, m, expiry, model, options, nrep))
        maxerr = {}
        med = {}
        for m, observed in runs.items():
            maxerr[m] = max(abs(x - a[0]) for v, _, _, _ in observed for x, a in zip(v, ref, strict=True))
            med[m] = statistics.median(t for _, t, _, _ in observed) * 1e6 / nrep
            df = math.exp(-RATE * expiry / 365)
            assert all(abs(x - a[0]) < 1e-9 * df * max(fwd, k) + 2e-9
                       for v, _, _, _ in observed for x, a, (_, k) in zip(v, ref, options, strict=True)), (
                           name, m, maxerr[m])
        floats = (maxerr["cos"], maxerr["fourier"], max(abs(v-qcos) for v,qcos in ref),
                  med["cos"], med["fourier"], med["fourier"]/med["cos"])
        w.writerow((name, expiry, len(ref), nrep, runs["cos"][0][3], runs["fourier"][0][3], runs["cos"][0][2],
                    runs["fourier"][0][2], *(f"{x:.8g}" for x in floats)))
        sys.stdout.flush()


if __name__ == "__main__":
    main()
