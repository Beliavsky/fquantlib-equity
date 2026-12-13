"""QuantLib 1.44 and existing particle comparisons for deterministic SLV."""
import argparse
import csv
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile
import time

import QuantLib as ql

from check_slv_exercise_compare import SPOTS, TIMES, VOL, KNOTS, reference_engine

DAYS = [91, 182, 274, 365]
QUERIES = [(side, k, d) for d in DAYS for side, k in
           [("P", 87), ("C", 103), ("C", 117), ("P", 100)]]
BACKWARD = [320, 112, 360]
R, Q = .04, .025


def run(exe, rows):
    with tempfile.TemporaryDirectory() as folder:
        p = Path(folder) / "slv.txt"
        p.write_text("\n".join(" ".join(map(str, x)) for x in rows) + "\n", encoding="ascii")
        t = time.monotonic()
        proc = subprocess.run([exe, str(p)], capture_output=True, text=True, timeout=600)
    if proc.returncode:
        raise RuntimeError(proc.stdout[:400] + proc.stderr)
    result = list(csv.DictReader(x for x in proc.stdout.splitlines() if not x.startswith("#")))
    assert len(result) == len(QUERIES) and all(x["status"] == "0" for x in result), result
    return proc.stdout, result, time.monotonic() - t


def fdm(exe, rho, steps, nx, nv, case="smile"):
    times = sorted({i / steps for i in range(steps+1)} | {d / 365 for d in DAYS})
    p = [.04, 1.7, .045, .35, rho] if case == "smile" else [.09, 1.25, .04, .50, rho]
    if case == "deterministic":
        p[3] = 0.
    local_vol = VOL if case == "smile" else [[.20]*5]*3
    stdout, result, wall = run(exe, [
        [3, 5, len(QUERIES), len(times), nx, nv, 2, *BACKWARD],
        [100, R, Q, 1.55, 1e-8, 1.5, 1e-5, *p], TIMES, SPOTS, *local_vol, times,
        *((s, k, d/365) for s, k, d in QUERIES)])
    diag = [list(map(float, x.split()[2:])) for x in stdout.splitlines() if x.startswith("# density ")]
    assert len(diag) == len(times)
    v0, kappa, theta, sigma, _ = p
    moment_errors = []
    for t, raw, neg, mean_s, mean_v, second_v, laplace, edge in diag:
        decay = math.exp(-kappa*t)
        expected_v = theta+(v0-theta)*decay
        c = sigma**2*(1-decay)/(2*kappa)
        expected_second = expected_v**2 + c*(theta*(1-decay)+2*v0*decay)
        expected_laplace = ((1+10*c)**(-2*kappa*theta/sigma**2)*math.exp(-10*v0*decay/(1+10*c))
                            if sigma else math.exp(-10*expected_v))
        moment_errors.append((abs(raw-1), neg, abs(mean_s/(100*math.exp((R-Q)*t))-1),
                              abs(mean_v-expected_v), abs(second_v-expected_second),
                              abs(laplace-expected_laplace), edge))
    names = ["raw_mass_error", "negative_mass", "stock_forward_relative_error", "mean_variance_error",
             "second_variance_error", "laplace10_error", "variance_edge_mass"]
    mx = dict(zip(names, map(max, zip(*moment_errors)), strict=True))
    assert mx["raw_mass_error"] < 1e-7 and mx["stock_forward_relative_error"] < 1e-5, mx
    assert mx["mean_variance_error"] < 3e-4 and mx["laplace10_error"] < .004, mx
    assert mx["second_variance_error"] < .0004 and mx["negative_mass"] < .005, mx
    return dict(prices=[float(x["price"]) for x in result],
                forward_prices=[float(x["forward_density_price"]) for x in result],
                elapsed_seconds=wall, grid=[steps,nx,nv], diagnostics=mx,
                clipped_nodes=int(re.search(r"clipped_nodes=(\d+)",stdout)[1]))


def particles(exe, rho):
    stdout, result, wall = run(exe, [
        [3, 5, len(KNOTS), len(QUERIES), 120, 65536, 64, 71, 0, *BACKWARD],
        [100, 1, R, Q, .04, 1.7, .045, .35, rho], TIMES, SPOTS, *VOL, KNOTS,
        *((s, k, d/365) for s, k, d in QUERIES)])
    return dict(prices=[float(x["price"]) for x in result], elapsed_seconds=wall,
                stock_forward_relative_error=float(re.search(r"max_forward_relative_error=\s*(\S+)",stdout)[1]))


def prices(d, engine):
    result = []
    for side, k, days in QUERIES:
        opt = ql.VanillaOption(ql.PlainVanillaPayoff(ql.Option.Call if side == "C" else ql.Option.Put, k),
                               ql.EuropeanExercise(d+days))
        opt.setPricingEngine(engine)
        result.append(opt.NPV())
    return result


def ql_slv(rho):
    d = ql.Date(15, 1, 2026)
    ql.Settings.instance().evaluationDate = d
    dc = ql.Actual365Fixed()
    rf = ql.YieldTermStructureHandle(ql.FlatForward(d, R, dc))
    div = ql.YieldTermStructureHandle(ql.FlatForward(d, Q, dc))
    s = ql.QuoteHandle(ql.SimpleQuote(100.))
    spots = [1., *SPOTS, 1000.]
    mat = ql.Matrix(len(spots), len(TIMES))
    for i, row in enumerate(VOL):
        for j, value in enumerate([row[0], *row, row[-1]]):
            mat[j][i] = value
    lv = ql.FixedLocalVolSurface(d, TIMES, spots, mat, dc)
    lv.enableExtrapolation()
    model = ql.HestonModel(ql.HestonProcess(rf, div, s, .04, 1.7, .045, .35, rho))
    params = ql.HestonSLVFokkerPlanckFdmParams(
        151, 181, 365, 100, 2., 1, 2, .1, 1e-5, 10000, 1e-6, 1e-6, 1e-8, 1., .1, .9, 1e-5,
        ql.FdmHestonGreensFct.Gaussian, ql.FdmSquareRootFwdOp.Log, ql.FdmSchemeDesc.ModifiedCraigSneyd())
    # v1.44 appends mandatory dates to the separately stored leverage times.
    # Supplying intermediate dates in this setup raised "dates must be sorted unique!".
    calibrated = ql.HestonSLVFDMModel(lv, model, d+365, params)
    leverage = calibrated.leverageFunction()
    # Keep handles alive; order in the C++ engine is time, spot, variance.
    engine = ql.FdHestonVanillaEngine(model, BACKWARD[2], BACKWARD[0], BACKWARD[1], 2,
                                      ql.FdmSchemeDesc.ModifiedCraigSneyd(), leverage)
    return prices(d, engine)


def bs():
    cdf = lambda x: .5*math.erfc(-x/math.sqrt(2))
    result = []
    for side,k,d in QUERIES:
        t=d/365
        d1=(math.log(100/k)+(R-Q+.02)*t)/(.20*math.sqrt(t))
        d2=d1-.20*math.sqrt(t)
        s=1 if side=="C" else -1
        result.append(s*(100*math.exp(-Q*t)*cdf(s*d1)-k*math.exp(-R*t)*cdf(s*d2)))
    return result


def add_errors(rec, reference):
    rec["max_backward_error"] = max(abs(a-b) for a,b in zip(rec["prices"],reference,strict=True))
    if "forward_prices" in rec:
        rec["max_forward_error"] = max(abs(a-b) for a,b in zip(rec["forward_prices"],reference,strict=True))
    return rec


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("fdm",type=lambda s:str(Path(s).resolve()))
    ap.add_argument("particles",type=lambda s:str(Path(s).resolve()))
    args=ap.parse_args()
    assert ql.__version__ == "1.44", ql.__version__
    ref = prices(*reference_engine(R,Q))
    out = dict(quantlib_version=ql.__version__, queries=QUERIES, rates=[R,Q], backward_grid=BACKWARD,
               local_vol_reference=ref)
    for rho in [-.6, .5]:
        print("Calibrating rho",rho,flush=True)
        a=add_errors(fdm(args.fdm,rho,120,161,161),ref)
        b=add_errors(fdm(args.fdm,rho,200,241,201),ref)
        print("Native coarse/fine",a["max_backward_error"],b["max_backward_error"],flush=True)
        pa=add_errors(particles(args.particles,rho),ref)
        print("Particles",pa["max_backward_error"],flush=True)
        q=add_errors({"prices":ql_slv(rho)},ref)
        print("QuantLib SLV",q["max_backward_error"],flush=True)
        assert max(a["max_backward_error"], b["max_backward_error"], q["max_backward_error"])<.04
        assert b["max_forward_error"]<.02
        out[str(rho)]=dict(coarse=a,refined=b,particles=pa,quantlib_slv=q)
    for case in ["flat","deterministic"]:
        print("Calibrating",case,flush=True)
        z=add_errors(fdm(args.fdm,0.,120,161,121,case),bs())
        assert z["max_backward_error"]<.018
        out[case]=z
    print(json.dumps(out,indent=2))


if __name__=="__main__":
    main()
