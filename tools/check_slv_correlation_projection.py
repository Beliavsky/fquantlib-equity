"""Check European fit at exercise dates and verify the first-step leverage tilt."""
import csv
from concurrent.futures import ThreadPoolExecutor
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import QuantLib as ql

from check_slv_exercise_compare import DATES, KNOTS, SPOTS, TIMES, VOL, reference_engine
from check_slv_correlation import CORRELATIONS


def calibrate(exe, header, params, times, spots, vols, knots, contracts):
    rows = [header, params, times, spots, *vols, knots, *contracts]
    with tempfile.TemporaryDirectory() as tmp:
        inp = Path(tmp) / "projection.txt"
        inp.write_text("\n".join(" ".join(map(str, row)) for row in rows) + "\n",
                       encoding="ascii")
        p = subprocess.run([exe, str(inp)], capture_output=True, text=True, timeout=180)
    if p.returncode:
        raise RuntimeError(p.stderr + p.stdout[:400])
    assert p.stdout.startswith("# projection_status=0"), p.stdout[:300]
    lines = p.stdout.splitlines()
    shares = list(csv.DictReader(line for line in lines if not line.startswith("#")))
    assert len(shares) == len(contracts) and all(int(row["status"]) == 0 for row in shares)
    leverage = [[float(x) for x in line.split()[2:]] for line in lines if line.startswith("# leverage ")]
    return [float(row["price"]) for row in shares], leverage


def check_tilt(exe):
    # In the leading Gaussian approximation under a flat target, conditional
    # variance at standardized spot shock z is v0 + rho*eta*sqrt(v0*dt)*z.
    # QE is not Gaussian; check direction and scale, not exact equality.
    w = csv.writer(sys.stdout, lineterminator="\n")
    print("# flat-target first-step tilt; differences refer to high minus low spot")
    w.writerow(("dt", "rho", "qe_variance_diff", "gaussian_variance_diff"))
    for dt in (1/365, 1/1460):
        z = (-1.0, 0.0, 1.0)
        knots = [100 * math.exp(.25*math.sqrt(dt)*v - .5*.25**2*dt) for v in z]
        for rho in (-.6, 0., .6):
            _, points = calibrate(exe, [2,2,3,0,1,131072,64,71,0,16,16,16],
                                  [100,dt,0,0,.04,1.7,.04,.5,rho], [0,dt],
                                  [50,160], [[.25,.25],[.25,.25]], knots, [])
            assert len(points) == 2 and math.isclose(points[1][0], dt)
            assert len(points[1]) == 4 and min(points[1][1:]) > 0
            low, _, high = points[1][1:]
            actual = (.25/high)**2 - (.25/low)**2
            expected = rho*.5*math.sqrt(.04*dt)*(z[-1]-z[0])
            if rho == 0:
                assert abs(actual) < .0006, (dt,rho,actual)
            else:
                assert .65 < actual/expected < 1.35, (dt,rho,actual,expected)
            w.writerow((dt,rho,f"{actual:.8f}",f"{expected:.8f}"))


def check_dates(exe):
    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow(("panel","side","strike","expiry_days","rho","ref_euro","slv_euro","error"))
    for panel, r, q, side in (("put_carry",.08,.02,"P"), ("call_carry",.02,.08,"C")):
        d, engine = reference_engine(r,q)
        quotes = []
        for days in DATES:
            for k in (93,100,107):
                payoff = ql.PlainVanillaPayoff(ql.Option.Put if side == "P" else ql.Option.Call,k)
                option = ql.VanillaOption(payoff, ql.EuropeanExercise(d+days))
                option.setPricingEngine(engine)
                quotes.append((days,k,option.NPV()))
        contracts = [(side,k,days/365) for days,k,_ in quotes]

        def get_prices(rho):
            return calibrate(exe, [3,5,len(KNOTS),len(contracts),120,65536,64,71,0,480,144,480],
                             [100,1,r,q,.04,1.7,.045,.35,rho], TIMES, SPOTS, VOL, KNOTS, contracts)[0]

        with ThreadPoolExecutor(max_workers=3) as pool:
            for rho, prices in zip(CORRELATIONS, pool.map(get_prices, CORRELATIONS), strict=True):
                for (days,k,e), v in zip(quotes,prices,strict=True):
                    assert abs(v-e) < .045, (panel,rho,days,k,v-e)
                    w.writerow((panel,side,k,days,rho,*(f"{x:.7f}" for x in (e,v,v-e))))
        sys.stdout.flush()


def main():
    if len(sys.argv) != 3 or sys.argv[1] not in ("dates", "tilt"):
        raise SystemExit("usage: python check_slv_correlation_projection.py {dates|tilt} HESTON_SLV_CALIBRATE")
    if ql.__version__ != "1.41":
        raise SystemExit("This benchmark uses QuantLib 1.41.")
    exe = str(Path(sys.argv[2]).resolve())
    {"dates": check_dates, "tilt": check_tilt}[sys.argv[1]](exe)


if __name__ == "__main__":
    main()
