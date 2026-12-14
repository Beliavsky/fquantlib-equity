"""Accuracy check of heston_cos_strip against QuantLib's C++ AnalyticHestonEngine.

For QuantLib built from C++ source without Python bindings. Build the oracle with
    g++ -O2 -std=c++17 -I$QL -I$QL/build -I$BOOST tools/heston_analytic_oracle.cpp \
        $QL/build/ql/libQuantLib.a -o heston_analytic_oracle
then run
    python tools/check_heston_cos_cpp.py OLD_HESTON_COS_STRIP NEW_HESTON_COS_STRIP ORACLE
OLD and NEW may be the same executable. Scenarios match tools/check_heston_cos.py.
"""
import math, re, subprocess, sys
old, new, oracle = sys.argv[1:4]
SPOT, RATE, YIELD = 100., .04, .02
BASE = (.04, 1.5, .04, .35, -.65); BENIGN = (.04, 2., .05, .20, -.25); STEEP = (.06, .7, .05, .80, -.80)
def native(exe, method, expiry, model, options):
    header = [SPOT, expiry/365, RATE, YIELD, *model, 1e-9, len(options), 1]
    data = " ".join(map(str, header)) + "\n" + "".join(f"{s} {k}\n" for s, k in options)
    p = subprocess.run([exe, method], input=data, capture_output=True, text=True, timeout=600, check=True)
    line, *rows = p.stdout.splitlines()
    m = re.fullmatch(r"# method=\w+,cpu_seconds=\s*(\S+),evaluations=(\d+),fallbacks=(\d+)", line)
    hdr = rows[0].split(","); i = hdr.index("price"); st = hdr.index("status")
    assert all(int(r.split(",")[st]) == 0 for r in rows[1:])
    return [float(r.split(",")[i]) for r in rows[1:]], int(m[3])
print("scenario,options,old_fb,new_fb,old_err,new_err,fourier_err,quantlib_cos_err,new_within_tol")
for name, expiry, model, strikes in (
    ("typical_one_year", 365, BASE, range(70, 131)), ("otm_one_year", 365, BASE, range(70, 131)),
    ("benign_quarter", 91, BENIGN, range(70, 131)), ("typical_one_week", 7, BASE, range(90, 111)),
    ("typical_three_years", 1095, BASE, range(65, 146)), ("steep_long", 730, STEEP, range(65, 146)),
    ("one_day_far_wings", 1, STEEP, [50, 70, 90, 97, 100, 103, 110, 130, 180])):
    fwd = SPOT*math.exp((RATE-YIELD)*expiry/365); df = math.exp(-RATE*expiry/365)
    opts = [(-1 if k < fwd else 1, k) for k in strikes] if name.startswith("otm_") else [(s, k) for k in strikes for s in (-1, 1)]
    data = " ".join(map(str, [SPOT, expiry, RATE, YIELD, *model, len(opts)])) + "\n" + "".join(f"{s} {k}\n" for s, k in opts)
    ref = [tuple(map(float, l.split())) for l in subprocess.run([oracle], input=data, capture_output=True, text=True, check=True).stdout.split("\n") if l]
    o, ofb = native(old, "cos", expiry, model, opts); n, nfb = native(new, "cos", expiry, model, opts)
    f, _ = native(new, "fourier", expiry, model, opts)
    err = lambda v: max(abs(a - b[0]) for a, b in zip(v, ref))
    ok = all(abs(x - a[0]) < 1e-9*df*max(fwd, k) + 2e-9 for x, a, (_, k) in zip(n, ref, opts))
    print(f"{name},{len(opts)},{ofb},{nfb},{err(o):.2e},{err(n):.2e},{err(f):.2e},{max(abs(a-c) for a, c in ref):.2e},{ok}")
