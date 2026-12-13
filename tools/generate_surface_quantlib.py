"""Generate the independent strike-coordinate surface fixtures (QuantLib 1.41)."""
import csv
from itertools import product
from pathlib import Path

import QuantLib as ql

assert ql.__version__ == "1.41"
today = ql.Date(4, 1, 2024)
strikes = [75.0, 95.0, 105.0, 140.0]
times = [0.2, 0.6, 1.4]
vols = [[0.32, 0.29, 0.27], [0.225, 0.23, 0.24],
        [0.20, 0.22, 0.235], [0.24, 0.25, 0.26]]
matrix = ql.Matrix(len(strikes), len(times))
for i, row in enumerate(vols):
    for j, vol in enumerate(row):
        matrix[i][j] = vol
static = ql.BlackVarianceSurface.ConstantExtrapolation
surface = ql.BlackVarianceSurface(today, ql.NullCalendar(),
                                  [today+round(t*365) for t in times],
                                  strikes, matrix, ql.Actual365Fixed(), static, static)
path = Path(__file__).resolve().parents[1] / "fixtures" / "surface_quantlib_1_41.csv"
with path.open("w", newline="") as f:
    writer = csv.writer(f, lineterminator="\n")
    writer.writerow(["years", "strike", "total_variance", "iv_or_limit"])
    for t, k in product([0., .04, .2, .4, .6, 1., 1.4, 2.2],
                        [60., 75., 85., 95., 100., 105., 123., 140., 155.]):
        variance = surface.blackVariance(t, k, True)
        # At zero report the t -> 0+ limit of volatility.
        vol = surface.blackVol(t if t > 0 else times[0], k, True)
        writer.writerow([t, k, variance, vol])
