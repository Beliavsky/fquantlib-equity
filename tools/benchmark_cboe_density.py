"""Independent Cboe SPXW replay of the fixed-holdout density experiment."""
import argparse
from collections import defaultdict
import csv
from datetime import date
from hashlib import sha256
import io
import json
from math import isfinite,log
from pathlib import Path
from zipfile import ZipFile

from benchmark_spx_density import experiment_panels
from benchmark_spx_holdout import Pair

DAY = "2023-08-25"
# Official U.S. Treasury par curve for 2023-08-25: 1m, 3m, 1y, 2y, 5y, 10y, 30y.
RATES = (5.56,5.61,5.44,5.03,4.44,4.25,4.30)
SHA256 = "981be1aafe6970e798d5be42f049e6c5b6e507f01cb1509ab513e9bc2e08da24"
MEMBER = "UnderlyingOptionsEODCalcs_2023-08-25_cgi_or_historical.csv"


def read_cboe_pool(archive,snapshot):
    day = date.fromisoformat(DAY)
    spots,sided,duplicates = set(),defaultdict(dict),set()
    with archive.open(MEMBER) as member:
        for r in csv.DictReader(io.TextIOWrapper(member,encoding="utf-8-sig")):
            if r["underlying_symbol"] != "^SPX" or r["root"] != "SPXW":
                continue
            if r["quote_date"] != DAY:
                raise ValueError("unexpected quote date")
            b,a = (float(r[f"underlying_{leg}_{snapshot}"] or 0) for leg in ("bid","ask"))
            if 0 < b <= a and isfinite(a):
                spots.add((b+a)/2)
            expiry = r["expiration"]
            if not 10 <= (date.fromisoformat(expiry)-day).days <= 220:
                continue
            k,b,a = (float(r[name] or 0) for name in ("strike",f"bid_{snapshot}",f"ask_{snapshot}"))
            if not all(map(isfinite,(k,b,a))) or not (k>0 and 0<b<=a):
                continue
            key = expiry,k
            leg = r["option_type"]
            if leg in sided[key]:
                duplicates.add(key)
            sided[key][leg] = b,a
    if len(spots) != 1:
        raise ValueError("missing or inconsistent SPX underlying quote")
    (spot,) = spots
    pool = defaultdict(list)
    for (e,k),legs in sorted(sided.items()):
        if (e,k) in duplicates or set(legs) != {"C","P"} or abs(log(k/spot)) > .12:
            continue
        cb,ca = legs["C"]
        pb,pa = legs["P"]
        b,a = (pb,pa) if k < spot else (cb,ca)
        if a-b <= .5*((b+a)/2):
            pool[e].append(Pair(e,k,cb,ca,pb,pa))
    return spot,pool


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive",type=Path,help="Original Cboe DataShop sample 217 ZIP")
    parser.add_argument("--exe",type=Path,required=True)
    parser.add_argument("--holdout-offset",type=int,choices=(1,2,3,4),default=4)
    parser.add_argument("--output",type=Path)
    args = parser.parse_args()
    if sha256(args.archive.read_bytes()).hexdigest() != SHA256:
        raise ValueError("unexpected Cboe sample ZIP checksum")
    exe = args.exe.resolve(strict=True)
    results = {}
    with ZipFile(args.archive) as archive:
        for snap in ("1545","eod"):
            spot,pool = read_cboe_pool(archive,snap)
            source = f"Cboe DataShop sample 217, SPXW {DAY} {snap} ET"
            results[snap] = experiment_panels(exe,[(DAY,spot,pool,RATES)],args.holdout_offset,source)
    report = json.dumps(results,indent=2)+"\n"
    if args.output:
        args.output.write_text(report)
    else:
        print(report,end="")


if __name__ == "__main__":
    main()
