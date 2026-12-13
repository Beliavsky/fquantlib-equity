"""Verify the variance benchmark against the unchanged exercise benchmark."""
import argparse
import csv
import math
from pathlib import Path


def read_csv(path):
    # Accept FPM progress lines preceding the CSV on a first build.
    lines=path.read_text().splitlines()
    begin=next(i for i,line in enumerate(lines) if line.startswith("id,"))
    return list(csv.DictReader(lines[begin:]))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("daily_csv",type=Path)
    parser.add_argument("variance_csv",type=Path)
    args=parser.parse_args()
    daily=read_csv(args.daily_csv)
    report=read_csv(args.variance_csv)
    control={r["id"]:r for r in report if r["closed_weight"]=="1.00"}
    assert len(report)==60 and len(daily)==len(control)==12
    for r in daily:
        c=control[r["id"]]
        for k,value in r.items():
            if k=="id":
                continue
            assert math.isclose(float(c[k]),float(value),rel_tol=1e-8,abs_tol=1e-11), (r["id"],k)
    for r in report:
        gap=float(r["gap"])
        assert gap>=-1e-10
        assert abs(float(r["american"])-float(r["bermudan"])-gap)<2e-8
        assert math.isclose(float(r["gap_fraction_of_spread"]),gap/float(r["scenario_spread"]),abs_tol=1e-8)
        fraction=float(r["variance_fraction"])
        if r["convention"]=="same_total_var":
            assert abs(fraction-1)<1e-9
        else:
            assert float(r["closed_weight"])<=fraction<=1
    assert max(float(r["gap_grid_shift"]) for r in report)<4e-5
    print("Verified 60 scenarios: unit-weight control, normalization, ordering and grid sensitivity.")


if __name__=="__main__":
    main()
