"""Check the mixed-strip CLI against QuantLib references and row handling."""
import csv
import io
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def main():
    with open("fixtures/qdfp_mixed_strips_quantlib_141.csv", newline="") as source:
        rows = [r for r in csv.DictReader(source) if r["market"] == "2"]
    assert len(rows) == 44
    # Trip the CLI's buffer growth, retain duplicates and preserve row order.
    rows = rows + rows[::-1]
    shared = [rows[0][field] for field in ("spot","years","rate","dividend_yield","vol")]
    with TemporaryDirectory() as folder:
        path = Path(folder)/"unsorted options.csv"
        with path.open("w", newline="") as stream:
            w = csv.writer(stream)
            w.writerow(["id","side","strike"])
            for i,r in enumerate(rows):
                w.writerow([i, "C" if r["side"]=="1" else "P", r["strike"]])
            w.writerow(["bad_side","X",100])
            w.writerow(["bad_strike","C","xxx"])
            w.writerow(["negative_strike","P",-5])
        cmd = ["fpm","run","american_qdfp_strip",*sys.argv[1:],"--",*shared,str(path)]
        lines = subprocess.check_output(cmd, text=True).splitlines()
    begin=lines.index("id,status,price,branch,exercise_boundary")
    prices=list(csv.DictReader(io.StringIO("\n".join(lines[begin:]))))
    assert len(prices)==len(rows)+3
    max_error=0.
    for i,(given,ref) in enumerate(zip(prices,rows)):
        assert given["status"]=="ok" and given["id"]==str(i)
        intrinsic=max(0.,int(ref["side"])*(float(ref["spot"])-float(ref["strike"])))
        max_error=max(max_error,abs(float(given["price"])-max(intrinsic,float(ref["qdfp_accurate"]))))
    assert max_error<2e-7
    assert [(r["status"],r["price"]) for r in prices[-3:]]==[("invalid","")]*3
    print(f"{len(rows)} CLI prices match QuantLib; invalid rows isolated; max difference {max_error:.3g}.")


if __name__ == "__main__":
    main()
