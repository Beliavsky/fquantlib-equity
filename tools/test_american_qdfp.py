"""Exercise the price-only CLI with the committed QuantLib reference cases."""
import csv
import io
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def main():
    rows = []
    for name in ("american_qdfp_quantlib_141.csv", "american_qdfp_boundary_quantlib_141.csv"):
        with open(Path("fixtures") / name, newline="") as source:
            rows.extend(csv.DictReader(source))
    inputs = "spot strike years rate dividend_yield vol".split()
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / "chain.csv"
        with path.open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["id", "side", *inputs])
            for i, row in enumerate(rows):
                writer.writerow([i, "C" if row["side"] == "1" else "P", *(row[k] for k in inputs)])
            writer.writerow(["negative_rate", "C", 100, 100, 1, -.01, .02, .2])
            writer.writerow(["bad_side", "X", 100, 100, 1, .03, .02, .2])
        cmd = ["fpm", "run", "american_qdfp", *sys.argv[1:], "--", str(path)]
        lines = subprocess.check_output(cmd, text=True).splitlines()
        header = lines.index("id,status,price,branch,exercise_boundary")
        got = list(csv.DictReader(io.StringIO("\n".join(lines[header:]))))
    assert len(got) == len(rows) + 2
    error = []
    for i, (actual, ref) in enumerate(zip(got, rows)):
        assert actual["id"] == str(i) and actual["status"] == "ok", actual
        intrinsic = max(0., int(ref["side"]) * (float(ref["spot"]) - float(ref["strike"])))
        expected = max(intrinsic, float(ref["qdfp_accurate"]))
        error.append(abs(float(actual["price"]) - expected))
    assert max(error) < 2e-7, max(error)
    assert (got[-2]["status"], got[-2]["price"]) == ("unsupported_input_domain", "")
    assert (got[-1]["status"], got[-1]["price"]) == ("invalid", "")
    print(f"{len(rows)} CLI prices match the exercise-floored QuantLib reference; max difference {max(error):.3g}.")


if __name__ == "__main__":
    main()
