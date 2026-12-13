"""Test the packaged VG fit entry point and expiry holdout isolation."""
import csv
import io
from pathlib import Path
import subprocess
import sys
import tempfile

root=Path(__file__).resolve().parents[1]
exe=Path(sys.argv[1]).resolve()


def run(path):
    p=subprocess.run([str(exe),str(path)],capture_output=True,text=True,check=True)
    rows=list(csv.DictReader(io.StringIO(p.stdout)))
    assert len(rows)==3 and all(None not in r and None not in r.values() for r in rows)
    assert all(r["status"]=="0" and r["rank"]=="3" for r in rows)
    return rows


p=root/"fixtures/vg_calibration_strip.txt"
base=run(p)
for row in base:
    assert 0<=float(row["train_price_rmse"])<2e-7
    assert 0<=float(row["holdout_max_error"])<2e-6
    assert .2<float(row["black_holdout_rmse"])<.3
curved=run(root/"fixtures/vg_calibration_curved.txt")
assert all(float(r["holdout_max_error"])<2e-6 for r in curved)

with tempfile.TemporaryDirectory(prefix="VG panel ") as tmp:
    path=Path(tmp)/"changed holdout.txt"
    lines=p.read_text().splitlines()
    for i in range(len(lines)-5,len(lines)):
        tokens=lines[i].split()
        tokens[2]=str(float(tokens[2])+.1)
        lines[i]=" ".join(tokens)
    path.write_text("\n".join(lines)+"\n")
    changed=run(path)
    for a,b in zip(base,changed):
        for key in ("sigma","nu","theta","train_price_rmse","black_sigma","price_calls"):
            assert a[key]==b[key],(key,a[key],b[key])
        assert abs(float(b["holdout_price_rmse"])-.1)<2e-6

    # The last complete slice cannot share a training maturity in this CLI.
    tokens=lines[-6].split()
    tokens[2]="1"
    lines[-6]=" ".join(tokens)
    path.write_text("\n".join(lines)+"\n")
    p=subprocess.run([str(exe),str(path)],capture_output=True,text=True,check=False)
    assert p.returncode!=0 and "holdout expiry also appears in training" in p.stderr

print("VG CLI: three starts, shared-Black baseline and whole-expiry holdout isolation passed")
