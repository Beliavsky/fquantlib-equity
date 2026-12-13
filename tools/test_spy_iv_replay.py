"""Smoke-test the replay executable without accessing market data."""
import csv
import subprocess
import sys


def main():
    cmd=["fpm","run","spy_iv_conventions",*sys.argv[1:],"--","fixtures/spy_iv_replay_synthetic.csv","320","480"]
    lines=subprocess.check_output(cmd,text=True).splitlines()
    start=next(i for i,l in enumerate(lines) if l.startswith("source,valuation,"))
    out=list(csv.DictReader(lines[start:]))
    assert len(out)==10 and all(r["source"]=="synthetic" for r in out)
    call={r["mode"]:r for r in out if r["side"]=="C"}
    put={r["mode"]:r for r in out if r["side"]=="P"}
    assert call["continuous"]["band_status"]=="ok"
    assert call["daily_after_cutoff"]["band_status"]=="ok"
    assert float(call["daily_after_cutoff"]["bid_iv"])>float(call["continuous"]["bid_iv"])
    assert 0<float(put["daily_weighted"]["variance_ratio"])<1
    assert abs(float(put["daily_same_total"]["variance_ratio"])-1)<1e-10
    print("Synthetic SPY replay smoke test: five modes, same-date expiry cash, and variance normalization passed.")


if __name__=="__main__":
    main()
