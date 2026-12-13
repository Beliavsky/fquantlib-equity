"""Verify CLI cash schedule and strike loading, order, and invalid-row isolation."""
import csv
import io
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def main():
    with open("fixtures/fd_cash_strips_quantlib_141.csv", newline="") as source:
        rows=[r for r in csv.DictReader(source) if r["market"]=="1"]
    assert len(rows)==12
    # Cross both the CLI buffer size and the pricing-workspace tile size.
    rows=(rows+rows[::-1])*3
    shared=[rows[0][f] for f in ("spot","t","r","q","vol")]
    with TemporaryDirectory() as folder:
        strikes=Path(folder)/"cash strip.csv"
        cash=Path(folder)/"cash dividends.csv"
        with cash.open("w",newline="") as stream:
            w=csv.writer(stream)
            w.writerow(["years","cash"])
            w.writerow([rows[0]["time1"],rows[0]["cash1"]])
        with strikes.open("w",newline="") as stream:
            w=csv.writer(stream)
            w.writerow(["id","side","strike"])
            for i,r in enumerate(rows):
                w.writerow([i,"C" if r["side"]=="1" else "P",r["strike"]])
            w.writerow(["bad_side","X",100])
            w.writerow(["bad_strike","C","not-a-price"])
        cmd=["fpm","run","american_fd_cash_strip",*sys.argv[1:],"--",*shared,"1024","2048",str(cash),str(strikes)]
        lines=subprocess.check_output(cmd,text=True).splitlines()
    begin=lines.index("id,status,price,delta,gamma")
    out=list(csv.DictReader(io.StringIO("\n".join(lines[begin:]))))
    assert len(out)==len(rows)+2
    errors=[]
    for i,(actual,ref) in enumerate(zip(out,rows)):
        assert actual["status"]=="ok" and actual["id"]==str(i),actual
        errors.append(abs(float(actual["price"])-float(ref["price"])))
    assert [(r["status"],r["price"]) for r in out[-2:]]==[("invalid","")]*2
    assert max(errors)<.002, max(errors)
    print(f"{len(rows)} cash strip CLI prices matched the FD reference within {max(errors):.5g}.")


if __name__=="__main__":
    main()
