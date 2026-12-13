"""Check row-volatility parsing, exact repeats, puts, and invalid statuses."""
import csv
import io
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory


def main():
    with open("fixtures/fd_smile_integrals.csv", newline="") as source:
        anchor=list(csv.DictReader(source))
    assert len(anchor)==5
    with TemporaryDirectory() as folder:
        path=Path(folder)/"smile strikes.csv"
        with path.open("w",newline="") as stream:
            w=csv.writer(stream)
            w.writerow(["id","side","strike","vol"])
            for i,a in enumerate(anchor):
                w.writerow([f"call{i}","C",a["strike"],a["vol"]])
                w.writerow([f"put{i}","P",a["strike"],a["vol"]])
            w.writerow(["repeat","C",anchor[2]["strike"],anchor[2]["vol"]])
            w.writerow(["bad_vol","P",100,"not-a-vol"])
            w.writerow(["negative_vol","C",100,-.1])
        cmd=["fpm","run","american_fd_cash_strip",*sys.argv[1:],"--","100",".5",".05","0","row",
             "1024","2048","fixtures/example_fd_smile_cash.csv",str(path)]
        lines=subprocess.check_output(cmd,text=True).splitlines()
    begin=lines.index("id,status,price,delta,gamma")
    out=list(csv.DictReader(io.StringIO("\n".join(lines[begin:]))))
    assert len(out)==13
    errors=[]
    for i,a in enumerate(anchor):
        call,put=out[2*i:2*i+2]
        assert call["id"]==f"call{i}" and put["id"]==f"put{i}"
        assert call["status"]==put["status"]=="ok"
        errors.append(abs(float(call["price"])-float(a["american"])))
        assert float(put["price"])>=max(0,float(a["strike"])-100)-1e-10
    assert max(errors)<.003, max(errors)
    assert out[-3]["price"]==out[4]["price"]
    assert [(r["status"],r["price"]) for r in out[-2:]]==[("invalid","")]*2
    print(f"Row-volatility CLI: max call price difference {max(errors):.5g}; mixed sides and invalid rows passed.")


if __name__=="__main__":
    main()
