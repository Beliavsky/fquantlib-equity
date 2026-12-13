"""Check diagnostic-only minimum widening and forward intervals."""
from math import isclose
from pathlib import Path
import tempfile
from test_european_parity_chain import ARGS, FIX, HEAD, invoke


def close(text, value):
    assert isclose(float(text),value,rel_tol=2e-10,abs_tol=2e-10),(text,value)


def check(row, width, low, high, parity):
    assert row["status"] == "ok" and row["parity_status"] == parity,row
    close(row["minimum_widening"],width)
    close(row["widened_forward_lower"],low)
    close(row["widened_forward_upper"],high)


def main():
    cli = "european_parity_chain"
    quotes = FIX/"example_forward_widening_quotes.csv"
    rates = FIX/"example_forward_range_rates.csv"
    flags = ("--forward-widening",)
    rows,_ = invoke(cli,quotes,rates,*ARGS,*flags)
    assert len(rows) == 2
    check(rows[0],.5,99,100,"ok")
    close(rows[0]["midpoint_min_spread_relaxation"],.5)
    check(rows[1],1.25,102.5,102.5,"no_parity_overlap")
    assert not rows[1]["midpoint_min_spread_relaxation"] and not rows[1]["parity_midpoint"]
    assert "fitted_call" not in rows[0] and "fitted_put" not in rows[1]
    (r,),_ = invoke(cli,FIX/"example_forward_range_quotes.csv",rates,*ARGS,*flags)
    check(r,0,98,99,"ok")
    close(r["midpoint_min_spread_relaxation"],.5)
    invoke(cli,quotes,rates,*ARGS,*flags,"--repair",fatal="separate output mode")
    invoke(cli,quotes,rates,*ARGS,*flags,"--forward-range",fatal="separate output mode")
    invoke(cli,quotes,rates,*ARGS,*flags,*flags,fatal="duplicate --forward-widening")
    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder)/"q.csv"
        curve = Path(folder)/"d.csv"
        d = .97
        curve.write_text(f"date,discount\n2025-02-28,{d}\n")
        data = quotes.read_text().splitlines()[4:]
        output = []
        for line in data:
            expiry,exercise,k,*v = line.split(",")
            output.append(",".join([expiry,exercise,k,*(str(d*float(x)) for x in v)]))
        path.write_text(HEAD+"\n".join(output)+"\n")
        (r,),_ = invoke(cli,path,curve,*ARGS,*flags)
        check(r,1.25*d,102.5,102.5,"no_parity_overlap")
        path.write_text(HEAD+"2025-02-28,E,1,0,0,2,2\n")
        (r,),_ = invoke(cli,path,rates,*ARGS,*flags)
        check(r,1,0,1,"no_positive_forward")
        assert r["lower_open"] == "true"
        path.write_text(HEAD+"2025-02-28,E,1,0,0,1,1\n")
        (r,),_ = invoke(cli,path,rates,*ARGS,*flags)
        assert r["status"] == "zero_forward_infimum" and r["parity_status"] == "no_positive_forward",r
        close(r["minimum_widening"],0)
        assert not r["widened_forward_lower"] and not r["widened_forward_upper"]
        path.write_text(HEAD+"2025-02-28,E,1,0,0,0,1\n")
        (r,),_ = invoke(cli,path,rates,*ARGS,*flags)
        check(r,0,0,1,"ok")
        assert r["lower_open"] == "true"
        path.write_text(HEAD+"2024-02-28,E,1,0,0,0,1\n")
        (r,),_ = invoke(cli,path,rates,*ARGS,*flags)
        assert r["status"] == "expired" and not r["minimum_widening"],r
    print("Forward widening CLI: shape-only conflict, disjoint parity, no widening, and zero-forward infimum passed.")


if __name__ == "__main__":
    main()
