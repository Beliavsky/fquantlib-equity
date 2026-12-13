"""End-to-end tests for zero-widening repair with an opt-in forward move."""
import math
from pathlib import Path
import tempfile
from test_european_parity_chain import ARGS, FIX, HEAD, invoke


def close(x,y):
    assert math.isclose(float(x),y,rel_tol=2e-10,abs_tol=2e-10), (x,y)


def check(rows, discount, forward, calls, puts):
    assert len(rows) == 3
    for r,c,p in zip(rows,calls,puts):
        assert r["status"] == "ok" and r["forward_selection"] == "adjusted", r
        close(r["parity_midpoint"],100)
        close(r["forward_shift"],forward-100)
        close(r["forward"],forward)
        close(r["min_spread_relaxation"],0)
        close(r["midpoint_min_spread_relaxation"],.5*discount)
        close(r["fitted_call"],c*discount)
        close(r["fitted_put"],p*discount)
        close(float(r["fitted_call"])-float(r["fitted_put"]),discount*(forward-float(r["strike"])))
        assert float(r["call_lower"])-2e-10 <= float(r["fitted_call"]) <= float(r["call_upper"])+2e-10, r


def main():
    cli = "european_parity_chain"
    quotes = FIX/"example_forward_range_quotes.csv"
    rates = FIX/"example_forward_range_rates.csv"
    flags = ("--repair","--adjust-forward")
    rows, _ = invoke(cli,quotes,rates,*ARGS,*flags)
    check(rows,1,99,[15,10,5],[6,11,16])
    old, _ = invoke(cli,quotes,rates,*ARGS,"--repair")
    assert all(r["status"] == "strike_fit_infeasible" and not r["fitted_put"] for r in old)
    invoke(cli,quotes,rates,*ARGS,"--adjust-forward",fatal="requires --repair")
    invoke(cli,quotes,rates,*ARGS,"--calendar-repair","--adjust-forward",fatal="requires --repair")
    invoke(cli,quotes,rates,*ARGS,*flags,"--adjust-forward",fatal="duplicate --adjust-forward")

    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp)/"quotes.csv"
        curve = Path(temp)/"rates.csv"
        discount = .97
        curve.write_text(f"date,discount\n2025-02-28,{discount}\n")
        original = quotes.read_text()
        reflected = []
        for line in reversed(original.splitlines()[1:]):
            expiry,exercise,k,cb,ca,pb,pa = line.split(",")
            fields = [expiry,exercise,200-float(k),*(discount*float(v) for v in (pb,pa,cb,ca))]
            reflected.append(",".join(map(str,fields)))
        path.write_text(HEAD+"\n".join(reflected)+"\n")
        rows, _ = invoke(cli,path,curve,*ARGS,*flags)
        check(rows,discount,101,[16,11,6],[5,10,15])

        path.write_text(original.replace(",9,13,11,11", ",11,11,11,11"))
        bad, _ = invoke(cli,path,rates,*ARGS,*flags)
        assert all(r["status"] == "strike_fit_infeasible" and r["forward_selection"] == "no_feasible_forward"
                   and not r["fitted_call"] and not r["forward_shift"] for r in bad), bad
        path.write_text(original.replace(",9,13,11,11", ",20,20,11,11"))
        bad, _ = invoke(cli,path,rates,*ARGS,*flags)
        assert all(r["status"] == r["forward_selection"] == "no_parity_overlap" and not r["forward_shift"]
                   for r in bad), bad

        # A midpoint that already fits must not be moved or re-fitted.
        # Use a locked arbitrage-free panel for an exact comparison with --repair.
        path.write_text(HEAD+"2025-02-28,E,90,15,15,5,5\n2025-02-28,E,100,10,10,10,10\n"
                        "2025-02-28,E,110,5,5,15,15\n")
        kept, _ = invoke(cli,path,rates,*ARGS,*flags)
        base, _ = invoke(cli,path,rates,*ARGS,"--repair")
        for a,b in zip(kept,base):
            assert a["status"] == "ok" and a["forward_selection"] == "midpoint", a
            assert all(a[key] == value for key,value in b.items()), (a,b)
            close(a["forward_shift"],0)
    print("Adjusted repair CLI: both directions, nonunit discount, unchanged midpoint, and failure modes passed.")


if __name__ == "__main__":
    main()
