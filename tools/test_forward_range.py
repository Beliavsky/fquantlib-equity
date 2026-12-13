"""Check forward-range CLI and preservation of existing repair behavior."""
import math
from pathlib import Path
import tempfile
from test_european_parity_chain import ARGS, FIX, HEAD, invoke


def main():
    cli = "european_parity_chain"
    rates = FIX/"example_forward_range_rates.csv"
    quotes = FIX/"example_forward_range_quotes.csv"
    rows, _ = invoke(cli, quotes, rates, *ARGS, "--forward-range")
    (r,) = rows
    assert r["status"] == "ok" and r["lower_open"] == "false", r
    expected = {"parity_forward_lower": 98, "parity_forward_upper": 102, "parity_midpoint": 100,
                "feasible_forward_lower": 98, "feasible_forward_upper": 99,
                "midpoint_min_spread_relaxation": .5}
    for field, value in expected.items():
        assert math.isclose(float(r[field]), value, rel_tol=3e-11, abs_tol=3e-11), (field,r)
    assert r["midpoint_status"] == "strike_fit_infeasible", r
    fixed, _ = invoke(cli, quotes, rates, *ARGS, "--repair")
    assert all(not r["fitted_call"] and abs(float(r["min_spread_relaxation"])-.5) < 3e-11
               for r in fixed), fixed
    invoke(cli, quotes, rates, *ARGS, "--forward-range", "--calendar-repair", fatal="separate output mode")
    with tempfile.TemporaryDirectory() as d:
        path = Path(d)/"quotes.csv"
        original = quotes.read_text()
        path.write_text(original.replace(",9,13,11,11", ",11,11,11,11"))
        (bad,), _ = invoke(cli,path,rates,*ARGS,"--forward-range")
        assert bad["status"] == "no_feasible_forward" and not bad["feasible_forward_upper"], bad
        path.write_text(original.replace(",9,13,11,11", ",20,20,11,11"))
        (bad,), _ = invoke(cli,path,rates,*ARGS,"--forward-range")
        assert bad["status"] == "no_parity_overlap" and not bad["feasible_forward_upper"], bad
        path.write_text(HEAD+"2025-02-28,E,1,0,0,0,1\n")
        (open_range,), _ = invoke(cli,path,rates,*ARGS,"--forward-range")
        assert open_range["status"] == "ok" and open_range["lower_open"] == "true", open_range
        assert float(open_range["feasible_forward_lower"]) == 0
        assert math.isclose(float(open_range["feasible_forward_upper"]),1)
        path.write_text(HEAD+"2025-02-28,E,1,0,0,1,1\n")
        (zero,), _ = invoke(cli,path,rates,*ARGS,"--forward-range")
        assert zero["status"] == "no_positive_forward" and not zero["feasible_forward_lower"], zero
        path.write_text(HEAD+"".join(f"2025-02-28,E,{k},1,200,1,200\n" for k in range(1,194)))
        (limit,), _ = invoke(cli,path,rates,*ARGS,"--forward-range")
        assert limit["status"] == "forward_range_limit" and not limit["feasible_forward_upper"], limit
    print("Forward range CLI: exact range, midpoint widening, open zero, conflicts and size limit passed.")


if __name__ == "__main__":
    main()
