"""Test the optional convex strike fit through the paired-quote CSV command."""
from pathlib import Path
import tempfile
from test_european_parity_chain import ARGS, FIX, invoke


def main():
    quotes = FIX/"example_repair_quotes.csv"
    rates = FIX/"example_repair_rates.csv"
    app = "european_parity_chain"
    rows, _ = invoke(app,quotes,rates,*ARGS,"--repair")
    assert len(rows) == 6
    assert [r["status"] for r in rows] == ["ok"]*3+["strike_fit_infeasible"]*3
    target = [14.5,10.5,6.5]
    for row, expect in zip(rows,target):
        model = float(row["fitted_call"])
        assert abs(model-expect) < 2e-10 and float(row["min_spread_relaxation"]) == 0
        assert float(row["call_lower"])-1e-10 <= model <= float(row["call_upper"])+1e-10
        assert abs(model-float(row["fitted_put"])-100+float(row["strike"])) < 1e-10
    for row in rows[3:]:
        assert not row["fitted_call"] and not row["fitted_put"]
        assert abs(float(row["min_spread_relaxation"])-1) < 1e-10
    good, _ = invoke(app,FIX/"example_surface_quotes.csv",FIX/"example_surface_rates.csv",*ARGS,"--repair")
    assert len(good) == 15
    assert all(r["status"] == "ok" and r["iterations"] == "0" for r in good)
    with tempfile.TemporaryDirectory() as d:
        p = Path(d)/"conflicted.csv"
        p.write_text("expiry,exercise,strike,call_bid,call_ask,put_bid,put_ask\n"
                     "2024-08-28,E,90,14,14,4,4\n2024-08-28,E,100,12,12,20,20\n")
        results, _ = invoke(app,p,rates,*ARGS,"--repair")
        assert all(r["status"] == "no_parity_overlap" and not r["min_spread_relaxation"] for r in results)
    invoke(app,quotes,rates,*ARGS,"--repair","--surface",fatal="separate output mode")
    print("Repair CLI: feasible, infeasible, unchanged, and failed-parity expiries passed.")


if __name__ == "__main__":
    main()
