"""End-to-end calendar repair tests, using only the Python standard library."""
from pathlib import Path
import tempfile
from test_european_parity_chain import ARGS, FIX, invoke


def main():
    cli = "european_parity_chain"
    rates = FIX/"example_calendar_repair_rates.csv"
    locked = FIX/"example_calendar_locked.csv"
    repairable = FIX/"example_calendar_repairable.csv"
    rows, _ = invoke(cli,locked,rates,*ARGS,"--repair")
    assert len(rows) == 6 and all(r["status"] == "ok" for r in rows), rows
    rows, _ = invoke(cli,locked,rates,*ARGS,"--calendar-repair")
    expect = .02/(1/98+1/100.8)
    for r in rows:
        assert r["status"] == "joint_fit_infeasible" and not r["fitted_call"]
        assert abs(float(r["min_spread_relaxation"])-expect) < 2e-10
        assert (r["overlap_pairs"],r["uncovered_pairs"],r["calendar_constraints"]) == ("1","0","3")
    ok, _ = invoke(cli,repairable,rates,*ARGS,"--calendar-repair")
    for i,r in enumerate(ok):
        assert r["status"] == "ok" and float(r["min_spread_relaxation"]) == 0
        price = float(r["fitted_call"])
        pv = 98 if i < 3 else 100.8
        assert abs(price/pv-(.13,.09,.06)[i%3]) < 5e-12
        assert float(r["call_lower"])-1e-10 <= price <= float(r["call_upper"])+1e-10
    invoke(cli,locked,rates,*ARGS,"--calendar-repair","--repair",fatal="separate output mode")
    with tempfile.TemporaryDirectory() as d:
        path = Path(d)/"failed_parity.csv"
        lines = locked.read_text().splitlines()
        fields = lines[-1].split(",")
        fields[3:5] = ["15","15"]
        lines[-1] = ",".join(fields)
        path.write_text("\n".join(lines)+"\n")
        bad, _ = invoke(cli,path,rates,*ARGS,"--calendar-repair")
        assert [r["status"] for r in bad] == ["joint_fit_blocked"]*3+["no_parity_overlap"]*3
        assert all(not r["fitted_call"] for r in bad)
    good, _ = invoke(cli,FIX/"example_surface_quotes.csv",FIX/"example_surface_rates.csv",*ARGS,"--calendar-repair")
    assert len(good) == 15 and all(r["status"] == "ok" and r["iterations"] == "0" for r in good)
    print("Calendar repair CLI: separate feasibility, joint conflict, repair, and failed parity passed.")


if __name__ == "__main__":
    main()
