"""Brackets are independent of joint repair; SVI comparisons reuse its own checks."""
import csv
from bisect import bisect_left
from math import exp, isclose
from pathlib import Path
from tempfile import TemporaryDirectory

from generate_svi_calendar_fixture import DATES, FWD, WING_KNOTS
from test_european_parity_chain import ARGS, FIX, invoke


def close(x,y):
    assert isclose(float(x),float(y),rel_tol=5e-11,abs_tol=5e-10),(x,y)


def main():
    cli = "european_parity_chain"
    quotes = FIX/"example_svi_calendar_ordered.csv"
    rates = FIX/"example_svi_calendar_rates.csv"
    crossed = FIX/"example_svi_calendar_crossed.csv"
    options = ("--calendar-repair","--quadratic","--bounds","--calendar-bounds")
    with TemporaryDirectory() as d:
        grid = Path(d)/"grid.csv"
        flag = f"--grid={grid}"
        def write(requests):
            grid.write_text("date,log_moneyness\n"+"".join(f"{e},{x:.17g}\n" for e,x in requests))
        write([(DATES[0],.107),(DATES[1],.107),("2024-09-01",.107),
               (DATES[0],0.),("2024-09-01",-.48),("2025-06-02",0.),(DATES[0],1000.)])
        base,_ = invoke(cli,quotes,rates,*ARGS,*options,flag)
        rows,_ = invoke(cli,quotes,rates,*ARGS,*options,flag,"--strike-coverage")
        svi,_ = invoke(cli,quotes,rates,*ARGS,"--svi-calendar",flag)
        for b,r,t in zip(base,rows,svi,strict=True):
            assert {k:r[k] for k in b} == b
            assert r["coverage_svi_status"] == t["status"],(r,t)
            if t["status"] == "ok":
                close(r["coverage_svi_call"],t["call_price"])
                close(r["coverage_svi_put"],t["put_price"])
                if r["status"] == "ok":
                    for leg in ("call","put"):
                        close(r[f"svi_minus_repaired_{leg}"],float(r[f"coverage_svi_{leg}"])-float(r[f"{leg}_price"]))

        with quotes.open() as f:
            strikes = {e:[] for e in DATES}
            for row in csv.DictReader(f):
                strikes[row["expiry"]].append(float(row["strike"]))
        for r,want in zip(rows[:3],[(0,None),(1,None),(0,1)],strict=True):
            for prefix,i in zip(("earlier","later"),want,strict=True):
                if i is None:
                    assert not r[f"{prefix}_expiry"]
                    continue
                assert r[f"{prefix}_expiry"] == DATES[i]
                assert r[f"{prefix}_bracket_status"] == "ok"
                k = FWD[i]*exp(.107)
                j = bisect_left(strikes[DATES[i]],k)
                a,b = strikes[DATES[i]][j-1:j+1]
                for field,value in (("lower_strike",a),("upper_strike",b),("gap",b-a),
                                    ("distance_down",k-a),("distance_up",b-k),("gap_over_forward",(b-a)/FWD[i])):
                    close(r[f"{prefix}_{field}"],value)
        assert rows[4]["earlier_bracket_status"] != rows[4]["later_bracket_status"]
        assert rows[5]["earlier_bracket_status"] == rows[6]["earlier_bracket_status"] == "outside_grid"
        assert not rows[6]["earlier_gap"] and not rows[6]["coverage_svi_call"]
        assert all(r["status"] == "joint_fit_infeasible" and not r["svi_minus_repaired_call"] for r in rows[:3])

        # A feasible panel emits both prices and signed differences.
        e_quotes = FIX/"example_essvi_quotes.csv"
        e_rates = FIX/"example_essvi_rates.csv"
        e_grid = f"--grid={FIX/'example_essvi_grid.csv'}"
        both,_ = invoke(cli,e_quotes,e_rates,*ARGS,*options,e_grid,"--strike-coverage")
        dis = [r for r in both if r["svi_minus_repaired_call"]]
        assert dis,both
        for r in dis:
            for leg in ("call","put"):
                close(r[f"svi_minus_repaired_{leg}"],float(r[f"coverage_svi_{leg}"])-float(r[f"{leg}_price"]))

        # Observed knots collapse the bracket; no artificial gap at the endpoint.
        write([(DATES[0],-.5),(DATES[0],.50)])
        rows,_ = invoke(cli,quotes,rates,*ARGS,"--calendar-repair",flag,"--strike-coverage")
        for r in rows:
            close(r["earlier_gap"],0)
            close(r["earlier_distance_down"],0)
            close(r["earlier_distance_up"],0)
            assert r["earlier_lower_strike"] == r["earlier_upper_strike"]

        # Break one date's parity. The other date keeps both its strike
        # coverage and its independent SVI even though joint repair fails.
        bad = Path(d)/"failed.csv"
        q = quotes.read_text().splitlines()
        fields = q[-1].split(",")
        fields[3:5] = [str(float(x)+10) for x in fields[3:5]]
        q[-1] = ",".join(fields)
        bad.write_text("\n".join(q)+"\n")
        write([(DATES[0],.107),(DATES[-1],.107)])
        rows,_ = invoke(cli,bad,rates,*ARGS,"--calendar-repair",flag,"--strike-coverage")
        assert all(r["status"] == "joint_fit_blocked" and not r["svi_minus_repaired_call"] for r in rows)
        assert rows[0]["earlier_bracket_status"] == rows[0]["coverage_svi_status"] == "ok"
        assert rows[1]["earlier_bracket_status"] == "no_parity_overlap"

        # A failed adjacent SVI calendar check remains a veto off-expiry.
        write([("2024-09-01",0.),(DATES[0],WING_KNOTS[1])])
        rows,_ = invoke(cli,crossed,rates,*ARGS,"--calendar-repair",flag,"--strike-coverage")
        assert [r["coverage_svi_status"] for r in rows] == ["calendar_crossed","ok"],rows
        assert not rows[0]["coverage_svi_call"] and rows[1]["coverage_svi_call"]
        invoke(cli,quotes,rates,*ARGS,"--strike-coverage",fatal="requires --calendar-repair --grid")
        invoke(cli,quotes,rates,*ARGS,"--calendar-repair",flag,"--strike-coverage","--strike-coverage",
               fatal="duplicate --strike-coverage")
    print("Strike coverage CLI: ragged brackets, endpoint knots, SVI prices/vetoes, one-sided failure, and unchanged prices passed.")


if __name__ == "__main__":
    main()
