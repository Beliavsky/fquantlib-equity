"""Exact fixed-knot bounds, independent endpoint witnesses, and CLI scope."""
from math import isclose,log
from pathlib import Path
from tempfile import TemporaryDirectory
from test_european_parity_chain import ARGS,HEAD,invoke

DATES = ("2024-08-28","2025-02-28")
KNOTS = ((.8,.235),(.9,.15),(1.1,.04),(1.2,.025))


def close(x,y):
    assert isclose(float(x),y,rel_tol=2e-11,abs_tol=2e-11),(x,y)


def write_panel(path,add=None):
    with path.open("w") as f:
        f.write(HEAD)
        for e,shift in zip(DATES,(0,.02)):
            points = KNOTS
            if add is not None and e == DATES[0]:
                points = sorted([*KNOTS,(1.,add)])
            for k,c in points:
                p = c-(1-k)+shift
                f.write(f"{e},E,{100*k:.16g},{100*(c+shift):.16g},{100*(c+shift):.16g},{100*p:.16g},{100*p:.16g}\n")


def main():
    app = "european_parity_chain"
    with TemporaryDirectory() as tmp:
        panel,curve,grid = (Path(tmp)/(s+".csv") for s in ("panel","rates","grid"))
        curve.write_text("date,discount\n2025-02-28,1\n")
        write_panel(panel)
        grid.write_text("date,log_moneyness\n"+"".join(f"{e},{log(k):.17g}\n" for e,k in
            [(DATES[0],1.),(DATES[0],.9),(DATES[0],.85),(DATES[0],1.15),
             ("2024-11-01",1.),(DATES[0],1.3),("2025-03-01",1.)]))
        qarg = f"--grid={grid}"
        args = (panel,curve,*ARGS,"--calendar-repair",qarg)
        values,_ = invoke(app,*args,"--bounds")
        curved,_ = invoke(app,*args,"--bounds","--quadratic")
        assert [r["bounds_status"] for r in values] == ["ok"]*4+["not_exact_expiry","outside_grid","outside_grid"],values
        for i,(low,high) in enumerate(((6.5,9.5),(15.,15.),(18.71875,19.25),(2.5,3.25))):
            r = values[i]
            close(r["call_lower_bound"],low)
            close(r["call_upper_bound"],high)
            k = (1.,.9,.85,1.15)[i]
            close(r["put_lower_bound"],low-100*(1-k))
            close(r["put_upper_bound"],high-100*(1-k))
            for name in ("call_lower_bound","call_upper_bound","put_lower_bound","put_upper_bound"):
                assert r[name] == curved[i][name],(r,curved[i])
        assert all(not r["call_lower_bound"] and not r["call_upper_bound"] for r in values[4:])
        assert values[4]["call_price"],values[4]

        # Insert either endpoint: fixed knots and strike constraints fit
        # exactly. Test ordinary single-expiry shape, not calendar coupling.
        for price,expected in ((.065,"ok"),(.095,"ok"),(.064,"strike_fit_infeasible"),(.096,"strike_fit_infeasible")):
            write_panel(panel,price)
            rows,_ = invoke(app,panel,curve,*ARGS,"--repair")
            assert {r["status"] for r in rows if r["expiry"] == DATES[0]} == {expected},rows
        invoke(app,panel,curve,*ARGS,"--bounds",fatal="requires --calendar-repair --grid")
    print("Repaired bounds: exact endpoint witnesses, origin/right slope, put parity, and no between-expiry claims passed.")


if __name__ == "__main__":
    main()
