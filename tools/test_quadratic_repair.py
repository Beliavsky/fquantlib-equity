"""Preserve repaired knots, convexity and calendar order; test fallback."""
from datetime import date
from math import isclose,log
from pathlib import Path
from tempfile import TemporaryDirectory
from test_european_parity_chain import ARGS, HEAD,invoke

EXPIRIES = ("2024-08-28","2025-02-28")
K = (.8,1.,1.1,1.15)
NODES = (.25,.13,.095,.0825)


def close(x,y,tol=2e-10):
    assert isclose(float(x),y,rel_tol=tol,abs_tol=tol),(x,y)


def quotes(path,slices):
    with path.open("w") as f:
        f.write(HEAD)
        for expiry,nodes in zip(EXPIRIES,slices,strict=True):
            for k,c in zip(K,nodes,strict=True):
                p = c-(1-k)
                f.write(f"{expiry},E,{100*k:.17g},{100*c:.17g},{100*c:.17g},{100*p:.17g},{100*p:.17g}\n")


def grid(path,dates,k):
    path.write_text("date,log_moneyness\n"+"".join(f"{e},{log(x):.17g}\n" for e in dates for x in k))


def main():
    app = "european_parity_chain"
    with TemporaryDirectory() as folder:
        folder = Path(folder)
        chain,curve,grid_file = (folder/(name+".csv") for name in ("quotes","rates","queries"))
        curve.write_text("date,discount\n2025-02-28,1\n")
        qarg = f"--grid={grid_file}"
        args = (chain,curve,*ARGS,"--calendar-repair",qarg)
        quotes(chain,(NODES,tuple(c+.02 for c in NODES)))
        grid(grid_file,EXPIRIES,K)
        linear,_ = invoke(app,*args)
        curved,_ = invoke(app,*args,"--quadratic")
        for a,b in zip(linear,curved,strict=True):
            assert b["status"] == "ok" and b["interpolation"] == "quadratic",b
            close(a["call_price"],float(b["call_price"]))
        grid(grid_file,(EXPIRIES[0],),(1.05,))
        (r,),_ = invoke(app,*args,"--quadratic")
        close(r["normalized_call"],.1125-.1*(.1/(.1+.05)*.1)/4)

        dates = (EXPIRIES[0],"2024-11-29",EXPIRIES[1])
        xs = [.8+i*.35/140 for i in range(141)]
        grid(grid_file,dates,xs)
        curved,_ = invoke(app,*args,"--quadratic")
        groups = [[float(r["normalized_call"]) for r in curved[i*len(xs):(i+1)*len(xs)]] for i in range(3)]
        for row in groups:
            slopes = [(b-a)/(v-u) for a,b,u,v in zip(row,row[1:],xs,xs[1:])]
            assert all(-1-1e-10 <= m <= 1e-10 for m in slopes)
            assert all(b>=a-1e-10 for a,b in zip(slopes,slopes[1:]))
        for a,b in zip(groups,groups[1:]):
            assert all(y>=x-1e-12 for x,y in zip(a,b))
        w = (date.fromisoformat(dates[1])-date.fromisoformat(dates[0])).days/(
             date.fromisoformat(dates[2])-date.fromisoformat(dates[0])).days
        for a,b,c in zip(*groups):
            close(b,(1-w)*a+w*c)

        # Both ends and midpoint of [1,1.1] are ordered. The difference
        # has a strictly negative minimum near k=1.02 after smoothing.
        a = (.25,.13,.095,.0775)
        b = (.30,.1305,.105,.104)
        quotes(chain,(a,b))
        g0,g1 = b[1]-a[1],b[2]-a[2]
        bend = .1*(.1/(.1+.05))*(.255-.02)
        t = (bend-(g1-g0))/(2*bend)
        gap = lambda u: (1-u)*g0+u*g1-bend*u*(1-u)
        assert min(gap(0),gap(.5),gap(1))>0 and gap(t)<0
        grid(grid_file,dates,(.85,1.02,1.05,1.15))
        linear,_ = invoke(app,*args)
        fallback,_ = invoke(app,*args,"--quadratic")
        for x,y in zip(linear,fallback,strict=True):
            assert y["interpolation"] == "linear_calendar_fallback",y
            assert all(y[k] == v for k,v in x.items()),(x,y)
        invoke(app,chain,curve,*ARGS,"--calendar-repair","--quadratic",fatal="requires --calendar-repair --grid")
        invoke(app,chain,curve,*ARGS,"--surface",qarg,"--quadratic",fatal="requires --calendar-repair --grid")
    print("Quadratic repair: exact knots, independent quadratic values, strike/calendar shape, and off-center fallback passed.")


if __name__ == "__main__":
    main()
