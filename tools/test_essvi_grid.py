"""Independent prices and cross-expiry shape checks for the eSSVI grid."""
from bisect import bisect_right
from datetime import date,timedelta
from math import exp,isclose,log,sqrt
from pathlib import Path
import tempfile

from generate_essvi_fixture import ETA,GAMMA,MARKETS,KNOTS,rhos
from generate_ssvi_fixture import black,variance
from test_european_parity_chain import ARGS,FIX,invoke


def close(actual,expected,tol=3e-8):
    assert isclose(float(actual),expected,rel_tol=tol,abs_tol=tol),(actual,expected)


def expected(e,k):
    d0 = date.fromisoformat("2024-02-28")
    dates = [date.fromisoformat(m[0]) for m in MARKETS]
    td = date.fromisoformat(e)
    i = bisect_right(dates,td)-1
    j = i if td == dates[i] else i+1
    s = (td-dates[i]).days/(dates[j]-dates[i]).days if i != j else 0.
    _,d0i,f0,t0 = MARKETS[i]
    _,d1i,f1,t1 = MARKETS[j]
    d = exp((1-s)*log(d0i)+s*log(d1i))
    q = exp((1-s)*log(d0i*f0/100)+s*log(d1i*f1/100))
    theta = (1-s)*t0+s*t1
    rs = list(rhos())
    if i == j:
        rho = rs[i]
    else:
        u0,u1,u = [(t/(1+t))**(1-GAMMA) for t in (t0,t1,theta)]
        rho = (rs[i]*u0+(u-u0)/(u1-u0)*(rs[j]*u1-rs[i]*u0))/u
    w = variance(k,theta,(rho,ETA,GAMMA))
    c,p = black(k,w)
    return d,q,theta,rho,100*q*c,100*q*p,sqrt(w/((td-d0).days/365))


def main():
    cli = "european_parity_chain"
    quotes = FIX/"example_essvi_quotes.csv"
    rates = FIX/"example_essvi_rates.csv"
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/"grid.csv"
        arg = f"--grid={path}"
        def write(requests):
            path.write_text("date,log_moneyness\n"+"".join(f"{day},{k}\n" for day,k in requests))

        ds = [date.fromisoformat(x[0]) for x in MARKETS]
        dates = sorted(set(ds+[ds[0]+timedelta(days=14*i) for i in range(40) if ds[0]+timedelta(days=14*i)<ds[-1]]))
        ks = [-.48,-.39,-.257,-.176,-.07,0.,.071,.167,.265,.352,.43]
        req = [(str(e),k) for e in dates for k in ks]
        bad = [("2024-05-31",0),("2025-12-02",0),("2024-09-01",-.481),("2025-03-01",.431)]
        write(req+bad)
        rows,_ = invoke(cli,quotes,rates,*ARGS,"--essvi",arg)
        np,_ = invoke(cli,quotes,rates,*ARGS,"--calendar-repair",arg)
        assert len(rows) == len(req)+len(bad) == len(np)
        assert all(r["status"] == r["repaired_status"] == "outside_grid" and not r["essvi_call"] for r in rows[-4:])
        variances = [[] for _ in ks]
        for i,((e,k),r,b) in enumerate(zip(req,rows,np)):
            assert r["status"] == r["repaired_status"] == "ok",r
            d,q,t,rho,c,p,iv = expected(e,k)
            for field,value in [("discount",d),("dividend_factor",q),("forward",100*q/d),("theta",t),("rho",rho),
                                ("strike",100*q*exp(k)/d),("essvi_call",c),("essvi_put",p),("essvi_iv",iv)]:
                close(r[field],value)
            close(r["repaired_call"],float(b["call_price"]))
            close(r["repaired_put"],float(b["put_price"]))
            close(r["call_difference"],float(r["essvi_call"])-float(b["call_price"]))
            close(float(r["essvi_call"])-float(r["essvi_put"]),100*q*(1-exp(k)))
            variances[i%len(ks)].append(float(r["essvi_iv"])**2*(date.fromisoformat(e)-date(2024,2,28)).days/365)
        assert all(b>=a-1e-10 for vs in variances for a,b in zip(vs,vs[1:]))
        for j in range(len(dates)):
            sl = rows[j*len(ks):(j+1)*len(ks)]
            calls = [float(r["essvi_call"]) for r in sl]
            strikes = [float(r["strike"]) for r in sl]
            slopes = [(b-a)/(v-u) for a,b,u,v in zip(calls,calls[1:],strikes,strikes[1:])]
            assert all(-float(sl[0]["discount"])-1e-10<=s<=1e-10 for s in slopes)
            assert all(b>=a-1e-10 for a,b in zip(slopes,slopes[1:]))

        ragged = Path(tmp)/"ragged.csv"
        lines = quotes.read_text().splitlines()
        del lines[len(KNOTS)+1]
        ragged.write_text("\n".join(lines)+"\n")
        write([("2024-06-01",-.46),("2024-09-01",-.46),("2024-09-01",-.35),("2024-12-01",-.46)])
        rag,_ = invoke(cli,ragged,rates,*ARGS,"--essvi",arg)
        assert [r["status"] for r in rag] == ["ok","outside_grid","ok","outside_grid"],rag
        write([("2024-11-01",0)])
        (locked,),_ = invoke(cli,FIX/"example_calendar_locked.csv",FIX/"example_calendar_repair_rates.csv",
                             *ARGS,"--essvi",arg)
        assert locked["status"] == "ok" and locked["essvi_call"],locked
        assert locked["repaired_status"] == "joint_fit_infeasible" and not locked["call_difference"],locked
        assert float(locked["repaired_min_spread_relaxation"]) > 0
        invoke(cli,quotes,rates,*ARGS,"--essvi","--holdout",arg,fatal="separate output modes")
    print(f"eSSVI grid: {len(req)} independent price/IV comparisons, endpoints, shape, and repaired benchmark passed.")


if __name__ == "__main__":
    main()
