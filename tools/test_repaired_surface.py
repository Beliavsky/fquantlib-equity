"""Check price-space interpolation, shape, parity and Black repricing independently."""
from bisect import bisect_right
from collections import defaultdict
from datetime import date
from math import erfc, exp, isclose, log, sqrt
from pathlib import Path
import tempfile

from test_european_parity_chain import ARGS, FIX, HEAD, invoke


def close(actual, expected, tol=2e-12):
    assert isclose(float(actual), expected, rel_tol=tol, abs_tol=tol), (actual, expected)


def interpolate(nodes, x):
    i = max(0, min(len(nodes)-2, bisect_right([k for k, _ in nodes], x)-1))
    a, fa = nodes[i]
    b, fb = nodes[i+1]
    return fa+(fb-fa)*(x-a)/(b-a)


def cdf(x):
    return erfc(-x/sqrt(2))/2


def main():
    cli = "european_parity_chain"
    rates = FIX/"example_calendar_repair_rates.csv"
    repairable = FIX/"example_calendar_repairable.csv"
    locked = FIX/"example_calendar_locked.csv"
    grid = "--grid="+str(FIX/"example_repaired_grid.csv")
    rows, _ = invoke(cli,repairable,rates,*ARGS,"--calendar-repair",grid)
    assert [r["status"] for r in rows] == ["ok"]*4+["outside_grid"], rows
    for r, c in zip(rows[:4],(.13,.09,.075,.06)):
        close(r["normalized_call"],c)
    assert not rows[-1]["call_price"] and not rows[-1]["iv_status"]
    bad, _ = invoke(cli,locked,rates,*ARGS,"--calendar-repair",grid)
    for r in bad:
        assert r["status"] == "joint_fit_infeasible" and not r["call_price"] and not r["implied_vol"]
        close(r["min_spread_relaxation"],.02/(1/98+1/100.8))

    with tempfile.TemporaryDirectory() as d:
        d = Path(d)
        quotes = d/"ragged.csv"
        lines = (FIX/"example_surface_quotes.csv").read_text().splitlines()
        quotes.write_text("\n".join(line for i,line in enumerate(lines) if i not in (1,10,12))+"\n")
        rates = FIX/"example_surface_rates.csv"
        forwards, _ = invoke(cli,quotes,rates,*ARGS)
        f = {r["expiry"]:float(r["forward"]) for r in forwards}
        q = {r["expiry"]:float(r["dividend_factor"]) for r in forwards}
        fitted, _ = invoke(cli,quotes,rates,*ARGS,"--calendar-repair")
        nodes = defaultdict(list)
        for r in fitted:
            assert r["status"] == "ok", r
            day = r["expiry"]
            nodes[day].append((float(r["strike"])/f[day],float(r["fitted_call"])/(100*q[day])))

        days = sorted(nodes)
        rc = [("2024-02-28",1.)]+[(line.split(",")[0],float(line.split(",")[1]))
                                 for line in rates.read_text().splitlines()[1:]]
        ordinal = lambda s: date.fromisoformat(s).toordinal()
        log_rates = [(ordinal(day),log(df)) for day,df in rc]
        log_divs = [(ordinal(day),log(q[day])) for day in days]
        query = d/"query.csv"
        grid = "--grid="+str(query)
        test_dates = [days[0],"2024-07-13",days[1],"2024-11-15",days[2]]
        k_list = [0.96+0.00225*j for j in range(37)]
        requests = [(day,k) for day in test_dates for k in k_list]
        requests += [(day,k) for day in days for k,_ in nodes[day]]
        # Include a k covered only by the second smile, not its left neighbor.
        requests += [(days[1],.91),("2024-07-13",.91),("2024-05-28",1),("2025-02-28",1)]
        query.write_text("date,log_moneyness\n"+"".join(f"{day},{log(k):.17g}\n" for day,k in requests)
                         +"2024-07-13,1e250\n2024-07-13,-1e250\n")
        rows, _ = invoke(cli,quotes,rates,*ARGS,"--calendar-repair",grid)
        assert len(rows) == len(requests)+2
        assert [r["status"] for r in rows[-6:]] == ["ok"]+["outside_grid"]*5, rows[-6:]
        prices = defaultdict(list)
        for i,((day,k),row) in enumerate(zip(requests[:-3],rows)):
            assert row["status"] == "ok" and row["iv_status"] == "ok", row
            t = (ordinal(day)-ordinal(rc[0][0]))/365
            expected_d = exp(interpolate(log_rates,ordinal(day)))
            expected_q = exp(interpolate(log_divs,ordinal(day)))
            expected_f = 100*expected_q/expected_d
            if day in nodes:
                c = interpolate(nodes[day],k)
            else:
                idx = bisect_right(days,day)
                a,b = days[idx-1:idx+1]
                weight = (ordinal(day)-ordinal(a))/(ordinal(b)-ordinal(a))
                c = (1-weight)*interpolate(nodes[a],k)+weight*interpolate(nodes[b],k)
            put = c-(1-k)
            for col,expected in [("normalized_call",c),("forward",expected_f),("strike",expected_f*k),
                                 ("dividend_factor",expected_q),("discount",expected_d),
                                 ("call_price",100*expected_q*c),("put_price",100*expected_q*put)]:
                close(row[col],expected)
            w = float(row["implied_vol"])*sqrt(t)
            d1 = -log(k)/w+w/2
            d2 = d1-w
            if k >= 1:
                close(cdf(d1)-k*cdf(d2),c)
            else:
                close(k*cdf(-d2)-cdf(-d1),put)
            if i < len(test_dates)*len(k_list):
                prices[day].append(float(row["normalized_call"]))
        for day in test_dates:
            vals = prices[day]
            slopes = [(b-a)/.00225 for a,b in zip(vals,vals[1:])]
            assert all(-1-1e-11 <= s <= 1e-11 for s in slopes), slopes
            assert all(b >= a-1e-11 for a,b in zip(slopes,slopes[1:])), slopes
        for a,b in zip(test_dates,test_dates[1:]):
            assert all(y >= x-1e-12 for x,y in zip(prices[a],prices[b]))

        # Deterministic quotes give price results and an explicit lower-bound IV.
        flat = d/"flat.csv"
        flat.write_text("date,discount\n2025-02-28,1\n")
        quotes.write_text(HEAD+"".join(f"{day},E,{k},{max(0,100-k)},{max(0,100-k)},"
                         f"{max(0,k-100)},{max(0,k-100)}\n"
                         for day in ("2024-08-28","2025-02-28") for k in (95,100,105)))
        query.write_text("date,log_moneyness\n2024-11-01,0\n")
        zero, _ = invoke(cli,quotes,flat,*ARGS,"--calendar-repair",grid)
        assert zero[0]["status"] == "ok" and zero[0]["iv_status"] == "at_lower_bound", zero
        assert float(zero[0]["implied_vol"]) == float(zero[0]["call_price"]) == 0
        quotes.write_text(quotes.read_text().replace("2025-02-28,E,100,0,0,0,0",
                                                   "2025-02-28,E,100,10,10,0,0"))
        blocked, _ = invoke(cli,quotes,flat,*ARGS,"--calendar-repair",grid)
        assert blocked[0]["status"] == "joint_fit_blocked" and not blocked[0]["call_price"], blocked
    print("Repaired surface: 185 strike/date samples, independent price/IV repricing, ragged coverage and failure statuses passed.")


if __name__ == "__main__":
    main()
