"""SVI calendar diagnostics and independent price-space interpolation checks."""
from bisect import bisect_right
from datetime import date
from math import exp,isclose,log
from pathlib import Path
import tempfile

from generate_svi_calendar_fixture import DATES,DF,FWD,ORDERED,RATE_NODES,WING_KNOTS,CROSSED,write_quotes
from generate_svi_fixture import black,variance
from test_european_parity_chain import ARGS,FIX,invoke


def close(actual,expected,tol=3e-8):
    assert isclose(float(actual),expected,rel_tol=tol,abs_tol=tol),(actual,expected)


def ord_day(s):
    return date.fromisoformat(s).toordinal()


def weight(day,a,b):
    return (ord_day(day)-ord_day(a))/(ord_day(b)-ord_day(a))


def rate_at(day):
    all_nodes = [("2024-02-28",1.)]+RATE_NODES
    j = bisect_right([d for d,_ in all_nodes],day)-1
    a,f = all_nodes[j]
    if a == day:
        return f
    b,g = all_nodes[j+1]
    w = weight(day,a,b)
    return exp((1-w)*log(f)+w*log(g))


def main():
    cli = "european_parity_chain"
    rates = FIX/"example_svi_calendar_rates.csv"
    good = FIX/"example_svi_calendar_ordered.csv"
    bad = FIX/"example_svi_calendar_crossed.csv"
    opt = "--svi-calendar"
    rows,_ = invoke(cli,good,rates,*ARGS,opt)
    assert [(r["earlier_expiry"],r["later_expiry"],r["status"]) for r in rows] == [
        (DATES[0],DATES[1],"ok"),(DATES[0],DATES[2],"ok"),(DATES[1],DATES[2],"ok")],rows
    close(rows[0]["overlap_log_moneyness_lower"],-.46)
    close(rows[0]["overlap_log_moneyness_upper"],.50)
    (cross,),_ = invoke(cli,bad,rates,*ARGS,opt)
    assert all(variance(k,*CROSSED[1])>variance(k,*CROSSED[0]) for k in WING_KNOTS)
    assert cross["status"] == "calendar_crossed",cross
    close(cross["sampled_log_moneyness"],0)
    close(cross["worst_sampled_variance_gap"],-.015)

    with tempfile.TemporaryDirectory() as folder:
        folder = Path(folder)
        query = folder/"queries.csv"
        grid = "--grid="+str(query)
        def load(requests,quotes):
            query.write_text("date,log_moneyness\n"+"".join(f"{e},{k}\n" for e,k in requests))
            return invoke(cli,quotes,rates,*ARGS,opt,grid)[0]

        checked = [("2024-09-01",0),("2024-08-02",-.375),("2024-11-19",.4),
                   ("2025-03-01",.21),("2025-02-01",-.42),(DATES[1],-.15)]
        unsupported = [("2024-09-01",-.48),("2024-05-31",0),("2025-06-02",0)]
        values = load(checked+unsupported,good)
        for (e,k),r in zip(checked,values):
            assert r["status"] == r["iv_status"] == "ok",r
            i = bisect_right(DATES,e)-1
            j = i if e == DATES[i] else i+1
            w = weight(e,DATES[i],DATES[j]) if i != j else 0.
            assert r["earlier_expiry"] == DATES[i] and r["later_expiry"] == DATES[j],r
            d = rate_at(e)
            q0,q1 = DF[i]*FWD[i]/100,DF[j]*FWD[j]/100
            q = exp((1-w)*log(q0)+w*log(q1))
            f = 100*q/d
            c0,p0 = black(k,variance(k,*ORDERED[i]))
            c1,p1 = black(k,variance(k,*ORDERED[j]))
            c,p = (1-w)*c0+w*c1,(1-w)*p0+w*p1
            for field,expected in [("discount",d),("dividend_factor",q),("forward",f),("strike",f*exp(k)),
                                   ("normalized_call",c),("call_price",100*q*c),("put_price",100*q*p)]:
                close(r[field],expected)
            tau = (ord_day(e)-ord_day("2024-02-28"))/365
            c_iv,p_iv = black(k,float(r["implied_vol"])**2*tau)
            close(c_iv,c)
            close(p_iv,p)
        assert all(r["status"] == "outside_grid" and not r["call_price"] for r in values[-3:]),values[-3:]
        blocked = load([("2024-09-01",.4),("2024-09-01",0),(DATES[0],.4)],bad)
        assert [r["status"] for r in blocked] == ["calendar_crossed","calendar_crossed","ok"],blocked
        assert all(not r["implied_vol"] for r in blocked[:2])

        failed = folder/"failed.csv"
        raw = good.read_text().splitlines()
        fields = raw[13].split(",")
        fields[3] = str(float(fields[3])+10)
        fields[4] = str(float(fields[4])+10)
        raw[13] = ",".join(fields)
        failed.write_text("\n".join(raw)+"\n")
        report,_ = invoke(cli,failed,rates,*ARGS,opt)
        assert [r["status"] for r in report] == ["slice_unavailable","ok","slice_unavailable"],report
        assert load([("2024-09-01",0)],failed)[0]["status"] == "slice_unavailable"

        disjoint = folder/"disjoint.csv"
        write_quotes(disjoint,((.08,0.,0.,0.,1.),(.12,0.,0.,0.,1.)),
                     ((-.34,-.28,-.23,-.17,-.09),(.06,.11,.14,.23,.29)))
        (r,),_ = invoke(cli,disjoint,rates,*ARGS,opt)
        assert r["status"] == "no_overlap" and not r["worst_sampled_variance_gap"],r
        assert load([("2024-09-01",0)],disjoint)[0]["status"] == "no_overlap"
        invoke(cli,good,rates,*ARGS,opt,"--svi",fatal="separate output mode")
    print("SVI calendar CLI: all pairs, hidden crossings, ragged queries, forward/carry interpolation, and no bridging passed.")


if __name__ == "__main__":
    main()
