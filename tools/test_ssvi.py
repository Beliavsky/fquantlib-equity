"""Test joint SSVI recovery, model comparisons, and ordered ATM variance."""
import csv
from datetime import date
from math import exp,isclose,sqrt
from pathlib import Path
import tempfile
from generate_ssvi_fixture import MARKETS,KNOTS,PARAMS,variance,black,write_quotes
from test_european_parity_chain import ARGS,FIX,invoke


def close(actual,expected,tol=3e-8):
    assert isclose(float(actual),expected,rel_tol=tol,abs_tol=tol),(actual,expected)


def main():
    cli = "european_parity_chain"
    quotes = FIX/"example_ssvi_quotes.csv"
    rates = FIX/"example_svi_calendar_rates.csv"
    rows,_ = invoke(cli,quotes,rates,*ARGS,"--ssvi")
    assert len(rows) == 3*len(KNOTS)
    for i,r in enumerate(rows):
        expiry,d,f,t = MARKETS[i//len(KNOTS)]
        k = KNOTS[i%len(KNOTS)]
        assert r["status"] == r["svi_status"] == "ok" and r["optimizer_converged"] == "true",r
        assert r["expiry"] == expiry
        close(r["strike"],f*exp(k))
        for key,val in zip(("rho","eta","gamma"),PARAMS):
            close(r[key],val)
        close(r["theta"],t)
        w = variance(k,t,PARAMS)
        c,p = black(k,w)
        close(r["ssvi_call"],d*f*c)
        close(r["ssvi_put"],d*f*p)
        close(r["svi_call"],d*f*c)
        tau = (date.fromisoformat(expiry)-date(2024,2,28)).days/365
        close(r["ssvi_iv"],sqrt(w/tau))
        assert float(r["ssvi_spread_excess"]) == float(r["additional_spread_excess"]) == 0,r
    invoke(cli,quotes,rates,*ARGS,"--ssvi","--svi",fatal="separate output mode")

    with tempfile.TemporaryDirectory() as folder:
        path = Path(folder)/"mixed.csv"
        p = [(-.7,.66,.28),(.45,.56,.22),(-.45,.74,.32)]
        t = [.10,.06,.17]
        markets = [(e,d,f,v) for (e,d,f,_),v in zip(MARKETS,t)]
        write_quotes(path,p,markets)
        mixed,_ = invoke(cli,path,rates,*ARGS,"--ssvi")
        assert all(r["status"] == "ok" for r in mixed),mixed
        fitted = [float(mixed[j*len(KNOTS)]["theta"]) for j in range(3)]
        assert fitted == sorted(fitted) and fitted[0] == fitted[1],fitted
        assert any(float(r["additional_spread_excess"]) > .01 for r in mixed),mixed
        with path.open() as f:
            raw = list(csv.DictReader(f))
        for r,q in zip(mixed,raw):
            c,pv = float(r["ssvi_call"]),float(r["ssvi_put"])
            expected = max(0,float(q["call_bid"])-c,c-float(q["call_ask"]),
                           float(q["put_bid"])-pv,pv-float(q["put_ask"]))
            close(r["ssvi_spread_excess"],expected)
            close(r["additional_spread_excess"],max(0,expected-float(r["svi_spread_excess"])))
        rms = sqrt(sum(float(r["ssvi_call_error"])**2 for r in mixed)/len(mixed))
        close(mixed[0]["panel_rms_price_error"],rms)
        lines = quotes.read_text().splitlines()
        path.write_text("\n".join(lines[:1+len(KNOTS)])+"\n")
        short,_ = invoke(cli,path,rates,*ARGS,"--ssvi")
        assert all(r["status"] == "insufficient_ssvi_data" and not r["ssvi_call"] for r in short),short
        parts = lines[len(KNOTS)+1].split(",")
        parts[3] = str(float(parts[3])+10)
        parts[4] = str(float(parts[4])+10)
        lines[len(KNOTS)+1] = ",".join(parts)
        path.write_text("\n".join(lines)+"\n")
        bad,_ = invoke(cli,path,rates,*ARGS,"--ssvi")
        assert set(r["status"] for r in bad) == {"ssvi_panel_blocked","repair_failed"},bad
        assert all(not r["ssvi_call"] for r in bad),bad
    print("SSVI CLI: shared-skew recovery, calendar-constrained ATM levels, and added spread misses passed.")


if __name__ == "__main__":
    main()
