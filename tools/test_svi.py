"""SVI CLI: prices, off-knot Black reference, spread misses, and coverage."""
import csv
from datetime import date,timedelta
from math import exp,isclose
from pathlib import Path
import tempfile

from generate_svi_fixture import SLICES,KNOTS,variance,black
from test_european_parity_chain import ARGS,FIX,invoke


def close(actual,value,tol=2e-8):
    assert isclose(float(actual),value,rel_tol=tol,abs_tol=tol),(actual,value)


def main():
    cli = "european_parity_chain"
    quotes = FIX/"example_svi_quotes.csv"
    rates = FIX/"example_svi_rates.csv"
    rows,_ = invoke(cli,quotes,rates,*ARGS,"--svi")
    assert len(rows) == len(SLICES)*len(KNOTS)
    for i,r in enumerate(rows):
        expiry,d,f,*p = SLICES[i//len(KNOTS)]
        k = KNOTS[i%len(KNOTS)]
        assert r["status"] == "ok" and r["optimizer_converged"] == "true",r
        assert abs(float(r["call_error"])) < 5e-8 and float(r["spread_excess"]) == 0,r
        assert r["expiry"] == expiry
        for key,v in zip(("theta","b","rho","m","sigma"),p):
            close(r[key],v,1e-6)
        c,q = black(k,variance(k,*p))
        close(r["svi_call"],d*f*c)
        close(r["svi_put"],d*f*q)

    with tempfile.TemporaryDirectory() as temp:
        path = Path(temp)/"grid.csv"
        xs = [-.32+i*.0063 for i in range(101)]
        requests = [(e,k) for e,*_ in SLICES for k in xs]
        expiry = SLICES[0][0]
        requests += [(expiry,-.326),(expiry,.316),(str(date.fromisoformat(expiry)+timedelta(days=1)),.001)]
        path.write_text("date,log_moneyness\n"+"".join(f"{e},{k}\n" for e,k in requests))
        grid,_ = invoke(cli,quotes,rates,*ARGS,"--svi",f"--grid={path}")
        assert len(grid) == len(requests)
        assert all(r["status"] == "outside_grid" and not r["svi_iv"] for r in grid[-3:]),grid[-3:]
        for i,r in enumerate(grid[:-3]):
            expiry,d,f,*p = SLICES[i//len(xs)]
            k = xs[i%len(xs)]
            w = variance(k,*p)
            c,q = black(k,w)
            assert r["status"] == "ok",r
            close(r["svi_call"],d*f*c)
            close(r["svi_put"],d*f*q)
            close(r["strike"],f*exp(k))
            t = (date.fromisoformat(expiry)-date(2024,2,28)).days/365
            close(float(r["svi_iv"])**2*t,w)
            assert r["repaired_call"],r
        for j in range(len(SLICES)):
            sl = grid[j*len(xs):(j+1)*len(xs)]
            strikes = [0.]+[float(r["strike"]) for r in sl]
            _,d,f,*_ = SLICES[j]
            calls = [d*f]+[float(r["svi_call"]) for r in sl]
            slopes = [(cb-ca)/(kb-ka) for ca,cb,ka,kb in zip(calls,calls[1:],strikes,strikes[1:])]
            assert all(-d-1e-10<=s<=1e-10 for s in slopes),slopes
            assert all(b>=a-1e-10 for a,b in zip(slopes,slopes[1:])),slopes

        noisy = Path(temp)/"noisy.csv"
        with quotes.open() as f:
            data = list(csv.DictReader(f))
        for key in ("call_bid","call_ask","put_bid","put_ask"):
            data[5][key] = str(float(data[5][key])+.055)
        # A feasible, non-SVI perturbation must be reported, not hidden.
        with noisy.open("w",newline="") as f:
            writer = csv.DictWriter(f,fieldnames=list(data[0]))
            writer.writeheader()
            writer.writerows(data[:len(KNOTS)])
        perturbed,_ = invoke(cli,noisy,rates,*ARGS,"--svi")
        assert all(r["status"] == "ok" for r in perturbed),perturbed
        assert any(float(r["spread_excess"]) > 1e-4 for r in perturbed),perturbed
        for truth,fit in zip(data,perturbed):
            c,p = float(fit["svi_call"]),float(fit["svi_put"])
            expected = max(0,float(truth["call_bid"])-c,c-float(truth["call_ask"]),
                           float(truth["put_bid"])-p,p-float(truth["put_ask"]))
            close(fit["spread_excess"],expected)
        noisy.write_text("\n".join(quotes.read_text().splitlines()[:4])+"\n")
        too_few,_ = invoke(cli,noisy,rates,*ARGS,"--svi")
        assert all(r["status"] == "insufficient_svi_data" and r["repaired_call"] and not r["svi_call"]
                   for r in too_few),too_few
        invoke(cli,quotes,rates,*ARGS,"--svi","--calendar-repair",fatal="separate output mode")

    blocked,_ = invoke(cli,FIX/"example_forward_range_quotes.csv",FIX/"example_forward_range_rates.csv",*ARGS,"--svi")
    assert all(r["status"] == "repair_failed" and not r["svi_call"] for r in blocked),blocked
    print("SVI CLI: three synthetic smiles, 303 grid queries, shape, spread misses and failure statuses passed.")


if __name__ == "__main__":
    main()
