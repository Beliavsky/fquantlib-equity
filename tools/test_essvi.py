"""eSSVI recovery and leakage-free comparison with nested SSVI."""
import csv
from math import exp,isclose,sqrt
from pathlib import Path
import tempfile

from generate_essvi_fixture import ETA,GAMMA,KNOTS,MARKETS,rhos
from generate_ssvi_fixture import black,variance
from test_european_parity_chain import ARGS,FIX,invoke


def close(actual,expected,tol=2e-7):
    assert isclose(float(actual),expected,rel_tol=tol,abs_tol=tol),(actual,expected)


def main():
    cli = "european_parity_chain"
    quotes = FIX/"example_essvi_quotes.csv"
    rates = FIX/"example_essvi_rates.csv"
    fitted,_ = invoke(cli,quotes,rates,*ARGS,"--essvi","--holdout")
    assert len(fitted) == len(MARKETS)*len(KNOTS)
    held = []
    rs = list(rhos())
    for i,row in enumerate(fitted):
        expiry,d,f,t = MARKETS[i//len(KNOTS)]
        k = KNOTS[i%len(KNOTS)]
        rho = rs[i//len(KNOTS)]
        assert row["status"] == "ok" and row["optimizer_converged"] == "true",row
        assert row["used_shared_skew"] == "false",row
        assert row["expiry"] == expiry
        c,p = black(k,variance(k,t,(rho,ETA,GAMMA)))
        for key,value in [("essvi_call",d*f*c),("essvi_put",d*f*p),("essvi_theta",t),("essvi_rho",rho),
                          ("essvi_eta",ETA),("essvi_gamma",GAMMA),("strike",f*exp(k)),("forward",f)]:
            close(row[key],value)
        if i%len(KNOTS) in (3,7,11):
            assert row["sample"] == "held_out" and not row["repaired_call"],row
            held.append(i)
        else:
            assert row["sample"] == "training" and row["repaired_call"],row
    a = [fitted[i] for i in held]
    hits_ssvi = sum(float(r["ssvi_spread_excess"]) > 0 for r in a)
    hits_essvi = sum(float(r["essvi_spread_excess"]) > 0 for r in a)
    rms = {m:sqrt(sum(float(r[f"{m}_otm_error"])**2 for r in a)/len(a)) for m in ("ssvi","essvi")}
    assert len(held) == 12 and hits_essvi == 0 and hits_ssvi > 0,(hits_essvi,hits_ssvi)
    assert rms["essvi"] < 1e-7 and rms["ssvi"] > 1e-3,rms

    # With all data present, the same eSSVI panel recovers all quotes.
    all_fit,_ = invoke(cli,quotes,rates,*ARGS,"--essvi")
    assert all(r["sample"] == "training" and r["status"] == "ok" for r in all_fit)
    assert max(abs(float(r["essvi_otm_error"])) for r in all_fit) < 1e-7

    # Change only held-out prices by enough to break parity if included
    # in the fit. Every fitted field must stay exactly unchanged.
    with tempfile.TemporaryDirectory() as temp:
        p = Path(temp)/"changed.csv"
        with quotes.open() as f:
            raw = list(csv.DictReader(f))
        for i in held:
            for k in ("call_bid","call_ask"):
                raw[i][k] = str(float(raw[i][k])+10)
        with p.open("w",newline="") as f:
            writer = csv.DictWriter(f,fieldnames=list(raw[0]))
            writer.writeheader()
            writer.writerows(raw)
        changed,_ = invoke(cli,p,rates,*ARGS,"--essvi","--holdout")
        assert len(changed) == len(fitted)
        scores = {"ssvi_otm_error","essvi_otm_error","ssvi_spread_excess","essvi_spread_excess"}
        for i,(before,after) in enumerate(zip(fitted,changed)):
            assert all(v == after[k] for k,v in before.items() if i not in held or k not in scores),(before,after)
        assert any(before["essvi_spread_excess"] != after["essvi_spread_excess"]
                   for before,after in zip(fitted,changed))
        # With no holdout, those same conflict quotes block the joint panel.
        broken,_ = invoke(cli,p,rates,*ARGS,"--essvi")
        assert all(r["status"] == "repair_failed" and not r["essvi_call"] for r in broken),broken
    flat,_ = invoke(cli,FIX/"example_ssvi_quotes.csv",rates,*ARGS,"--essvi","--holdout")
    assert all(r["used_shared_skew"] == "true" and r["ssvi_call"] == r["essvi_call"] for r in flat),flat
    invoke(cli,quotes,rates,*ARGS,"--holdout",fatal="requires --essvi")
    invoke(cli,quotes,rates,*ARGS,"--ssvi","--essvi",fatal="separate output mode")
    print(f"eSSVI CLI: held-out bid–ask misses {hits_ssvi}/{len(a)} SSVI vs {hits_essvi}/{len(a)} eSSVI; "
          f"OTM RMS {rms['ssvi']:.6g} vs {rms['essvi']:.3g}; no leakage.")


if __name__ == "__main__":
    main()
