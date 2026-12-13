"""Unit and synthetic integration checks for fixed-holdout densification."""
import argparse
import csv
from dataclasses import replace
from math import exp,isclose
from pathlib import Path

from benchmark_spx_density import add_strikes,benchmark_tier,gaps,key,unfillable_wide
from benchmark_spx_holdout import Pair,split_panel
from generate_essvi_fixture import ETA,GAMMA,KNOTS,MARKETS,rhos
from generate_ssvi_fixture import black,variance
from test_european_parity_chain import FIX


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe",type=Path,required=True)
    exe = parser.parse_args().exe.resolve(strict=True)
    e = "2025-06-01"
    def sample(k):
        return Pair(e,k,1.,2.,1.,2.)
    original = list(map(sample,(100,120,150,200)))
    blocked = list(map(sample,(125,155)))
    pool = {e:list(map(sample,(90,100,120,125,130,135,150,155,165,175,185,200,215)))}
    t5 = add_strikes(original,blocked,pool,5)
    t6 = add_strikes(t5,blocked,pool,6)
    assert [p.strike for p in t5] == [100,120,150,175,200]
    assert [p.strike for p in t6] == [100,120,135,150,175,200]
    assert gaps(t6,blocked) == [15,25]
    end = add_strikes(t6,blocked,pool,20)
    assert [p.strike for p in end] == [100,120,130,135,150,165,175,185,200]
    assert unfillable_wide([sample(100),sample(300)],[sample(180)],
                           {e:[sample(k) for k in (100,180,300)]}) == 1

    with (FIX/"example_essvi_quotes.csv").open() as f:
        panel = [Pair(r["expiry"],float(r["strike"]),*(float(r[k]) for k in
                      ("call_bid","call_ask","put_bid","put_ask"))) for r in csv.DictReader(f)]
    train,held = split_panel(panel)
    pool = {e:[p for p in panel if p.expiry == e] for e,_,_,_ in MARKETS}
    ds = {}
    for (e,d,f,t),rho in zip(MARKETS,rhos()):
        ds[e] = d
        for a,b in zip(KNOTS,KNOTS[1:]):
            k = (a+b)/2
            c,p = black(k,variance(k,t,(rho,ETA,GAMMA)))
            c,p = d*f*c,d*f*p
            pool[e].append(Pair(e,f*exp(k),c-.003,c+.003,p-.003,p+.003))
    dense = add_strikes(train,held,pool,14)
    assert {key(p) for p in train} <= {key(p) for p in dense}
    assert not ({key(p) for p in dense} & {key(p) for p in held})
    assert all(b<=a for a,b in zip(gaps(train,held),gaps(dense,held)))
    f0,_,_ = benchmark_tier(exe,"2024-02-28",100,ds,train,held)
    fd,rs,value = benchmark_tier(exe,"2024-02-28",100,ds,dense,held,f0)
    mutated = [replace(p,cb=p.cb+10,ca=p.ca+10,pb=p.pb+10,pa=p.pa+10) for p in held]
    fd2,rs2,value2 = benchmark_tier(exe,"2024-02-28",100,ds,dense,mutated,f0)
    assert fd == fd2 and rs == rs2
    for m,rows in value.items():
        for (s,a),(q,b) in zip(rows,value2[m],strict=True):
            assert s == q and isclose(b[0]-a[0],-10,abs_tol=1e-12),(s,q,a,b)
    print("Density benchmark: widest-gap selection, exhausted pools, and fixed held-out predictions passed.")


if __name__ == "__main__":
    main()
