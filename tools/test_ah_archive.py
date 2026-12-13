"""Unit and integration checks for the historical AH benchmark."""
from argparse import ArgumentParser
from dataclasses import replace
import json
from math import exp, isclose
from pathlib import Path
from zipfile import ZipFile

from benchmark_ah_archive import LINEAR_MODELS, MODELS, SPLITS, fold, price_holdout, query_forward, summarize
from benchmark_spx_holdout import Pair, discount_from_curve, read_candidate_pool, select_panel


def synthetic():
    dates = ["2022-07-22","2022-08-19","2022-09-16","2022-10-21"]
    panel = [Pair(e,k,1,2,1,2) for e in dates for k in range(90,115)]
    for split in SPLITS:
        tr,te,omit=fold(panel,split)
        assert len(tr)+len(te)==len(panel)
        assert {(x.expiry,x.strike) for x in tr}.isdisjoint((x.expiry,x.strike) for x in te)
        if split == "whole_expiry":
            assert omit == dates[2] and len(te) == 25 and all(p.expiry != omit for p in tr)
        else:
            assert omit is None and all(90<p.strike<114 for p in te)
    a={"2022-08-01":100,"2022-08-11":125}
    assert isclose(query_forward("2022-07-01","2022-08-05",a),100*(1.25**.4),rel_tol=1e-14)
    assert query_forward("2022-07-01","2022-08-01",a) == 100
    assert query_forward("2022-07-01","2022-09-01",a) is None
    got=summarize([{"ah":("ok",(2.,0.,0.)),"essvi":("ok",(1.,0.,0.))},
                   {"ah":("lack",None),"essvi":("ok",(200.,1.,1.))}])
    assert got["held_out"]==2 and got["common_priced"]==1
    assert got["essvi"]["paired"]["otm_rmse"]==1 and got["ah"]["unpriced"]=={"lack":1}


def leakage(a):
    day="2022-08-16"
    with ZipFile(a.archive) as z:
        manifest=json.loads(z.read("day_by_date/manifest.json"))
        spot,pool=read_candidate_pool(z,manifest,day)
    panel=select_panel(pool,day)
    ds={e:discount_from_curve(day,e,manifest["rates"][day]) for e in {p.expiry for p in panel}}
    models=LINEAR_MODELS if a.linear else MODELS
    for split in SPLITS:
        train,held,omit=fold(panel,split)
        assert len(held)>=25
        poison=[replace(p,cb=p.cb+123,pb=p.pb+356,ca=p.ca+240,pa=p.pa+406) for p in held]
        original=price_holdout(a.pricer,a.parity,day,spot,train,held,ds,omit,1025,models)
        assert sum(all(v[1] is not None for v in r.values()) for r in original[0])==len(held)
        assert original==price_holdout(a.pricer,a.parity,day,spot,train,poison,ds,omit,1025,models)


if __name__=="__main__":
    p=ArgumentParser(description=__doc__)
    p.add_argument("--archive",type=Path)
    p.add_argument("--linear",action="store_true")
    p.add_argument("--pricer",type=lambda x:Path(x).resolve())
    p.add_argument("--parity",type=lambda x:Path(x).resolve())
    a=p.parse_args()
    synthetic()
    if a.archive:
        assert a.pricer and a.parity
        leakage(a)
    print("Archive holdout, forward bracket, paired scoring and requested leakage checks passed.")
