"""Generate/check clean Heston and Bates opt-in fixtures (QuantLib only for regeneration)."""
import argparse
import json
import math
from pathlib import Path
from benchmark_spx_bates import MODELS, predict

FILE = Path(__file__).resolve().parents[1]/"fixtures"/"bates_calibration_panels.json"
DIFFUSION = (.032,1.4,.045,.55,-.72)
JUMPS = (.8,-.14,.23)


def generate():
    import QuantLib as ql
    today = ql.Date(4, ql.December, 2026)
    ql.Settings.instance().evaluationDate = today
    dc = ql.Actual365Fixed()
    spot, rate, div = 100., .03, .012
    risk = ql.YieldTermStructureHandle(ql.FlatForward(today,rate,dc))
    yield_ = ql.YieldTermStructureHandle(ql.FlatForward(today,div,dc))
    s = ql.QuoteHandle(ql.SimpleQuote(spot))
    hmodel = ql.HestonModel(ql.HestonProcess(risk,yield_,s,*DIFFUSION))
    bmodel = ql.BatesModel(ql.BatesProcess(risk,yield_,s,*DIFFUSION,*JUMPS))
    engines = dict(heston=ql.AnalyticHestonEngine(hmodel,160), bates=ql.BatesEngine(bmodel,192))
    record = dict(quantlib=ql.__version__, diffusion=DIFFUSION, jumps=JUMPS, spot=spot, panels={})
    for name, engine in engines.items():
        slices = []
        for days in (14,28,65,135,300,630):
            maturity = today+days
            def price(k,side):
                option = ql.VanillaOption(ql.PlainVanillaPayoff(side,k),ql.EuropeanExercise(maturity))
                option.setPricingEngine(engine)
                return max(0.,option.NPV())
            def pack(ks):
                return [(k,price(k,1),price(k,-1)) for k in ks]
            factor = risk.discount(maturity)
            slices.append(dict(days=days, df=factor, forward=spot*yield_.discount(maturity)/factor,
                               train=pack((77,86,92,97,100,104,109,118,130)),
                               held=pack((81,89,95,99,102,106,113,123))))
        record["panels"][name] = slices
    FILE.write_text(json.dumps(record,indent=2)+"\n",encoding="utf-8")


def check(exe):
    r = json.loads(FILE.read_text())
    output = {}
    for name,slices in r["panels"].items():
        lines = [f"{len(slices)} {r['spot']}"]
        held = {}
        for i,s in enumerate(slices,1):
            lines.append(f"{len(s['train'])} {len(s['held'])} {s['days']/365:.17g} {s['df']:.17g} {s['forward']:.17g}")
            lines.extend(" ".join(map(str,values)) for values in s["train"])
            for j,(k,c,p) in enumerate(s["held"],1):
                lines.append(str(k))
                held[i,j] = (1 if k < s["forward"] else 0, (c,p), s["days"])
        index = {row:i for i,row in enumerate(held)}
        values, diag = predict(exe,"\n".join(lines)+"\n",index,synthetic=True)
        scores = {}
        for short in (False,True):
            errors = {m:[] for m in MODELS}
            for handle,i in index.items():
                leg, target, days = held[handle]
                if short and days > 35:
                    continue
                for m in MODELS:
                    assert values[i][m] is not None, (name,i,m,diag)
                    errors[m].append(values[i][m][leg]-target[leg])
            scores["short" if short else "all"] = {m:math.sqrt(math.fsum(e*e for e in a)/len(a)) for m,a in errors.items()}
        if name == "heston":
            assert diag["uses_no_jump"] and scores["all"]["bates"] < 2e-7, (diag,scores)
        else:
            assert not diag["uses_no_jump"] and diag["bates_status"] == 0 and diag["bates_rank"] == 8, (diag,scores)
            assert max(abs(a-b) for a,b in zip(diag["unrestricted_jump_fit"],JUMPS)) < 5e-4, (diag,scores)
            assert scores["short"]["bates"] < 2e-6 and scores["short"]["heston"] > 1e-3, (diag,scores)
        output[name] = dict(fit=diag, rmse=scores)
    return output


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--generate",action="store_true")
    p.add_argument("--model-exe",type=Path)
    p.add_argument("--output",type=Path)
    a = p.parse_args()
    if a.generate:
        generate()
    if a.model_exe:
        result = json.dumps(check(a.model_exe.resolve(strict=True)),indent=2)+"\n"
        if a.output:
            a.output.write_text(result,encoding="utf-8")
        else:
            print(result,end="")
