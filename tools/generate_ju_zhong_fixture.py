"""Produce QuantLib 1.44 approximation quotes and refined fixed-point targets."""
import csv
from pathlib import Path
import QuantLib as ql

ROOT = Path(__file__).resolve().parents[1]
ASOF = ql.Date(2, ql.July, 2026)
DC = ql.Actual365Fixed()


def value(side, spot, strike, days, r, q, v, approximation):
    flat = lambda x: ql.YieldTermStructureHandle(ql.FlatForward(ASOF, x, DC))
    vol = ql.BlackVolTermStructureHandle(ql.BlackConstantVol(ASOF, ql.NullCalendar(), v, DC))
    process = ql.BlackScholesMertonProcess(ql.QuoteHandle(ql.SimpleQuote(spot)), flat(q), flat(r), vol)
    option = ql.VanillaOption(ql.PlainVanillaPayoff(side, strike), ql.AmericanExercise(ASOF, ASOF + days))
    if approximation:
        option.setPricingEngine(ql.JuQuadraticApproximationEngine(process))
        return option.NPV(), option.delta(), option.gamma()
    option.setPricingEngine(ql.QdFpAmericanEngine(process, ql.QdFpAmericanEngine.highPrecisionScheme()))
    return option.NPV()


def main():
    if ql.__version__ != "1.44":
        raise SystemExit("Use QuantLib Python 1.44")
    ql.Settings.instance().evaluationDate = ASOF
    with (ROOT / "fixtures/american_qdfp_quantlib_141.csv").open() as f:
        panel = [(int(x["side"]), float(x["spot"]), float(x["strike"]), round(float(x["years"])*365),
                  float(x["rate"]), float(x["dividend_yield"]), float(x["vol"]), int(x["boundary_probe"]))
                 for x in csv.DictReader(f)]
    assert len(panel) == 272
    panel += [(side, 100., k, 7, .03, .02, v, 2)
              for side in (-1, 1) for k in (90., 97.5, 100., 102.5, 110.) for v in (.20, .35)]
    panel += [(1, 100., 100., 365, 0., .05, .2, 3),
              (-1, 100., 100., 365, .05, 0., .2, 3),
              (1, 100., 60., 1095, .03, .02, .10, 3),
              (1, 100., 60., 3650, .06, .04, .10, 3),
              (-1, 100., 140., 3650, .03, .04, .03, 3)]
    with (ROOT / "fixtures/american_ju_zhong_quantlib_144.csv").open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("side,spot,strike,days,rate,yield,vol,group,ju_price,ju_delta,ju_gamma,"
                   "qdfp,qdfp_dprice_dvol".split(","))
        for row in panel:
            args, grp = row[:7], row[-1]
            raw = value(*args, approximation=True)
            ref = value(*args, approximation=False)
            slope = (value(*args[:6], args[6]+.0005, approximation=False)
                     - value(*args[:6], args[6]-.0005, approximation=False))/.001
            w.writerow((*args, grp, *raw, ref, slope))


if __name__ == "__main__":
    main()
