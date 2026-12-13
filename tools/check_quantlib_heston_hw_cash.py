"""Reproduce the terminal cash identity discrepancy in unpatched QuantLib 1.44.

This is an upstream diagnostic, not an acceptance oracle or a native solver test.
"""
import QuantLib as ql


def main():
    if ql.__version__ != "1.44":
        raise SystemExit("The documented comparison uses unpatched QuantLib 1.44.")
    date = ql.Date(2, ql.July, 2026)
    ql.Settings.instance().evaluationDate = date
    day_count = ql.Actual365Fixed()
    risk = ql.YieldTermStructureHandle(ql.FlatForward(date, .035, day_count))
    div = ql.YieldTermStructureHandle(ql.FlatForward(date, .018, day_count))
    spot = ql.QuoteHandle(ql.SimpleQuote(100))
    heston = ql.HestonModel(ql.HestonProcess(risk, div, spot, .05, 1.1, .045, .38, -.55))
    hw = ql.HullWhiteProcess(risk, .09, .018)
    expiry = date + 365
    parameters = (.3, 60, 91, 29, 19, 2, False)

    def price(strike, has_cash):
        payoff = ql.PlainVanillaPayoff(ql.Option.Call, strike)
        option = ql.VanillaOption(payoff, ql.EuropeanExercise(expiry))
        if has_cash:
            engine = ql.FdHestonHullWhiteVanillaEngine(
                heston, hw, [ql.FixedDividend(5., expiry)], *parameters
            )
        else:
            engine = ql.FdHestonHullWhiteVanillaEngine(heston, hw, *parameters)
        option.setPricingEngine(engine)
        return option.NPV()

    print(f"Cash $5, strike $100:          {price(100, True):.9f}")
    print(f"No cash, strike $100:          {price(100, False):.9f}")
    print(f"No cash, strike $105 (target): {price(105, False):.9f}")


if __name__ == "__main__":
    main()
