"""QuantLib 1.41 three-factor FD references for the signed-correlation example."""
import QuantLib as ql

GRIDS = ((60, 115, 43, 19), (100, 160, 59, 25), (145, 215, 76, 33))
if __name__ == "__main__":
    if ql.__version__ != "1.41":
        raise RuntimeError("Use QuantLib 1.41 to reproduce the benchmark")
    date = ql.Date(2, 1, 2025)
    ql.Settings.instance().evaluationDate = date
    day_count = ql.Actual365Fixed()
    rf = ql.YieldTermStructureHandle(ql.FlatForward(date, 0.02, day_count))
    div = ql.YieldTermStructureHandle(ql.FlatForward(date, 0.0, day_count))
    model = ql.HestonModel(ql.HestonProcess(rf, div, ql.QuoteHandle(ql.SimpleQuote(100.0)), 0.05, 0.3, 0.05, 0.6, -0.3))
    rates = ql.HullWhiteProcess(rf, 0.01, 0.01)
    option = ql.VanillaOption(ql.PlainVanillaPayoff(1, 100.0), ql.EuropeanExercise(date + 3650))
    print("t_grid,x_grid,v_grid,r_grid,negative_rho,zero_rho,positive_rho,negative_lift,positive_lift")
    for grid in GRIDS:
        prices = []
        for rho in (-0.6, 0.0, 0.6):
            option.setPricingEngine(ql.FdHestonHullWhiteVanillaEngine(model, rates, rho, *grid))
            prices.append(option.NPV())
        print(*(grid + tuple(prices) + (prices[0] - prices[1], prices[2] - prices[1])), sep=",", flush=True)
