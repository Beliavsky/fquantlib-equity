// Reads: spot days rate yield v0 kappa theta sigma rho n, then n rows "side strike".
// Prints analytic Heston (tolerance 1e-11) and QuantLib COS (L=16, N=200) prices.
// Used by tools/check_heston_cos_cpp.py; built against QuantLib C++ (tested with 1.45-dev).
#include <ql/quantlib.hpp>
#include <iostream>
#include <iomanip>
using namespace QuantLib;
int main() {
    Real spot, rate, yield, v0, kappa, theta, sigma, rho; Integer days, n;
    std::cin >> spot >> days >> rate >> yield >> v0 >> kappa >> theta >> sigma >> rho >> n;
    Date today(15, January, 2026);
    Settings::instance().evaluationDate() = today;
    DayCounter dc = Actual365Fixed();
    Handle<YieldTermStructure> r(ext::make_shared<FlatForward>(today, rate, dc));
    Handle<YieldTermStructure> q(ext::make_shared<FlatForward>(today, yield, dc));
    Handle<Quote> s(ext::make_shared<SimpleQuote>(spot));
    auto process = ext::make_shared<HestonProcess>(r, q, s, v0, kappa, theta, sigma, rho);
    auto model = ext::make_shared<HestonModel>(process);
    auto exact = ext::make_shared<AnalyticHestonEngine>(model, 1e-11, 100000);
    auto cos = ext::make_shared<COSHestonEngine>(model, 16.0, 200);
    std::cout << std::setprecision(17);
    for (Integer i = 0; i < n; ++i) {
        int side; Real k; std::cin >> side >> k;
        VanillaOption opt(ext::make_shared<PlainVanillaPayoff>(side > 0 ? Option::Call : Option::Put, k),
                          ext::make_shared<EuropeanExercise>(today + days));
        opt.setPricingEngine(exact); Real a = opt.NPV();
        opt.setPricingEngine(cos); Real c = opt.NPV();
        std::cout << a << " " << c << "\n";
    }
}
