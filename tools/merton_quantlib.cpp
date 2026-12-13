// Build with QuantLib v1.44 headers and library. Input: side, days, S, K, r, q, sigma, lambda, mu, jump_sd.
#include <ql/exercise.hpp>
#include <ql/instruments/payoffs.hpp>
#include <ql/instruments/vanillaoption.hpp>
#include <ql/pricingengines/vanilla/jumpdiffusionengine.hpp>
#include <ql/processes/merton76process.hpp>
#include <ql/quotes/simplequote.hpp>
#include <ql/settings.hpp>
#include <ql/termstructures/yield/flatforward.hpp>
#include <ql/termstructures/volatility/equityfx/blackconstantvol.hpp>
#include <ql/time/calendars/nullcalendar.hpp>
#include <ql/time/daycounters/actual365fixed.hpp>
#include <iomanip>
#include <iostream>

int main() {
    using namespace QuantLib;
    Date asof(8, January, 2026);
    Settings::instance().evaluationDate() = asof;
    Actual365Fixed dc;
    int side, days;
    double spot,k,r,q,sig,lambda,mu,js;
    std::cout << std::setprecision(17);
    while (std::cin >> side >> days >> spot >> k >> r >> q >> sig >> lambda >> mu >> js) {
        auto risk=Handle<YieldTermStructure>(ext::make_shared<FlatForward>(asof, r, dc));
        auto yield=Handle<YieldTermStructure>(ext::make_shared<FlatForward>(asof, q, dc));
        auto vol=Handle<BlackVolTermStructure>(ext::make_shared<BlackConstantVol>(asof, NullCalendar(),sig,dc));
        auto quote=[](double x) { return Handle<Quote>(ext::make_shared<SimpleQuote>(x)); };
        auto process=ext::make_shared<Merton76Process>(quote(spot),yield,risk,vol,quote(lambda),quote(mu),quote(js));
        VanillaOption option(ext::make_shared<PlainVanillaPayoff>(side==1 ? Option::Call : Option::Put,k),
                             ext::make_shared<EuropeanExercise>(asof+days));
        option.setPricingEngine(ext::make_shared<JumpDiffusionEngine>(process,1e-13,300));
        try {
            double p=option.NPV();
            std::cout << p << ' ' << option.delta() << ' ' << option.gamma() << ' ' << option.vega() << ' '
                      << option.theta() << ' ' << option.rho() << ' ' << option.dividendRho() << '\n';
        } catch (const std::exception& e) {
            std::cerr << e.what() << '\n';
            std::cout << "nan nan nan nan nan nan nan\n";
        }
    }
}
