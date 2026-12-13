// Optional independent QuantLib v1.41 engine reference; not a native dependency.
#include <ql/instruments/vanillaoption.hpp>
#include <ql/instruments/payoffs.hpp>
#include <ql/exercise.hpp>
#include <ql/models/equity/hestonmodel.hpp>
#include <ql/pricingengines/vanilla/hestonexpansionengine.hpp>
#include <ql/quotes/simplequote.hpp>
#include <ql/settings.hpp>
#include <ql/termstructures/yield/flatforward.hpp>
#include <ql/time/daycounters/actual365fixed.hpp>
#include <cmath>
#include <iomanip>
#include <iostream>
using namespace QuantLib;

int main() {
    const Date today(2, January, 2024);
    Settings::instance().evaluationDate() = today;
    int n;
    Real s,t,r,q,v0,kappa,theta,sigma,rho;
    std::cout << "side,strike,lpp2,lpp3,forde\n" << std::setprecision(17);
    while (std::cin >> n >> s >> t >> r >> q >> v0 >> kappa >> theta >> sigma >> rho) {
        Handle<YieldTermStructure> rate(ext::make_shared<FlatForward>(today, r, Actual365Fixed()));
        Handle<YieldTermStructure> yield(ext::make_shared<FlatForward>(today, q, Actual365Fixed()));
        auto process = ext::make_shared<HestonProcess>(rate, yield,
            Handle<Quote>(ext::make_shared<SimpleQuote>(s)), v0,kappa,theta,sigma,rho);
        auto model = ext::make_shared<HestonModel>(process);
        auto maturity = ext::make_shared<EuropeanExercise>(today + std::lround(365*t));
        auto e2 = ext::make_shared<HestonExpansionEngine>(model,HestonExpansionEngine::LPP2);
        auto e3 = ext::make_shared<HestonExpansionEngine>(model,HestonExpansionEngine::LPP3);
        auto ef = ext::make_shared<HestonExpansionEngine>(model,HestonExpansionEngine::Forde);
        for (int i=0;i<n;++i) {
            int side;
            Real k;
            if (!(std::cin >> side >> k)) return 1;
            auto payoff = ext::make_shared<PlainVanillaPayoff>(side == 1 ? Option::Call : Option::Put, k);
            VanillaOption option(payoff,maturity);
            std::cout << side << ',' << k;
            for (auto engine: {e2,e3,ef}) {
                option.setPricingEngine(engine);
                std::cout << ',' << option.NPV();
            }
            std::cout << '\n';
        }
    }
}
