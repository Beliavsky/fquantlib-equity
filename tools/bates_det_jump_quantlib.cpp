// Deterministic-intensity reference runner for QuantLib 1.41; not linked into the Fortran package.
#include <ql/exercise.hpp>
#include <ql/instruments/vanillaoption.hpp>
#include <ql/instruments/payoffs.hpp>
#include <ql/models/equity/batesmodel.hpp>
#include <ql/pricingengines/vanilla/batesengine.hpp>
#include <ql/quotes/simplequote.hpp>
#include <ql/settings.hpp>
#include <ql/termstructures/yield/flatforward.hpp>
#include <ql/time/daycounters/actual365fixed.hpp>
#include <iomanip>
#include <iostream>

int main() {
    using namespace QuantLib;
    const Date valuation(15, March, 2025);
    Settings::instance().evaluationDate() = valuation;
    const Actual365Fixed dc;
    std::cout << "strip,row,price\n" << std::setprecision(17);
    int law, n, days, strip=0;
    double s, r, q, v, kappa, theta, sigma, rho, lambda, decay, long_run, j1, j2, p;
    while (std::cin >> law >> n >> s >> days >> r >> q >> v >> kappa >> theta >> sigma >> rho
                    >> lambda >> decay >> long_run >> j1 >> j2 >> p) {
        Handle<Quote> spot(ext::make_shared<SimpleQuote>(s));
        Handle<YieldTermStructure> rate(ext::make_shared<FlatForward>(valuation,r,dc));
        Handle<YieldTermStructure> dividend(ext::make_shared<FlatForward>(valuation,q,dc));
        ext::shared_ptr<PricingEngine> engine;
        if (law==0) {
            auto process=ext::make_shared<BatesProcess>(rate,dividend,spot,v,kappa,theta,sigma,rho,lambda,j1,j2);
            auto model=ext::make_shared<BatesDetJumpModel>(process,decay,long_run);
            engine=ext::make_shared<BatesDetJumpEngine>(model,1.e-10,200000);
        } else if (law==1) {
            auto process=ext::make_shared<HestonProcess>(rate,dividend,spot,v,kappa,theta,sigma,rho);
            auto model=ext::make_shared<BatesDoubleExpDetJumpModel>(process,lambda,j1,j2,p,decay,long_run);
            engine=ext::make_shared<BatesDoubleExpDetJumpEngine>(model,1.e-10,200000);
        } else {
            return 3;
        }
        auto exercise=ext::make_shared<EuropeanExercise>(valuation+days);
        ++strip;
        for (int i=1; i<=n; ++i) {
            int side;
            double strike;
            if (!(std::cin >> side >> strike)) return 2;
            auto payoff=ext::make_shared<PlainVanillaPayoff>(side==1 ? Option::Call : Option::Put,strike);
            VanillaOption option(payoff,exercise);
            option.setPricingEngine(engine);
            std::cout << strip << ',' << i << ',' << option.NPV() << '\n';
        }
    }
    return std::cin.eof() ? 0 : 1;
}
