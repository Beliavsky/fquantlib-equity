// Validation executable; link to the tagged QuantLib 1.44 binary. This is not part of the Fortran build.
#include <ql/exercise.hpp>
#include <ql/instruments/vanillaoption.hpp>
#include <ql/models/shortrate/onefactormodels/vasicek.hpp>
#include <ql/pricingengines/vanilla/analyticeuropeanvasicekengine.hpp>
#include <ql/processes/blackscholesprocess.hpp>
#include <ql/quotes/simplequote.hpp>
#include <ql/settings.hpp>
#include <ql/termstructures/volatility/equityfx/blackconstantvol.hpp>
#include <ql/termstructures/yield/flatforward.hpp>
#include <ql/time/daycounters/actual365fixed.hpp>
#include <ql/time/calendars/nullcalendar.hpp>
#include <cmath>
#include <iomanip>
#include <iostream>
using namespace QuantLib;

int main() {
    int days,n;
    double spot,q,r0,a,b,sigma,vol,rho,lambda;
    if (!(std::cin >> spot >> days >> q >> r0 >> a >> b >> sigma >> vol >> rho >> lambda >> n)) return 2;
    const Date date(15, January, 2025);
    const Actual365Fixed dc;
    Settings::instance().evaluationDate() = date;
    const Time T = dc.yearFraction(date, date+days);
    auto rate = Handle<YieldTermStructure>(ext::make_shared<FlatForward>(date,0.0,dc));
    auto black = Handle<BlackVolTermStructure>(ext::make_shared<BlackConstantVol>(date,NullCalendar(),vol,dc));
    // QuantLib's engine ignores its dividend curve. Map to the equivalent
    // zero-yield input with spot equal to the prepaid forward.
    auto s = Handle<Quote>(ext::make_shared<SimpleQuote>(spot*std::exp(-q*T)));
    auto model = ext::make_shared<Vasicek>(r0,a,b,sigma,lambda);
    auto process = ext::make_shared<BlackScholesMertonProcess>(s,rate,rate,black);
    auto price = ext::make_shared<AnalyticBlackVasicekEngine>(process,model,rho);
    auto ex = ext::make_shared<EuropeanExercise>(date + days);
    const auto bond = model->discount(T);
    std::cout << std::setprecision(17);
    for (int j=0;j<n;++j) {
        int side;
        double strike;
        if (!(std::cin >> side >> strike)) return 2;
        VanillaOption option(ext::make_shared<PlainVanillaPayoff>(side>0 ? Option::Call : Option::Put,strike),ex);
        option.setPricingEngine(price);
        std::cout << option.NPV() << ',' << bond << '\n';
    }
}
