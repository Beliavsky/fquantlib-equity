// Optional numerical reference driver for QuantLib 1.44.
#include <ql/instruments/varianceswap.hpp>
#include <ql/pricingengines/forward/replicatingvarianceswapengine.hpp>
#include <ql/processes/blackscholesprocess.hpp>
#include <ql/quotes/simplequote.hpp>
#include <ql/settings.hpp>
#include <ql/termstructures/volatility/equityfx/blackvariancecurve.hpp>
#include <ql/termstructures/volatility/equityfx/blackvariancesurface.hpp>
#include <ql/termstructures/yield/flatforward.hpp>
#include <ql/time/calendars/nullcalendar.hpp>
#include <ql/time/daycounters/actual365fixed.hpp>
#include <iomanip>
#include <iostream>
#include <vector>

using namespace QuantLib;

int main() {
    const Date today(8, January, 2026);
    Settings::instance().evaluationDate() = today;
    const Actual365Fixed dc;
    double spot, r, q, dk, varstrike, notional;
    int days, np, nc;
    std::cout << std::setprecision(17);
    while (std::cin >> spot >> r >> q >> days >> dk >> varstrike >> notional >> np >> nc) {
        const Date maturity = today + days;
        std::vector<Real> ps(np), cs(nc), strikes;
        std::vector<Volatility> vols;
        double vol;
        for (auto& k : ps) {
            std::cin >> k >> vol;
            strikes.push_back(k);
            vols.push_back(vol);
        }
        for (auto& k : cs) {
            std::cin >> k >> vol;
            if (k == ps.back()) continue;
            strikes.push_back(k);
            vols.push_back(vol);
        }
        RelinkableHandle<BlackVolTermStructure> surface;
        if (strikes.size() == 1) {
            surface.linkTo(ext::make_shared<BlackVarianceCurve>(today, std::vector<Date>{maturity}, vols, dc));
        } else {
            Matrix m(strikes.size(), 1);
            for (Size i = 0; i < strikes.size(); ++i) m[i][0] = vols[i];
            surface.linkTo(ext::make_shared<BlackVarianceSurface>(
                today, NullCalendar(), std::vector<Date>{maturity}, strikes, m, dc));
        }
        auto process = ext::make_shared<BlackScholesMertonProcess>(
            Handle<Quote>(ext::make_shared<SimpleQuote>(spot)),
            Handle<YieldTermStructure>(ext::make_shared<FlatForward>(today, q, dc)),
            Handle<YieldTermStructure>(ext::make_shared<FlatForward>(today, r, dc)),
            surface);
        VarianceSwap swap(notional > 0 ? Position::Long : Position::Short, varstrike,
            std::abs(notional), today, maturity);
        swap.setPricingEngine(ext::make_shared<ReplicatingVarianceSwapEngine>(process, dk, cs, ps));
        std::cout << swap.variance() << ' ' << swap.NPV() << '\n';
    }
}
