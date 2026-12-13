#include <ql/experimental/models/squarerootclvmodel.hpp>
#include <ql/processes/blackscholesprocess.hpp>
#include <ql/processes/squarerootprocess.hpp>
#include <ql/quotes/simplequote.hpp>
#include <ql/settings.hpp>
#include <ql/termstructures/volatility/equityfx/blackvoltermstructure.hpp>
#include <ql/termstructures/yield/flatforward.hpp>
#include <ql/time/calendars/nullcalendar.hpp>
#include <ql/time/daycounters/actual365fixed.hpp>
#include <cmath>
#include <iomanip>
#include <iostream>

using namespace QuantLib;

class TestVol final : public BlackVolatilityTermStructure {
  public:
    TestVol(Date d, Real s, Real r, Real q, Real a, Real rho, Real phi)
      : BlackVolatilityTermStructure(d, NullCalendar(), Following, Actual365Fixed()),
        s_(s),r_(r),q_(q),a_(a),rho_(rho),phi_(phi) {}
    Date maxDate() const override { return Date::maxDate(); }
    Real minStrike() const override { return 0.; }
    Real maxStrike() const override { return 1e10; }
  protected:
    Volatility blackVolImpl(Time t, Real k) const override {
        const Real z=phi_*std::log(k/(s_*std::exp((r_-q_)*t)));
        return a_*std::sqrt(.5*(1+rho_*z+std::sqrt((z+rho_)*(z+rho_)+(1-rho_)*(1+rho_))));
    }
  private:
    Real s_,r_,q_,a_,rho_,phi_;
};

int main() {
    Date d(8, January, 2026);
    Settings::instance().evaluationDate()=d;
    int order,nm,day,np;
    double spot,r,q,a,rho,phi,kappa,theta,sigma,x0,pmin,pmax,z;
    std::cout << std::setprecision(17);
    while (std::cin >> order >> nm >> spot >> r >> q >> a >> rho >> phi >> kappa >> theta >> sigma >> x0 >> pmin >> pmax) {
        std::vector<Date> dates;
        for (int i=0;i<nm;++i) { std::cin >> day; dates.push_back(d+day); }
        auto f=Handle<Quote>(ext::make_shared<SimpleQuote>(spot));
        auto rates=Handle<YieldTermStructure>(ext::make_shared<FlatForward>(d,r,Actual365Fixed()));
        auto yields=Handle<YieldTermStructure>(ext::make_shared<FlatForward>(d,q,Actual365Fixed()));
        auto vol=Handle<BlackVolTermStructure>(ext::make_shared<TestVol>(d,spot,r,q,a,rho,phi));
        auto bs=ext::make_shared<BlackScholesMertonProcess>(f,yields,rates,vol);
        auto ou=ext::make_shared<SquareRootProcess>(theta,kappa,sigma,x0);
        SquareRootCLVModel model(bs,ou,dates,order,pmax>0 ? pmax : Null<Real>(),pmin>0 ? pmin : Null<Real>());
        auto map=model.g();
        for (const auto& date : dates) {
            const auto x=model.collocationPointsX(date);
            const auto y=model.collocationPointsY(date);
            for (int i=0;i<order;++i) std::cout<<x[i]<<' '<<y[i]<<'\n';
        }
        std::cin >> day >> np;
        const auto t=Actual365Fixed().yearFraction(d,d+day);
        for (int i=0;i<np;++i) {
            std::cin >> z;
            std::cout << map(t,z) << '\n';
        }
    }
}
