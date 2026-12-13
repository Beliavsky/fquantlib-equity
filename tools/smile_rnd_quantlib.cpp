// Compile against QuantLib 1.44. Uses the same synthetic smile as the native demo.
#include <ql/termstructures/volatility/smilesection.hpp>
#include <ql/methods/finitedifferences/utilities/smilesectionrndcalculator.hpp>
#include <cmath>
#include <iomanip>
#include <iostream>

using namespace QuantLib;
struct SyntheticSmile final: SmileSection {
    SyntheticSmile(double f,double sd,double r,double p)
        : SmileSection(1.,DayCounter(),ShiftedLognormal,0.), f(f),sd(sd),rho(r),phi(p) {}
    Real atmLevel() const override { return f; }
    Real minStrike() const override { return 0; }
    Real maxStrike() const override { return QL_MAX_REAL; }
    Volatility volatilityImpl(Rate k) const override {
        double z=phi*std::log(k/f);
        return sd*std::sqrt(.5*(1+rho*z+std::sqrt((z+rho)*(z+rho)+1-rho*rho)));
    }
    double f,sd,rho,phi;
};
int main() {
    int n,nk,nq,side;
    double f,sd,rho,phi,nstd,x;
    std::cout<<std::setprecision(17);
    while(std::cin>>f>>sd>>rho>>phi>>n>>nstd>>nk>>nq) {
        const SmileSectionRNDCalculator rnd(ext::make_shared<SyntheticSmile>(f,sd,rho,phi),n,nstd);
        for(int i=0;i<nk;++i) {
            std::cin>>x;
            std::cout<<rnd.cdf(std::log(x))<<' '<<rnd.pdf(std::log(x))/x<<'\n';
        }
        for(int i=0;i<nq;++i) {
            std::cin>>side>>x;
            std::cout<<std::exp(rnd.invcdf(side==1?1-x:x))<<'\n';
        }
    }
}
