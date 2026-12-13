// QuantLib 1.44 interpolated Kahale, from supplied call anchors.
#include <ql/termstructures/volatility/kahalesmilesection.hpp>
#include <algorithm>
#include <iomanip>
#include <iostream>
#include <utility>

using namespace QuantLib;
struct AnchorSmile final: SmileSection {
    AnchorSmile(double t,double f,double shift,std::vector<double> x,std::vector<double> v)
        : SmileSection(t,DayCounter(),ShiftedLognormal,shift), f(f), k(std::move(x)), c(std::move(v)) {}
    Real atmLevel() const override { return f; }
    Real minStrike() const override { return -shift(); }
    Real maxStrike() const override { return 1e100; }
    Real volatilityImpl(Rate) const override { return .2; }
    Real optionPrice(Rate x,Option::Type type,Real discount) const override {
        const auto j=std::lower_bound(k.begin(),k.end(),x);
        const auto i=std::min(size_t(j-k.begin()),k.size()-1);
        const auto near=(i>0 && std::abs(x-k[i-1])<std::abs(x-k[i])) ? i-1:i;
        return discount*(c[near]+(type==Option::Put ? x-f : 0.));
    }
    double f;
    std::vector<double> k,c;
};
int main() {
    double f,h,t,df,x,bid,ask;
    int n,nq,iexp,lf,rf,side;
    std::cout << std::setprecision(17);
    while (std::cin >> f >> h >> t >> df >> n >> nq >> iexp >> lf >> rf) {
        std::vector<double> k(n),c(n),money(n);
        for (int i=0;i<n;++i) { std::cin>>k[i]>>bid>>ask>>c[i]; money[i]=(k[i]+h)/(f+h); }
        std::vector<std::pair<int,double>> query(nq);
        for(auto& it:query) std::cin>>it.first>>it.second;
        try {
            auto src=ext::make_shared<AnchorSmile>(t,f,h,k,c);
            KahaleSmileSection s(src,Null<Real>(),true,iexp==1,false,money,1e-5,lf?lf:1,rf?rf:n);
            const auto [l,r]=s.coreIndices();
            std::cout<<"FIT 0 "<<l<<' '<<r<<'\n';
            for(auto [ty,kq]:query) {
                const auto type=(ty==1 ? Option::Call:Option::Put);
                std::cout<<"QUERY "<<s.optionPrice(kq,type,df)<<' '<<s.volatility(kq)<<'\n';
            }
        } catch(const std::exception& e) {
            std::cout<<"FIT 6 0 0\n";
            std::cerr<<e.what()<<'\n';
        }
    }
}
