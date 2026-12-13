// QuantLib 1.44 direct ZabrModel::fdPrice / localVolatility reference.
#include <ql/termstructures/volatility/zabr.hpp>
#include <algorithm>
#include <iomanip>
#include <iostream>

int main() {
    int n;
    double f,t,df,a,b,nu,rho,g;
    std::cout << std::setprecision(17);
    while (std::cin >> f >> t >> df >> a >> b >> nu >> rho >> g >> n) {
        std::vector<double> strikes(n);
        std::vector<int> sides(n);
        for (int i=0;i<n;++i) std::cin >> sides[i] >> strikes[i];
        try {
            const QuantLib::ZabrModel m(t,f,a,b,nu,rho,g);
            const auto values=m.fdPrice(strikes);
            const auto local=m.localVolatility(strikes);
            for (int i=0;i<n;++i) {
                double p=values[i];
                if (sides[i]<0) p+=strikes[i]-f;
                std::cout << std::max(0.,p)*df << ' ' << local[i] << '\n';
            }
        } catch(const std::exception& e) {
            std::cerr << e.what() << '\n';
            return 1;
        }
    }
}
