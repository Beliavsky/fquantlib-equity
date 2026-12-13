// Build with QuantLib 1.44. Input: side F K T discount alpha beta nu rho gamma.
#include <ql/termstructures/volatility/zabr.hpp>
#include <algorithm>
#include <iomanip>
#include <iostream>

int main() {
    int side;
    double f,k,t,d,a,b,n,r,g;
    std::cout << std::setprecision(17);
    while (std::cin >> side >> f >> k >> t >> d >> a >> b >> n >> r >> g) {
        try {
            const QuantLib::ZabrModel model(t,f,a,b,n,r,g);
            const auto call = model.fullFdPrice(k);
            std::cout << d*(side==1 ? call : std::max(0.0,call+k-f)) << '\n';
        } catch(const std::exception& e) {
            std::cout << "nan\n";
            std::cerr << e.what() << '\n';
        }
    }
}
