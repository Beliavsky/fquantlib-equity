// Build against QuantLib 1.44. Input: intervals, half-width, # other centers, then log centers.
#include <ql/methods/finitedifferences/meshers/concentrating1dmesher.hpp>
#include <iomanip>
#include <iostream>

int main() {
    using namespace QuantLib;
    Size intervals, count;
    Real width, center;
    std::cout << std::setprecision(17);
    while (std::cin >> intervals >> width >> count) {
        std::vector<std::tuple<Real, Real, bool>> points{{0.0, 0.05, false}};
        for (Size i=0; i<count; ++i) {
            if (!(std::cin >> center)) return 1;
            points.emplace_back(center, 0.05, false);
        }
        const Concentrating1dMesher mesh(-width, width, intervals+1, points, 1e-12);
        for (auto x: mesh.locations()) std::cout << x << '\n';
    }
}
