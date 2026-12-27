#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <type_traits>

#include "gray_entropy.hpp"
#include "m3_closure.hpp"

namespace radiation {

ThirdMoment thirdMoment(M3 const& u) {
    return {{u[9], u[10], u[11], u[12], u[13], u[1] - u[9] - u[12], u[14], u[15],
        u[2] - u[10] - u[14], u[3] - u[11] - u[15]}};
}

namespace gray {

template <class Real>
static FourthMoment fit(M3 const& u, bool interior, double roundoff) {
    if (u == M3{}) {
        return {};
    }
    double const energy = u[0];
    if (!(energy > 0 && std::isfinite(energy))) {
        throw std::domain_error("Invalid M3 energy");
    }
    M3 target{1};
    for (int i = 1; i < 16; ++i) {
        if (!(std::abs(u[i]) - energy <= roundoff * energy)) {
            throw std::domain_error("Invalid M3 moment");
        }
        target[i] = u[i] / energy;
    }
    FourthMoment result;
    if (beams(target, result, roundoff)) {
        if (interior) {
            throw std::domain_error("M3 beam outside the angular grid interior");
        }
    } else {
        checkAngularGrid<Rule>(target, false);
        using Solver = Entropy<3, Rule, false, Real>;
        auto const closing = [&]() {
            if constexpr (std::is_same_v<Real, double>) {
                return Solver::invert(target);
            } else {
                typename Solver::State normalized{1};
                for (int i = 1; i < 16; ++i)
                    normalized[i] = Real(u[i]) / energy;
                return Solver::invert(normalized);
            }
        }();
        constexpr int indices[] = {0, 1, 2, 3, 4, 6, 7, 10, 11};
        for (std::size_t i = 0; i < closing.size(); ++i)
            result.r[indices[i]] = closing[i];
    }
    auto& r = result.r;
    for (double& value : r) {
        value *= energy;
    }
    // Complete the symmetric tensor with the six identities R_ijkk = P_ij.
    r[5] = u[4] - r[0] - r[3];
    r[8] = u[5] - r[1] - r[6];
    r[9] = u[6] - r[2] - r[7];
    r[12] = u[7] - r[3] - r[10];
    r[13] = u[8] - r[4] - r[11];
    r[14] = u[0] - u[4] - u[7] - r[5] - r[12];
    return result;
}

FourthMoment fitM3(M3 const& u, bool interior, double roundoff) {
    return fit<double>(u, interior, roundoff);
}

}    // namespace gray

FourthMoment closeM3MeanExtended(M3 const& u) {
    return gray::fit<long double>(u, false, kMomentRoundoff<double>);
}

FourthMoment closeM3(M3 const& u, double roundoff) {
    return gray::fitM3(u, false, roundoff);
}
}    // namespace radiation
