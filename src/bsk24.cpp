#include <algorithm>
#include <cmath>
#include <iterator>
#include <stdexcept>

#include "bsk24.hpp"

namespace valencia {
namespace {

struct Segment {
    double rho, ratio, epsilon, slope; // P/rho and d log(P/rho)/d log(rho)

    constexpr double hMinusOne() const {
        return epsilon + ratio;
    }
};

constexpr Segment table[] = {
#include "bsk24_segments.inc"
};

// The surface extension shares the first interval's slope. At interior
// knots take the right derivative, at the last knot the left derivative.
Segment const &segment(double x, auto key) {
    return *std::prev(std::upper_bound(std::begin(table) + 1, std::end(table), x,
        [&](double value, Segment const &s) { return value < key(s); }));
}

} // namespace

double maxDensity() {
    return std::rbegin(table)->rho;
}

Cold cold(double rho) {
    if (!(rho >= 0 && rho <= maxDensity())) {
        throw std::domain_error("Density outside causal BSk24 range");
    }
    if (rho == 0) {
        return {};
    }
    auto const &s = segment(rho, [](Segment const &v) { return v.rho; });
    double const ratio = s.ratio * std::pow(rho / s.rho, s.slope);
    // Integrate d epsilon = P d rho / rho^2 exactly on each power law.
    double const epsilon = rho < table->rho ? ratio / s.slope
        : s.epsilon + (ratio - s.ratio) / s.slope;
    return {rho * ratio, epsilon, (1 + s.slope) * ratio};
}

double densityFromLogH(double logH) {
    auto const &end = *std::rbegin(table);
    if (!(logH >= 0 && logH <= std::log1p(end.hMinusOne()))) {
        throw std::domain_error("Enthalpy outside causal BSk24 range");
    }
    double const h = std::expm1(logH);
    if (h < table->hMinusOne()) {
        return table->rho * std::pow(h / table->hMinusOne(), 1 / table->slope);
    }
    auto const &s = segment(h, [](Segment const &v) { return v.hMinusOne(); });
    double const delta = (h - s.hMinusOne()) * s.slope / ((1 + s.slope) * s.ratio);
    return std::min(end.rho, s.rho * std::pow(1 + delta, 1 / s.slope));
}

} // namespace valencia
