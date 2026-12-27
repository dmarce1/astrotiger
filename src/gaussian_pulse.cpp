#include <array>
#include <cmath>
#include <numbers>

#include "gaussian_pulse.hpp"
#include "opacities.hpp"

namespace problems {
namespace {

    constexpr double kSigma = 0.05;
    constexpr double kBackground = 1e-4;
    constexpr double kFundamental = 2 * std::numbers::pi;
    constexpr double kDamping = kGaussianOpacities.chi / 2;
    static_assert(kGaussianOpacities.kappa == 0);
    static_assert(kFundamental * kFundamental / 3 > kDamping * kDamping);

    double offset(double x) {
        return x - std::floor(x) - 0.5;
    }

}    // namespace

double GaussianPulse::energy(double const x) {
    // Other periodic images contribute at most exp(-50), below a background ulp.
    double const r = offset(x) / kSigma;
    return kBackground + std::exp(-0.5 * r * r);
}

GaussianPulse::GaussianPulse(double const t, double const dx) {
    // Integer period averages have no oscillatory modes. Once the
    // exponential rounds to zero, even forming the phases risks overflow.
    if ((dx > 0 && dx == std::floor(dx)) || t > 750 / kDamping) {
        cosine_.fill(0.);
        sine_.fill(0.);
        return;
    }
    // E_tt + chi E_t = E_xx/3, E_t(x,0) = 0. Each nonconstant mode is
    // underdamped. The matching sine amplitude of F follows from F_x = -E_t.
    double const scale = 2 * kSigma * std::sqrt(kFundamental) * std::exp(-kDamping * t);
    for (int i = 0; i < kModes; ++i) {
        double const k = (i + 1) * kFundamental;
        double const omega = std::sqrt(k * k / 3 - kDamping * kDamping);
        double const halfWidth = 0.5 * k * dx;
        double const average = halfWidth == 0 ? 1 : std::sin(halfWidth) / halfWidth;
        double const amplitude = scale * average * std::exp(-0.5 * kSigma * kSigma * k * k);
        double const phase = omega * t;
        double const s = std::sin(phase) / omega;
        cosine_[i] = amplitude * std::fma(kDamping, s, std::cos(phase));
        sine_[i] = amplitude * (k / 3) * s;
    }
}

std::array<double, 2> GaussianPulse::operator()(double const x) const {
    // Clenshaw summation for cosine and sine series with the same phase.
    double const phase = kFundamental * offset(x);
    double const c = std::cos(phase);
    double const twiceCosine = 2 * c;
    double e1 = 0, e2 = 0, f1 = 0, f2 = 0;
    for (int i = kModes - 1; i >= 0; --i) {
        double const e = std::fma(twiceCosine, e1, cosine_[i] - e2);
        double const f = std::fma(twiceCosine, f1, sine_[i] - f2);
        e2 = e1;
        e1 = e;
        f2 = f1;
        f1 = f;
    }
    double const mean = kBackground + kSigma * std::sqrt(kFundamental);
    return {mean + std::fma(c, e1, -e2), std::sin(phase) * f1};
}

std::array<double, 2> GaussianPulse::exact(double const x, double const t) {
    return GaussianPulse(t)(x);
}

}    // namespace problems
