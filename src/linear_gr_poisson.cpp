#include <algorithm>
#include <numbers>
#include <stdexcept>

#ifdef OCTOII_POISSON_FFTW
#include "linear_gr_fft.hpp"
#endif
#include "linear_gr_poisson.hpp"

namespace linear_gr::poisson::detail {

#ifdef OCTOII_POISSON_FFTW

Fourier::Fourier(int dimensions, int width, double length, bool planeFft) {
    if (dimensions > 1 || planeFft) {
        impl_ = std::make_unique<Impl>(dimensions, width, length);
    }
}

std::span<double> Fourier::input() {
    return impl_->real;
}

void Fourier::energy() {
    auto &t = *impl_;
    t.transform();
    double const factor = -4 * std::numbers::pi / t.real.size();
    t.frequencies([&](auto s, auto const &, double k2) {
        t.modes[psi][s] = t.modes[phi][s] = (factor / k2) * t.tmp[s];
        t.modes[psiTime][s] = 0;
    });
}

void Fourier::stress(int i, int j) {
    auto &t = *impl_;
    t.transform();
    double const factor = -4 * std::numbers::pi / t.real.size();
    t.frequencies([&](auto s, auto const &k, double k2) {
        double const project = i == j ? 1 - 3 * k[i] * k[i] / k2 :
            -6 * t.odd(k[i]) * t.odd(k[j]) / k2;
        t.modes[phi][s] += (factor / k2 * project) * t.tmp[s];
    });
}

void Fourier::momentum(int i) {
    auto &t = *impl_;
    t.transform();
    double const factor = 4 * std::numbers::pi / t.real.size();
    t.frequencies([&](auto s, auto const &k, double k2) {
        auto const a = t.tmp[s];
        t.modes[psiTime][s] += (factor * t.odd(k[i]) / k2) * Impl::Complex(-a.imag(), a.real());
    });
}

std::span<double const> Fourier::output(Field field, int derivative) {
    auto &t = *impl_;
    t.tmp[0] = 0;
    if (derivative < 0) {
        std::copy(t.modes[field].begin(), t.modes[field].end(), t.tmp.begin());
    } else {
        t.frequencies([&](auto s, auto const &k, double) {
            auto const a = t.modes[field][s];
            t.tmp[s] = t.odd(k[derivative]) * Impl::Complex(-a.imag(), a.real());
        });
    }
    fftw_execute(t.inverse.get());
    return t.real;
}

#else

struct Fourier::Impl {};

[[noreturn]] static void unavailable() {
    throw std::runtime_error("Multidimensional scalar gravity requires local FFTW3");
}

Fourier::Fourier(int dimensions, int, double, bool planeFft) {
    if (dimensions != 1 || planeFft) {
        unavailable();
    }
}

std::span<double> Fourier::input() { unavailable(); }
void Fourier::energy() { unavailable(); }
void Fourier::stress(int, int) { unavailable(); }
void Fourier::momentum(int) { unavailable(); }
std::span<double const> Fourier::output(Field, int) { unavailable(); }

#endif

Fourier::~Fourier() = default;

} // namespace linear_gr::poisson::detail
