#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <memory>
#include <vector>

#include <fftw3.h>

#include "linear_gr_fft.hpp"
#include "linear_gr_svt.hpp"

namespace linear_gr::svt::detail {
namespace {

using Complex = std::complex<double>;
using Pair = std::array<Complex, 2>;
using Base = poisson::detail::Fourier;

struct Mode {
    Pair h{}, dt{}, drive{}, startH{}, startDt{};
    std::array<Complex, 3> shift{};
};

// Plus and cross have squared Frobenius norm two. The basis is transverse
// in three spatial dimensions even for a lower-dimensional mesh.
std::array<double, 2> polarization(Position const &k, double k2, int i, int j) {
    double const r2 = k[0] * k[0] + k[1] * k[1];
    Position u{1, 0, 0}, v{0, 1, 0};
    if (r2 > 0) {
        double const r = std::sqrt(r2), q = 1 / std::sqrt(k2);
        u = {-k[1] / r, k[0] / r, 0};
        v = {-k[2] * q * u[1], k[2] * q * u[0], r * q};
    }
    return {u[i] * u[j] - v[i] * v[j], u[i] * v[j] + v[i] * u[j]};
}

constexpr int row[] = {0, 0, 0, 1, 1, 2};
constexpr int col[] = {0, 1, 2, 1, 2, 2};

} // namespace

struct Fourier::Modes {
    std::vector<Mode> data;

    // Omit the homogeneous mode and Nyquist planes. An even-grid Nyquist
    // frequency has no unique signed direction for a transverse projector.
    void project(Impl const &t, auto &&apply) {
        t.frequencies([&](auto s, auto const &k, double k2) {
            for (int d = 0; d < t.dim; ++d) {
                if (t.odd(k[d]) != k[d]) {
                    return;
                }
            }
            apply(data[s], k, k2, t.tmp[s] / double(t.real.size()));
        });
    }

    void tensor(Impl const &t, int i, int j, double scale, Pair Mode::*field) {
        double const weight = i == j ? 0.5 * scale : scale;
        project(t, [&](Mode &m, auto const &k, double k2, Complex a) {
            auto const e = polarization(k, k2, i, j);
            for (int p = 0; p < 2; ++p) {
                (m.*field)[p] += (weight * e[p]) * a;
            }
        });
    }
};

Fourier::Fourier(int dim, int width, double length)
  : Base(dim, width, length, true), modes_(std::make_unique<Modes>()) {
    modes_->data.resize(impl_->tmp.size());
}

Fourier::~Fourier() = default;

void Fourier::reset() {
    std::fill(modes_->data.begin(), modes_->data.end(), Mode{});
}

void Fourier::seed(int component, bool velocity) {
    impl_->transform();
    modes_->tensor(*impl_, row[component], col[component], 1., velocity ? &Mode::dt : &Mode::h);
}

// Reuse the transforms of S_ij and J_i from the scalar constraints.
void Fourier::stress(int i, int j) {
    Base::stress(i, j);
    if (i == 0 && j == 0) {
        for (auto &m : modes_->data) {
            m.drive = {};
            m.shift = {};
        }
    }
    modes_->tensor(*impl_, i, j, coupling, &Mode::drive);
}

void Fourier::momentum(int i) {
    Base::momentum(i);
    modes_->project(*impl_, [&](Mode &m, auto const &k, double k2, Complex a) {
        // T_0i = -J_i. Delta h_0i = +16 pi P_ij J_j.
        auto const factor = (-coupling / k2) * a;
        for (int j = 0; j < 3; ++j) {
            m.shift[j] += (double(i == j) - k[i] * k[j] / k2) * factor;
        }
    });
}

void Fourier::advance(double dt, double fraction) {
    // Only the drive is stored in source units. Apply dt before restoring
    // the units, since a finite velocity increment may have an enormous rate.
    double const unit = poisson::detail::sourceUnit(impl_->real.size());
    // Match the stage times and Shu-Osher weights of the Valencia update.
    impl_->frequencies([&](auto s, auto const &, double k2) {
        auto &m = modes_->data[s];
        if (fraction == 1) {
            m.startH = m.h;
            m.startDt = m.dt;
        }
        for (int p = 0; p < 2; ++p) {
            auto const h = m.h[p] + dt * m.dt[p];
            auto const v = m.dt[p] + unit * (dt * (m.drive[p] - (k2 / unit) * m.h[p]));
            m.h[p] = fraction == 1 ? h : m.startH[p] + fraction * (h - m.startH[p]);
            m.dt[p] = fraction == 1 ? v : m.startDt[p] + fraction * (v - m.startDt[p]);
        }
    });
}

std::span<double const> Fourier::reconstruct(Part part, int component, int axis) {
    auto &t = *impl_;
    t.tmp[0] = 0;
    t.frequencies([&](auto s, auto const &k, double k2) {
        auto const &m = modes_->data[s];
        Complex a;
        if (part == Part::shift) {
            a = m.shift[component];
        } else {
            auto const e = polarization(k, k2, row[component], col[component]);
            auto const &pair = part == Part::h ? m.h : m.dt;
            a = e[0] * pair[0] + e[1] * pair[1];
        }
        t.tmp[s] = axis < 0 ? a : k[axis] * Complex(-a.imag(), a.real());
    });
    fftw_execute(t.inverse.get());
    return t.real;
}

} // namespace linear_gr::svt::detail
