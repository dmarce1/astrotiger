// Poisson-gauge scalar, vector and tensor sectors of linearized gravity.
// Flanagan & Hughes, gr-qc/0501041, Eqs. (2.62)-(2.65). Theta = -2 Psi.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <span>

#include "linear_gr_poisson_dg.hpp"
#include "linear_gr_valencia.hpp"

namespace linear_gr::svt {

using Parameters = poisson::Parameters;
using Spatial = std::array<double, 6>; // xx, xy, xz, yy, yz, zz

// Nodal reconstruction for Valencia. The independent radiative data live
// in two Fourier amplitudes and their time derivatives per wave vector.
struct Geometry {
    double phi{}, psi{};
    Position shift{}; // covariant h_0i
    Spatial h{}, dt{}; // transverse-traceless h_ij and d_t h_ij
};

struct State {
    Geometry geometry;
    valencia::Conserved fluid{};
};

template <int D>
struct Derivatives : poisson::Derivatives<D> {
    std::array<Position, D> shift{};
    std::array<Spatial, D> h{};
};

namespace detail {

// The existing ADM conversion takes trace-reversed perturbations. Use it
// only for the algebraic metric split, without invoking harmonic evolution.
inline Tensor reversed(double phi, double psi, Position const &shift, Spatial const &h) {
    Tensor t{-2 * phi, shift[0], shift[1], shift[2],
        h[0] - 2 * psi, h[1], h[2], h[3] - 2 * psi, h[4], h[5] - 2 * psi};
    return reverseTrace(t);
}

class Fourier : public poisson::detail::Fourier {
    struct Modes;
    std::unique_ptr<Modes> modes_;

public:
    Fourier(int dim, int width, double length);
    ~Fourier();
    void reset();
    void seed(int component, bool velocity);
    void stress(int i, int j);
    void momentum(int i);
    void advance(double dt, double fraction);
    enum class Part { shift, h, dt };
    std::span<double const> reconstruct(Part part, int component, int axis = -1);
};

} // namespace detail

struct Metric {
    fo_ccz4::State operator()(Geometry const &u) const {
        linear_gr::State g;
        g.h = detail::reversed(u.phi, u.psi, u.shift, u.h);
        return hydro::Coupled::MetricOnly{}(g);
    }
    static void validate(Geometry const &u) {
        poisson::Metric::validate({u.phi, u.psi});
        Metric{}(u); // checks positive definiteness including the tensor
        for (double a : u.dt) {
            if (!std::isfinite(a)) {
                throw std::domain_error("Nonfinite tensor velocity");
            }
        }
    }
};

template <int D>
fo_ccz4::State slice(Geometry const &u, Derivatives<D> const &du) {
    linear_gr::State g;
    g.h = detail::reversed(u.phi, u.psi, u.shift, u.h);
    // Only d_t gamma_ij enters K_ij, so d_t Phi and d_t beta_i are unnecessary.
    g.pi = detail::reversed(0., du.psiTime, {}, u.dt);
    for (int d = 0; d < D; ++d) {
        g.phi[d] = detail::reversed(du.phi[d], du.psi[d], du.shift[d], du.h[d]);
    }
    return hydro::slice(g);
}

template <int D, int N>
class Solver : public poisson::Solver<D, N, detail::Fourier> {
    using Base = poisson::Solver<D, N, detail::Fourier>;
    using Base::fft_;
    using Part = detail::Fourier::Part;

    void extract(Part part, int component, int axis, auto &&write) {
        this->template transfer<false>(fft_.reconstruct(part, component, axis), write);
    }

    void reconstructWaves(auto &cells, auto &gradients) {
        for (int f = 0; f < 6; ++f) {
            extract(Part::h, f, -1, [&](auto c, int p, double a) {
                cells[c][p].geometry.h[f] = a;
            });
            extract(Part::dt, f, -1, [&](auto c, int p, double a) {
                cells[c][p].geometry.dt[f] = a;
            });
            for (int d = 0; d < D; ++d) {
                extract(Part::h, f, d, [&](auto c, int p, double a) {
                    gradients[c][p].h[d][f] = a;
                });
            }
        }
    }

public:
    using Base::Base;
    using Node = State;
    using Slice = Metric;
    using Gradient = Derivatives<D>;
    static constexpr bool waves = true;

    static double volume(Geometry const &u) {
        auto g = u.h;
        for (int i : {0, 3, 5}) {
            g[i] += 1 - 2 * u.psi;
        }
        return std::sqrt(fo_ccz4::Metric(g).det);
    }

    static double speed(Geometry const &u) {
        auto const g = Metric{}(u);
        fo_ccz4::Metric const spatial(g);
        double const lapse = std::exp(g[fo_ccz4::logAlpha]);
        double bound = 1.;
        for (int d = 0; d < D; ++d) {
            bound = std::max(bound, std::abs(g[fo_ccz4::beta + d]) +
                lapse * std::sqrt(spatial.inv[d][d]));
        }
        return bound;
    }

    // Project both pieces of the initial wave data. Project only once,
    // so repeated subcell interpolation cannot damp freely traveling waves.
    void initialize(auto &cells, auto &gradients) {
        fft_.reset();
        for (bool velocity : {false, true}) {
            for (int f = 0; f < 6; ++f) {
                this->template transfer<true>(fft_.input(), [&](auto c, int p) {
                    auto const &u = cells[c][p].geometry;
                    return velocity ? u.dt[f] : u.h[f];
                });
                fft_.seed(f, velocity);
            }
        }
        reconstructWaves(cells, gradients);
    }

    void advance(double dt, double fraction, auto &cells, auto &gradients) {
        fft_.advance(dt, fraction);
        reconstructWaves(cells, gradients);
    }

    template <bool energyOnly = false>
    void solve(auto &&matter, auto &&field, auto &&derivative) {
        Base::template solve<energyOnly>(matter, field, derivative);
        if constexpr (!energyOnly) {
            double const unit = poisson::detail::sourceUnit(fft_.input().size());
            for (int i = 0; i < 3; ++i) {
                extract(Part::shift, i, -1, [&](auto c, int p, double a) {
                    field(c, p).shift[i] = unit * a;
                });
                for (int d = 0; d < D; ++d) {
                    extract(Part::shift, i, d, [&](auto c, int p, double a) {
                        derivative(c, p).shift[d][i] = unit * a;
                    });
                }
            }
        }
    }
};

template <int D, int N>
using Dg = poisson::Dg<D, N, Solver<D, N>>;

} // namespace linear_gr::svt
