// Scalar sector of linearized GR in Poisson gauge, (-+++), G=c=1.
// Hwang & Noh, arXiv:1610.05662, Eqs. (7),(10),(11), opposite potential signs.
#pragma once

#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <limits>
#include <memory>
#include <numbers>
#include <numeric>
#include <span>
#include <stdexcept>
#include <type_traits>

#include "valencia_coupled.hpp"

namespace linear_gr::poisson {

struct Potentials {
    double phi{}, psi{};
};

struct State {
    Potentials geometry;
    valencia::Conserved fluid{};
};
static_assert(sizeof(State) == 7 * sizeof(double));

template <int D>
struct Derivatives {
    std::array<double, D> phi{}, psi{};
    double psiTime{};
};

struct Metric {
    static void validate(Potentials u) {
        if (!(std::isfinite(u.phi) && std::isfinite(u.psi) && 1 + 2 * u.phi > 0 &&
                1 - 2 * u.psi > 0)) {
            throw std::domain_error("Poisson gauge requires finite, positive lapse and spatial metric");
        }
    }

    fo_ccz4::State operator()(Potentials u) const {
        validate(u);
        auto g = fo_ccz4::minkowski();
        g[fo_ccz4::logAlpha] = 0.5 * std::log1p(2 * u.phi);
        g[fo_ccz4::logPhi] = -0.5 * std::log1p(-2 * u.psi);
        return g;
    }
};

template <int D>
fo_ccz4::State slice(Potentials u, Derivatives<D> const &du) {
    auto g = Metric{}(u);
    double const a2 = 1 + 2 * u.phi, b = 1 - 2 * u.psi;
    for (int i = 0; i < D; ++i) {
        g[fo_ccz4::A + i] = du.phi[i] / a2;
        g[fo_ccz4::P + i] = du.psi[i] / b;
    }
    // Shift and trace-free extrinsic curvature vanish. The momentum constraint
    // supplies d_t Psi, so no extra gravitational field is evolved.
    g[fo_ccz4::K] = 3 * du.psiTime / (std::sqrt(a2) * b);
    return g;
}

namespace detail {

// The isotropic pressure cancels from tr(S) - 3 Delta^-1 d_i d_j S^i_j.
// The remaining stress is the outer product of momentum and velocity.
struct Matter {
    double energy;
    valencia::Vector momentum, velocity;

    Matter scaled(double factor) const {
        return {factor * energy,
            {factor * momentum[0], factor * momentum[1], factor * momentum[2]}, velocity};
    }

    double stress(int i, int j) const {
        return momentum[i] * velocity[j];
    }
};

// The mean and the unnormalized forward FFT sum up to count samples.
// Leave another eight bits for differences, projections and 16 pi. Scaling
// by powers of two preserves the reduction order and normal significands.
inline double sourceUnit(std::size_t count) {
    return 256. * std::bit_ceil(count);
}

// Multiple right-hand sides share a single local real transform pair.
// A null transform is sufficient for plane symmetry.
class Fourier {
protected:
    struct Impl;
    std::unique_ptr<Impl> impl_;

public:
    Fourier(int dimensions, int width, double length, bool planeFft = false);
    ~Fourier();
    std::span<double> input();
    void energy();
    void stress(int i, int j);
    void momentum(int i);
    enum Field { phi, psi, psiTime };
    std::span<double const> output(Field field, int derivative = -1);
};

template <int N>
inline constexpr auto rule = N == 1 ? Quadrature::gaussLegendre : Quadrature::gaussLobatto;

// Integrate the interpolating Lagrange basis on the unit cell once and
// twice. The extra row gives the outgoing trace even for a single FV node.
template <int N>
struct Integrals {
    using Space = DgNodal<double, 1, N, rule<N>>;
    std::array<std::array<double, N>, N + 1> first{}, second{};

    constexpr Integrals() {
        for (int i = 0; i < N; ++i) {
            std::array<long double, N> a{1};
            int degree = 0;
            for (int j = 0; j < N; ++j) {
                if (i == j) {
                    continue;
                }
                long double const xj = (1.L + Space::nodes[j]) / 2;
                long double const dx = (Space::nodes[i] - Space::nodes[j]) / 2.L;
                for (int k = ++degree; k >= 0; --k) {
                    a[k] = ((k ? a[k - 1] : 0.L) - xj * a[k]) / dx;
                }
            }
            for (int p = 0; p <= N; ++p) {
                long double const x = p == N ? 1 : (1.L + Space::nodes[p]) / 2;
                long double b = 0, c = 0;
                for (int k = N - 1; k >= 0; --k) {
                    b = x * (b + a[k] / (k + 1));
                    c = x * (c + a[k] / ((k + 1) * (k + 2)));
                }
                first[p][i] = b;
                second[p][i] = x * c;
            }
        }
    }
};

// Only Psi enters the density iteration. Use its output slots to hold
// undensitized energies until the mean is known, avoiding a second recovery.
template <int N>
void linePsi(int cells, double length, auto const &matter, auto &&field) {
    using Space = typename Integrals<N>::Space;
    static constexpr Integrals<N> integral{};
    double const unit = sourceUnit(cells), scale = 1 / unit;
    double initial = 0, mean = 0;
    for (int i = 0; i < cells; ++i) {
        std::array<double, N> energy;
        for (int p = 0; p < N; ++p) {
            energy[p] = scale * matter(i, p).energy;
        }
        if (i == 0) {
            initial = energy[0];
        }
        for (int p = 0; p < N; ++p) {
            mean += 0.5 * Space::weights[p] * (energy[p] - initial);
            field(i, p).psi = energy[p];
        }
    }
    mean = initial + mean / cells;

    double const dx = length / cells;
    double slope = 0, value = 0, offset = 0;
    for (int i = 0; i < cells; ++i) {
        std::array<double, N> load;
        for (int p = 0; p < N; ++p) {
            load[p] = 4 * std::numbers::pi * dx * (field(i, p).psi - mean);
        }
        auto potential = [&](int p, double x) {
            double u = value + dx * x * slope;
            for (int k = 0; k < N; ++k) {
                u = std::fma(dx * integral.second[p][k], load[k], u);
            }
            return u;
        };
        for (int p = 0; p < N; ++p) {
            double const u = potential(p, 0.5 * (1 + Space::nodes[p]));
            offset += (0.5 * Space::weights[p] / cells) * u;
            field(i, p).psi = u;
        }
        // Lobatto includes the right trace. A single FV node is a midpoint.
        if constexpr (N == 1) {
            value = potential(N, 1.);
        } else {
            static_assert(Space::nodes[N - 1] == 1.);
            value = field(i, N - 1).psi;
        }
        // Only the outgoing slope is needed to seed the next cell.
        for (int k = 0; k < N; ++k) {
            slope = std::fma(integral.first[N][k], load[k], slope);
        }
    }
    for (int i = 0; i < cells; ++i) {
        for (int p = 0; p < N; ++p) {
            double const x = (i + 0.5 * (1 + Space::nodes[p])) / cells - 0.5;
            auto &psi = field(i, p).psi;
            psi = unit * (psi - (offset + x * value));
        }
    }
}

// For a single spatial dimension, integrate all three scalar constraints
// together. The integration constants enforce periodicity and zero means.
template <int N>
void line(int cells, double length, auto const &matter, auto &&field, auto &&derivative) {
    static constexpr Integrals<N> integral{};
    using Space = typename Integrals<N>::Space;
    using Triple = std::array<double, 3>;
    double const unit = sourceUnit(cells), scale = 1 / unit;
    auto source = [scale](Matter const &input) -> Triple {
        auto const m = input.scaled(scale);
        return {m.energy - 2 * m.stress(0, 0) + m.stress(1, 1) + m.stress(2, 2),
            m.energy, -m.momentum[0]};
    };
    Triple mean{}, initial = source(matter(0, 0));
    for (int i = 0; i < cells; ++i) {
        for (int p = 0; p < N; ++p) {
            auto const a = source(matter(i, p));
            for (int j = 0; j < 3; ++j) {
                mean[j] += 0.5 * Space::weights[p] * (a[j] - initial[j]);
            }
        }
    }
    for (int j = 0; j < 3; ++j) {
        mean[j] = initial[j] + mean[j] / cells;
    }
    double const dx = length / cells;
    Triple slope{};
    double meanTime = 0;
    Potentials value{}, offset{};
    for (int i = 0; i < cells; ++i) {
        std::array<Triple, N> load;
        for (int p = 0; p < N; ++p) {
            auto const a = source(matter(i, p));
            for (int j = 0; j < 3; ++j) {
                load[p][j] = 4 * std::numbers::pi * dx * (a[j] - mean[j]);
            }
        }
        for (int p = 0; p <= N; ++p) {
            auto v = slope;
            double const x = p == N ? 1 : 0.5 * (1 + Space::nodes[p]);
            Potentials u{value.phi + dx * x * slope[0], value.psi + dx * x * slope[1]};
            for (int k = 0; k < N; ++k) {
                for (int j = 0; j < 3; ++j) {
                    v[j] = std::fma(integral.first[p][k], load[k][j], v[j]);
                }
                double const w = dx * integral.second[p][k];
                u.phi = std::fma(w, load[k][0], u.phi);
                u.psi = std::fma(w, load[k][1], u.psi);
            }
            if (p == N) {
                value = u;
                slope = v;
            } else {
                double const w = 0.5 * Space::weights[p] / cells;
                meanTime += w * v[2];
                offset.phi += w * u.phi;
                offset.psi += w * u.psi;
                field(i, p) = u;
                derivative(i, p) = Derivatives<1>{{v[0]}, {v[1]}, v[2]};
            }
        }
    }
    // Remove the affine drift before choosing the constant of integration.
    for (int i = 0; i < cells; ++i) {
        for (int p = 0; p < N; ++p) {
            double const x = (i + 0.5 * (1 + Space::nodes[p])) / cells - 0.5;
            auto &f = field(i, p);
            auto &g = derivative(i, p);
            f.phi = unit * (f.phi - (offset.phi + x * value.phi));
            f.psi = unit * (f.psi - (offset.psi + x * value.psi));
            g.phi[0] = unit * (g.phi[0] - value.phi / length);
            g.psi[0] = unit * (g.psi[0] - value.psi / length);
            g.psiTime = unit * (g.psiTime - meanTime);
        }
    }
}

} // namespace detail

// Cells and tensor nodes both have their last coordinate contiguous.
// Input is consumed before any output is written to the corresponding cell.
template <int D, int N, class F = detail::Fourier>
class Solver {
protected:
    static constexpr bool scalar = std::is_same_v<F, detail::Fourier>;
    static_assert(D >= 1 && D <= 3 && N >= 1 && N <= 4);
    using Space = DgNodal<double, D, N, detail::rule<N>>;
    static constexpr int points = kSquareSize<D, N>;
    int cells_;
    double length_;
    F fft_;

    static int width(int cells, double length) {
        if (cells <= 0 || cells > std::numeric_limits<int>::max() / N ||
            !(length > 0 && std::isfinite(length))) {
            throw std::invalid_argument("Invalid periodic Poisson mesh");
        }
        return cells * N;
    }

    // Convert between tensor-product DG nodes and uniform subcell averages
    // before and after the Fourier solve. This preserves each element mean.
    template <bool forward>
    void transfer(auto mesh, auto &&nodeValue) const {
        std::size_t const count = mesh.size() / points;
        for (std::size_t cell = 0; cell < count; ++cell) {
            std::array<double, points> data{};
            if constexpr (forward) {
                for (int p = 0; p < points; ++p) {
                    data[p] = nodeValue(cell, p);
                }
                data = Space::toSubcell(data);
            }
            std::size_t corner = 0, stride = 1;
            auto c = cell;
            for (int d = 0; d < D; ++d) {
                corner += (c % cells_) * N * stride;
                stride *= N * cells_;
                c /= cells_;
            }
            for (int p = 0; p < points; ++p) {
                auto index = corner;
                int node = p;
                stride = 1;
                for (int d = 0; d < D; ++d) {
                    index += (node % N) * stride;
                    stride *= N * cells_;
                    node /= N;
                }
                if constexpr (forward) {
                    mesh[index] = data[p];
                } else {
                    data[p] = mesh[index];
                }
            }
            if constexpr (!forward) {
                data = Space::fromSubcell(data);
                for (int p = 0; p < points; ++p) {
                    nodeValue(cell, p, data[p]);
                }
            }
        }
    }

public:
    Solver(int cells, double length)
      : cells_(cells), length_(length), fft_(D, width(cells, length), length) {}

    // matter(cell,p) supplies undensitized Eulerian moments. field and
    // derivative return references into caller-owned output buffers.
    // The energy-only solve writes only field(cell,p).psi in every dimension.
    template <bool energyOnly = false>
    void solve(auto &&matter, auto &&field, auto &&derivative) {
        if constexpr (scalar && D == 1 && energyOnly) {
            detail::linePsi<N>(cells_, length_, matter, field);
        } else if constexpr (scalar && D == 1) {
            detail::line<N>(cells_, length_, matter, field, derivative);
        } else {
            double const unit = detail::sourceUnit(fft_.input().size()), scale = 1 / unit;
            auto fill = [&](auto select) {
                double const origin = select(matter(0, 0).scaled(scale));
                transfer<true>(fft_.input(), [&](auto c, int p) {
                    return select(matter(c, p).scaled(scale)) - origin;
                });
            };
            fill([](auto const &m) { return m.energy; });
            fft_.energy();
            auto extract = [&](typename F::Field f, int axis, auto write) {
                transfer<false>(fft_.output(f, axis), [&](auto i, int p, double v) {
                    write(i, p, unit * v);
                });
            };
            extract(F::psi, -1, [&](auto i, int p, double v) { field(i, p).psi = v; });
            if constexpr (energyOnly) {
                return;
            }
            for (int i = 0; i < 3; ++i) {
                for (int j = i; j < 3; ++j) {
                    if (scalar && i != j && j >= D) {
                        continue;
                    }
                    fill([&](auto const &m) {
                        if constexpr (!scalar) {
                            // h_TT makes the mixed-index kinetic stress nonsymmetric.
                            if (i != j) {
                                // Each product may be finite even when their sum overflows.
                                return std::midpoint(m.stress(i, j), m.stress(j, i));
                            }
                        }
                        return m.stress(i, j);
                    });
                    fft_.stress(i, j);
                }
                if (!scalar || i < D) {
                    fill([&](auto const &m) { return m.momentum[i]; });
                    fft_.momentum(i);
                }
            }
            extract(F::phi, -1, [&](auto i, int p, double v) { field(i, p).phi = v; });
            extract(F::psiTime, -1, [&](auto i, int p, double v) { derivative(i, p).psiTime = v; });
            for (int d = 0; d < D; ++d) {
                extract(F::phi, d, [&](auto i, int p, double v) { derivative(i, p).phi[d] = v; });
                extract(F::psi, d, [&](auto i, int p, double v) { derivative(i, p).psi[d] = v; });
            }
        }
    }
};

} // namespace linear_gr::poisson
