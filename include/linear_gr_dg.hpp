// Linear ADER-DG with a time-averaged local predictor. See Kaser & Dumbser,
// Geophys. J. Int. 166 (2006), doi:10.1111/j.1365-246X.2006.03051.x.
#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "dg/dg_layout.hpp"
#include "dg/dg_nodal.hpp"
#include "linear_gr.hpp"

namespace linear_gr {

// Periodic Cartesian [0,length]^D. All ten metric components and their four
// derivatives are kept even for data invariant in one or two directions.
template <int D, int N>
class Dg {
    static_assert(D >= 1 && D <= 3 && N >= 1 && N <= 4);
    static constexpr int points = kSquareSize<D, N>;
    static constexpr auto rule = N == 1 ? Quadrature::gaussLegendre : Quadrature::gaussLobatto;
    using Space = DgNodal<double, 1, N, rule>;
    using Spatial = dg_detail::NodalMatrices<N, rule>;
    using Element = std::array<State, points>;
    static constexpr int samples = (N + 1) / 2;
    using Time = DgNodal<double, 1, samples, Quadrature::gaussLegendre>;
    using Sources = std::array<std::array<Tensor, samples>, points>;

    // Independent scalar waves share the same operator. Only one component
    // needs predictor scratch at a time. No spatial derivatives of h enter L.
    struct Wave {
        double pi;
        std::array<double, D> phi;
    };
    using Volume = std::array<Wave, points>;
    using Face = std::array<std::array<detail::Trace, 10>, points / N>;

    int cells_;
    double dx_;
    std::vector<Element> elements_;
    std::vector<Face> pending_;
    bool ready_ = false;

    void requireState() const {
        if (!ready_) {
            throw std::logic_error("Initialize the linear GR grid before use");
        }
    }

    Position position(std::size_t cell, int p) const {
        Position x{};
        for (int d = D - 1; d >= 0; --d, p /= N, cell /= cells_) {
            x[d] = dx_ * (cell % cells_ + 0.5 * (1 + Space::nodes[p % N]));
        }
        return x;
    }

    // Apply the element-interior strong derivative to differences so that a
    // constant state gives an exact zero, including at the endpoints.
    void stencil(int p, auto &&add) const {
        for (int d = D - 1, stride = 1; d >= 0; --d, stride *= N) {
            int const i = p / stride % N;
            auto const &row = dg_detail::coefficients<double, Spatial::strong>[i];
            for (int j = 0; j < N; ++j) {
                if (j != i) {
                    add(d, p + (j - i) * stride, (2 / dx_) * row[j]);
                }
            }
        }
    }

    // Gauss moments of 16 pi T. In an order-N step only terms of total
    // degree j + time Taylor degree <= N-1 contribute to the accuracy.
    static constexpr auto weights = [] {
        std::array<std::array<double, samples>, N> result{};
        for (int a = 0; a < samples; ++a) {
            // Weights sum to at most 16 pi. Hold the moment in units of
            // 64 until the timestep has reduced it to a finite increment.
            double w = 0.5 * (coupling / 64) * Time::weights[a];
            for (auto &row : result) {
                row[a] = w;
                w *= 0.5 * (1 - Time::nodes[a]);
            }
        }
        return result;
    }();

    // B_N = u. For j=N-1,...,0 compute
    // B_j = u + dt/(j+1) L B_(j+1) + dt integral_0^1 (1-s)^j S(t+s dt) ds.
    // B_1 is the time average used by the faces and h update. B_0 includes
    // the volume corrector. The same samples serve every component and j.
    template <bool sourced>
    void advance(std::size_t cell, std::array<double, N> const &scales, double lift,
        Sources const *source) {
        double const dt = scales[0];
        auto &u = elements_[cell];
        Volume scratch[2];
        for (int f = 0; f < 10; ++f) {
            auto *a = &scratch[0];
            auto *b = &scratch[1];
            for (int p = 0; p < points; ++p) {
                (*a)[p].pi = u[p].pi[f];
                for (int d = 0; d < D; ++d) {
                    (*a)[p].phi[d] = u[p].phi[d][f];
                }
            }
            for (int j = N - 1; j >= 0; --j) {
                double const scale = scales[j];
                for (int p = 0; p < points; ++p) {
                    Wave rate{};
                    auto const &center = (*a)[p];
                    stencil(p, [&](int d, int q, double w) {
                        rate.pi += w * ((*a)[q].phi[d] - center.phi[d]);
                        rate.phi[d] += w * ((*a)[q].pi - center.pi);
                    });
                    // Keep the two products in a static source balance separately rounded.
                    double pi;
                    if constexpr (sourced) {
                        pi = u[p].pi[f] + scale * rate.pi;
                        double moment = 0;
                        for (int s = 0; s < samples; ++s) {
                            moment += weights[j][s] * (*source)[p][s][f];
                        }
                        pi += (dt * moment) * 64;
                    } else {
                        pi = std::fma(scale, rate.pi, u[p].pi[f]);
                    }
                    if (j == 0) {
                        u[p].h[f] = std::fma(dt, center.pi, u[p].h[f]);
                        u[p].pi[f] = pi;
                        for (int d = 0; d < D; ++d) {
                            auto &phi = u[p].phi[d][f];
                            phi = std::fma(dt, rate.phi[d], phi);
                        }
                    } else {
                        (*b)[p].pi = pi;
                        for (int d = 0; d < D; ++d) {
                            (*b)[p].phi[d] = std::fma(scale, rate.phi[d], u[p].phi[d][f]);
                        }
                    }
                }
                if (j != 0) {
                    std::swap(a, b);
                }
            }
            faces(cell, f, *a, lift);
        }
    }

    // Keep only the first and most recent traces on each open mesh line.
    // Both cells have completed their volume update before a face is lifted.
    void faces(std::size_t cell, int f, Volume const &avg, double scale) {
        std::size_t stride = 1, offset = 0;
        for (int d = D - 1; d >= 0; --d) {
            int const i = cell / stride % cells_;
            auto &previous = pending_[offset + cell % stride];
            auto &first = pending_[offset + stride + cell % stride];
            for (int p = 0; p < points / N; ++p) {
                int const lo = dgLobattoFaceIndex<D, N - 1>(dg::toFace(d, -1), p);
                int const hi = dgLobattoFaceIndex<D, N - 1>(dg::toFace(d, 1), p);
                detail::Trace const lower{avg[lo].pi, avg[lo].phi[d]};
                detail::Trace const upper{avg[hi].pi, avg[hi].phi[d]};
                auto lift = [&](std::size_t l, std::size_t r, auto left, auto right) {
                    auto const [minus, plus] = detail::split(left, right);
                    auto &a = elements_[l][hi];
                    auto &b = elements_[r][lo];
                    a.pi[f] -= scale * minus;
                    a.phi[d][f] -= scale * minus;
                    b.pi[f] -= scale * plus;
                    b.phi[d][f] += scale * plus;
                };
                if (i == 0) {
                    first[p][f] = lower;
                } else {
                    lift(cell - stride, cell, previous[p][f], lower);
                }
                if (i + 1 == cells_) {
                    lift(cell, cell - i * stride, upper, first[p][f]);
                } else {
                    previous[p][f] = upper;
                }
            }
            offset += 2 * stride;
            stride *= cells_;
        }
    }

public:
    explicit Dg(int cellsPerAxis, double length = 1)
      : cells_(cellsPerAxis) {
        if (cells_ <= 0 || !(length > 0 && std::isfinite(length))) {
            throw std::invalid_argument("Linear GR requires positive cells and finite length");
        }
        dx_ = length / cells_;
        if (!std::isfinite(2 / dx_)) {
            throw std::invalid_argument("Linear GR cell width too small");
        }
        std::size_t count = 1, work = 0;
        for (int d = 0; d < D; ++d) {
            if (count > elements_.max_size() / cells_) {
                throw std::length_error("Linear GR mesh too large");
            }
            work += 2 * count;
            count *= cells_;
        }
        elements_.resize(count);
        pending_.resize(work);
    }

    void initialize(auto &&initial) {
        ready_ = false;
        for (std::size_t cell = 0; cell < elements_.size(); ++cell) {
            for (int p = 0; p < points; ++p) {
                elements_[cell][p] = initial(position(cell, p));
            }
        }
        ready_ = true;
    }

    double stableStep(double cfl = 0.5) const {
        if (!(cfl > 0 && cfl <= 1)) {
            throw std::invalid_argument("Expected 0 < linear GR CFL <= 1");
        }
        return cfl * dx_ / (D * (2 * N - 1));
    }

    // Prescribed covariant T_mu,nu evaluated at (position,time). A failed
    // callback invalidates the in-place update until initialize is called.
    template <typename Source = std::nullptr_t>
    void step(double dt, double time = 0, Source &&stress = nullptr) {
        requireState();
        if (!(dt > 0 && std::isfinite(time) && std::isfinite(time + dt) && time + dt > time)) {
            throw std::invalid_argument("Invalid linear GR timestep or time");
        }
        ready_ = false;
        // These divisions depend only on the step and the quadrature rule.
        std::array<double, N> scales;
        for (int j = 0; j < N; ++j) {
            scales[j] = dt / (j + 1);
        }
        double const lift = 2 * dt / (dx_ * Space::weights[0]);
        for (std::size_t cell = 0; cell < elements_.size(); ++cell) {
            if constexpr (std::is_same_v<Source, std::nullptr_t>) {
                advance<false>(cell, scales, lift, nullptr);
            } else {
                Sources data;
                for (int p = 0; p < points; ++p) {
                    auto const x = position(cell, p);
                    for (int s = 0; s < samples; ++s) {
                        data[p][s] = stress(x, time + 0.5 * dt * (1 + Time::nodes[s]));
                    }
                }
                advance<true>(cell, scales, lift, &data);
            }
        }
        ready_ = true;
    }

    void forEachNode(auto &&action) const {
        requireState();
        for (std::size_t cell = 0; cell < elements_.size(); ++cell) {
            for (int p = 0; p < points; ++p) {
                double w = 1;
                int node = p;
                for (int d = 0; d < D; ++d, node /= N) {
                    w *= 0.5 * dx_ * Space::weights[node % N];
                }
                action(position(cell, p), elements_[cell][p], w);
            }
        }
    }

    // Element-interior gradients for diagnostics. FV uses centered differences.
    void forEachNodeWithGradient(auto &&action) const {
        std::size_t n = 0;
        forEachNode([&](auto const &x, State const &u, double weight) {
            std::size_t const cell = n / points;
            int const p = n++ % points;
            Gradient du{};
            auto add = [&](int d, State const &a, State const &b, double factor) {
                for (int f = 0; f < 10; ++f) {
                    du[d].h[f] += factor * (a.h[f] - b.h[f]);
                    du[d].pi[f] += factor * (a.pi[f] - b.pi[f]);
                    for (int k = 0; k < 3; ++k) {
                        du[d].phi[k][f] += factor * (a.phi[k][f] - b.phi[k][f]);
                    }
                }
            };
            if constexpr (N == 1) {
                std::size_t stride = 1;
                for (int d = D - 1; d >= 0; --d, stride *= cells_) {
                    int const i = cell / stride % cells_;
                    auto const wrap = (cells_ - 1) * stride;
                    auto const lo = i == 0 ? cell + wrap : cell - stride;
                    auto const hi = i == cells_ - 1 ? cell - wrap : cell + stride;
                    add(d, elements_[hi][0], elements_[lo][0], 0.5 / dx_);
                }
            } else {
                stencil(p, [&](int d, int q, double w) { add(d, elements_[cell][q], u, w); });
            }
            action(x, u, weight, du);
        });
    }
};

}    // namespace linear_gr
