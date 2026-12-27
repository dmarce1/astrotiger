// Unlimited path-conservative ADER-DG. Dumbser et al., arXiv:1707.09910,
// Sec. III, with AstroTiger's Lobatto spatial nodes and Gauss time nodes.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <vector>

#include "dg/dg_layout.hpp"
#include "dg/dg_nodal.hpp"
#include "dg/dg_sweep.hpp"
#include "fo_ccz4.hpp"

namespace fo_ccz4 {

// Unit periodic box. D counts spatially varying coordinates, while all
// tensors retain three components per index. N is the number of nodes per axis.
template <int D, int N>
class Dg {
    static_assert(D >= 1 && D <= 3 && N >= 2 && N <= 4);
    static constexpr int points = kSquareSize<D, N>;
    using Element = std::array<State, points>;
    using Predictor = std::array<Element *, N>;
    using Space = DgNodal<double, 1, N, Quadrature::gaussLobatto>;
    using Time = DgNodal<double, 1, N, Quadrature::gaussLegendre>;
    using Spatial = dg_detail::NodalMatrices<N, Quadrature::gaussLobatto>;

    // Inverse weak time operator in Eq. (43) on [-1,1], after division
    // by the diagonal time mass. The initial value lifts to a constant.
    static constexpr auto integral = [] {
        using Temporal = dg_detail::NodalMatrices<N, Quadrature::gaussLegendre>;
        auto matrix = dg_detail::multiply(Temporal::liftRight, Temporal::right);
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                matrix[i][j] -= Temporal::weak[i][j];
            }
        }
        return dg_detail::inverse(matrix);
    }();

    int cells_;
    Parameters parameters_;
    std::vector<Element> elements_;
    std::vector<Element> scratch_;
    bool ready_ = false;

    void requireState() const {
        if (!ready_) {
            throw std::logic_error("Initialize FO-CCZ4 before using the DG solution");
        }
    }

    void visit(auto &&action) const {
        for (std::size_t cell = 0; cell < elements_.size(); ++cell) {
            for (int p = 0; p < points; ++p) {
                std::array<double, 3> x{};
                double weight = 1;
                auto index = cell;
                int node = p;
                for (int d = D - 1; d >= 0; --d) {
                    x[d] = (index % cells_ + 0.5 * (1 + Space::nodes[node % N])) / cells_;
                    weight *= 0.5 * Space::weights[node % N] / cells_;
                    index /= cells_;
                    node /= N;
                }
                action(cell, p, x, weight);
            }
        }
    }

    template <int first>
    Gradient derivative(Element const &u, int p) const {
        Gradient gradient{};
        for (int d = D - 1, stride = 1; d >= 0; --d, stride *= N) {
            int const i = p / stride % N;
            auto const &row = dg_detail::coefficients<double, Spatial::strong>[i];
            for (int j = 0; j < N; ++j) {
                if (j == i) {
                    continue;
                }
                double const factor = 2.0 * cells_ * row[j];
                State const &other = u[p + (j - i) * stride];
                // Subtract the local value so constant derivatives vanish exactly.
                for (std::size_t f = first; f < u[p].size(); ++f) {
                    gradient[d][f] += factor * (other[f] - u[p][f]);
                }
            }
        }
        return gradient;
    }

    State rate(Element const &u, int p) const {
        // The first 11 columns of the principal matrices vanish.
        return rhs(u[p], derivative<firstPde>(u, p), parameters_);
    }

    Predictor predict(Element const &u, double dt) {
        Predictor q;
        for (int t = 0; t < N; ++t) {
            q[t] = &scratch_[t];
        }
        // The first Picard iterate integrates a constant rate exactly.
        for (int p = 0; p < points; ++p) {
            auto const r = rate(u, p);
            for (int t = 0; t < N; ++t) {
                double const scale = 0.5 * dt * (1 + Time::nodes[t]);
                for (std::size_t f = 0; f < r.size(); ++f) {
                    (*q[t])[p][f] = u[p][f] + scale * r[f];
                }
            }
        }
        // N-1 Picard iterations followed by the corrector give order N.
        // Rotate a single spare slice through the space-time polynomial.
        auto *spare = &scratch_[N];
        for (int sweep = 2; sweep < N; ++sweep) {
            for (auto &slice : q) {
                for (int p = 0; p < points; ++p) {
                    (*spare)[p] = rate(*slice, p);
                }
                std::swap(spare, slice);
            }
            for (int p = 0; p < points; ++p) {
                for (std::size_t f = 0; f < u[p].size(); ++f) {
                    std::array<double, N> column;
                    for (int t = 0; t < N; ++t) {
                        column[t] = (*q[t])[p][f];
                    }
                    for (int t = 0; t < N; ++t) {
                        auto const &row = dg_detail::coefficients<double, integral>[t];
                        (*q[t])[p][f] =
                            u[p][f] + 0.5 * dt * dg_detail::dot(row, column.data());
                    }
                }
            }
        }
        return q;
    }

    // Each space-time face holds N^(D-1) spatial nodes at N times. Keep
    // just the last outgoing trace and the first (periodic) trace per
    // open line of elements. Process every interface exactly once.
    void faces(std::size_t cell, Predictor const &q, double dt) {
        std::size_t stride = 1, offset = N + 1;
        for (int d = D - 1; d >= 0; --d) {
            int const i = cell / stride % cells_;
            auto &previous = scratch_[offset + cell % stride];
            auto &wrap = scratch_[offset + stride + cell % stride];
            for (int a = 0; a < points / N; ++a) {
                int const lo = dgLobattoFaceIndex<D, N - 1>(dg::toFace(d, -1), a);
                int const hi = dgLobattoFaceIndex<D, N - 1>(dg::toFace(d, +1), a);
                for (int t = 0; t < N; ++t) {
                    int const j = a * N + t;
                    // Eq. (34): dt/2 times the Gauss weight and the
                    // inverse normal endpoint mass 2/(h*w_endpoint).
                    double const scale = dt * cells_ * Time::weights[t] / Space::weights[0];
                    auto apply = [&](std::size_t l, std::size_t r, State const &left,
                                     State const &right) {
                        auto const jump = fluctuations(left, right, d, parameters_);
                        for (std::size_t f = firstPde; f < left.size(); ++f) {
                            elements_[l][hi][f] -= scale * jump.left[f];
                            elements_[r][lo][f] -= scale * jump.right[f];
                        }
                    };
                    if (i == 0) {
                        wrap[j] = (*q[t])[lo];
                    } else {
                        apply(cell - stride, cell, previous[j], (*q[t])[lo]);
                    }
                    if (i == cells_ - 1) {
                        apply(cell, cell - i * stride, (*q[t])[hi], wrap[j]);
                    } else {
                        previous[j] = (*q[t])[hi];
                    }
                }
            }
            offset += 2 * stride;
            stride *= cells_;
        }
    }

public:
    explicit Dg(int cellsPerAxis, Parameters const &parameters = {})
      : cells_(cellsPerAxis)
      , parameters_(parameters) {
        parameters_.validate();
        if (cells_ <= 0) {
            throw std::invalid_argument("FO-CCZ4 requires positive cells per axis");
        }
        std::size_t count = 1, work = N + 1;
        for (int d = 0; d < D; ++d) {
            if (count > elements_.max_size() / cells_) {
                throw std::length_error("FO-CCZ4 mesh too large");
            }
            work += 2 * count;
            count *= cells_;
        }
        elements_.resize(count);
        scratch_.resize(work);
    }

    void initialize(auto &&initial) {
        ready_ = false;
        visit([&](std::size_t cell, int p, auto const &x, double) {
            auto &u = elements_[cell][p];
            u = initial(x);
            project(u);
        });
        ready_ = true;
    }

    void forEachNode(auto &&action) const {
        requireState();
        visit([&](std::size_t cell, int p, auto const &x, double weight) {
            action(x, elements_[cell][p], weight);
        });
    }

    // Strong, element-interior physical derivatives, including the metric,
    // lapse, shift and conformal factor for first-order reduction diagnostics.
    void forEachNodeWithGradient(auto &&action) const {
        requireState();
        visit([&](std::size_t cell, int p, auto const &x, double weight) {
            auto const &u = elements_[cell];
            action(x, u[p], weight, derivative<0>(u, p));
        });
    }

    // Hyperbolic CFL estimate. Source stiffness can require a smaller step.
    double stableStep(double cfl) const {
        requireState();
        if (!(cfl > 0 && cfl <= 1)) {
            throw std::invalid_argument("Expected 0 < FO-CCZ4 CFL <= 1");
        }
        double speed = 0;
        for (auto const &element : elements_) {
            for (auto const &u : element) {
                double local = 0;
                for (int d = 0; d < D; ++d) {
                    local += maxSpeed(u, d, parameters_);
                }
                if (!(local > 0 && std::isfinite(local))) {
                    throw std::domain_error("Invalid FO-CCZ4 signal speed");
                }
                speed = std::max(speed, local);
            }
        }
        return cfl / ((2 * N - 1) * speed * cells_);
    }

    // Stream the corrector in place. An interrupted step requires reinitialization.
    void step(double dt) {
        requireState();
        if (!(dt > 0 && std::isfinite(dt))) {
            throw std::invalid_argument("Expected a positive finite FO-CCZ4 timestep");
        }
        ready_ = false;
        for (std::size_t cell = 0; cell < elements_.size(); ++cell) {
            auto &u = elements_[cell];
            auto const q = predict(u, dt);
            for (int t = 0; t < N; ++t) {
                double const scale = 0.5 * dt * Time::weights[t];
                for (int p = 0; p < points; ++p) {
                    auto const r = rate(*q[t], p);
                    for (std::size_t f = 0; f < r.size(); ++f) {
                        u[p][f] += scale * r[f];
                    }
                }
            }
            faces(cell, q, dt);
        }
        for (auto &u : elements_) {
            for (auto &node : u) {
                project(node);
            }
        }
        ready_ = true;
    }
};

}    // namespace fo_ccz4
