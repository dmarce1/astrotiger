// Path-conservative ADER-DG. Dumbser et al., arXiv:1707.09910,
// Sec. III, with OctoII's Lobatto spatial nodes and Gauss time nodes.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "dg/dg_layout.hpp"
#include "dg/dg_nodal.hpp"
#include "dg/dg_sweep.hpp"
#include "fo_ccz4.hpp"

namespace fo_ccz4 {

// Cartesian [0,length]^D. At an open face the exterior state copies the
// interior trace, giving zero fluctuation in the strong form, unless the
// system provides an exterior state (e.g. a stationary analytic solution).
struct Box {
    double length = 1;
    bool periodic = true;

    // Pending outgoing traces, plus the first trace for periodic closure.
    std::size_t traceCount(std::size_t lines) const {
        return periodic ? 2 * lines : lines;
    }
};

struct Vacuum {
    using State = fo_ccz4::State;
    using Parameters = fo_ccz4::Parameters;
    using Flux = std::array<double, 0>;
    template <int, int>
    struct Limiter {};

    static State const &spacetime(State const &u) {
        return u;
    }
    static void project(State &u, Parameters const &) {
        fo_ccz4::project(u);
    }
    static double maxSpeed(State const &u, int axis, Parameters const &p) {
        return fo_ccz4::maxSpeed(u, axis, p);
    }
    static Fluctuations fluctuations(State const &l, State const &r, int axis, Parameters const &p) {
        return fo_ccz4::fluctuations(l, r, axis, p);
    }
    template <int D>
    static State rhs(State const &u, Gradient const &du, Parameters const &p, std::array<Flux, D> &) {
        return fo_ccz4::rhs(u, du, p);
    }
};

// D counts spatially varying coordinates, while all
// tensors retain three components per index. N is the number of nodes per axis.
// N=1 gives a cell-centered finite-volume Euler step.
template <int D, int N, class System>
class ElementSolver;

template <int D, int N, class System = Vacuum>
class Dg {
    friend class ElementSolver<D, N, System>;
    static_assert(D >= 1 && D <= 3 && N >= 1 && N <= 4);
    using State = typename System::State;
    using Parameters = typename System::Parameters;
    using Flux = typename System::Flux;
    using Fluxes = std::array<Flux, D>;
    using Geometry = std::remove_cvref_t<decltype(System::spacetime(std::declval<State const &>()))>;
    using Gradient = std::array<Geometry, 3>;
    static constexpr int firstDerivative = [] {
        if constexpr (requires { System::firstDerivative; }) {
            return System::firstDerivative;
        } else {
            return firstPde;
        }
    }();
    // The usual HLLEM flux leaves the first 11 fields untouched.
    static constexpr int firstFaceField = [] {
        if constexpr (requires { System::firstFaceField; }) {
            return System::firstFaceField;
        } else {
            return firstPde;
        }
    }();
    static constexpr bool differentiateFlux = N > 1 && !Flux{}.empty();
    static constexpr auto rule = N == 1 ? Quadrature::gaussLegendre : Quadrature::gaussLobatto;
    static constexpr int points = kSquareSize<D, N>;
    using Element = std::array<State, points>;
    using Predictor = std::array<Element *, N>;
    using Space = DgNodal<double, 1, N, rule>;
    using Time = DgNodal<double, 1, N, Quadrature::gaussLegendre>;
    using Spatial = dg_detail::NodalMatrices<N, rule>;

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
    Box box_;
    double inverseWidth_;
    std::vector<Element> elements_;
    std::vector<Element> scratch_;
    struct NoFluxStorage {};
    [[no_unique_address]] std::conditional_t<differentiateFlux, std::vector<Fluxes>, NoFluxStorage>
        fluxes_;
    using Limiter = typename System::template Limiter<D, N>;
    [[no_unique_address]] Limiter limiter_;
    bool ready_ = false;

    void requireState() const {
        if (!ready_) {
            throw std::logic_error("Initialize FO-CCZ4 before using the DG solution");
        }
    }

    std::array<double, 3> coordinates(std::size_t cell, int node, double *weight = nullptr) const {
        std::array<double, 3> x{};
        for (int d = D - 1; d >= 0; --d) {
            x[d] = box_.length *
                ((cell % cells_ + 0.5 * (1 + Space::nodes[node % N])) / cells_);
            if (weight) {
                *weight *= 0.5 * Space::weights[node % N] / inverseWidth_;
            }
            cell /= cells_;
            node /= N;
        }
        return x;
    }

    void visit(auto &&action) const {
        for (std::size_t cell = 0; cell < elements_.size(); ++cell) {
            for (int p = 0; p < points; ++p) {
                double weight = 1;
                auto const x = coordinates(cell, p, &weight);
                action(cell, p, x, weight);
            }
        }
    }

    template <int first, int vectorStart = -1>
    Gradient derivative(Element const &u, int p, double *divergence = nullptr) const {
        Gradient gradient{};
        for (int d = D - 1, stride = 1; d >= 0; --d, stride *= N) {
            int const i = p / stride % N;
            auto const &row = dg_detail::coefficients<double, Spatial::strong>[i];
            for (int j = 0; j < N; ++j) {
                if (j == i) {
                    continue;
                }
                double const factor = 2.0 * inverseWidth_ * row[j];
                auto const &neighbor = u[p + (j - i) * stride];
                if constexpr (vectorStart >= 0) {
                    *divergence += factor * (neighbor[vectorStart + d] - u[p][vectorStart + d]);
                }
                auto const &other = System::spacetime(neighbor);
                auto const &center = System::spacetime(u[p]);
                // Subtract the local value so constant derivatives vanish exactly.
                for (std::size_t f = first; f < center.size(); ++f) {
                    gradient[d][f] += factor * (other[f] - center[f]);
                }
            }
        }
        return gradient;
    }

    enum class Volume { dg, geometry, subcells };

    // A troubled cell still predicts its geometry, using piecewise constant
    // conservative data. The corrector integrates the shared HLL fluxes.
    void rates(std::size_t cell, Element const &u, Element &spare, Volume mode,
        int timeNode, auto &source, Element const *balance, auto &&consume) {
        // Update the actual buffer. For conservative fields the Picard
        // iteration reuses spare directly after the flux derivative.
        auto emit = [&](int p, auto &&rate) {
            if constexpr (differentiateFlux) {
                if (balance) {
                    // The troubled predictor advances geometry only. The
                    // subcell corrector also needs the internal HLL residual.
                    auto const count = mode == Volume::geometry ? Geometry{}.size() : rate.size();
                    for (std::size_t f = 0; f < count; ++f) {
                        rate[f] -= (*balance)[p][f];
                    }
                }
            }
            if constexpr (!std::is_same_v<std::remove_cvref_t<decltype(source)>, std::nullptr_t>)
                source(cell, p, timeNode, u[p], rate);
            consume(p, rate);
        };
        if constexpr (differentiateFlux) {
            if (mode != Volume::dg) {
                auto gradient = [&](int p) { return derivative<firstDerivative>(u, p); };
                if (mode == Volume::subcells) {
                    Limiter::template subcells<System>(
                        u, spare, fluxes_, parameters_, inverseWidth_, gradient);
                } else {
                    std::array<Flux, 0> unused;
                    for (int p = 0; p < points; ++p) {
                        spare[p] = System::template rhs<0>(u[p], gradient(p), parameters_, unused);
                    }
                }
                for (int p = 0; p < points; ++p) {
                    emit(p, spare[p]);
                }
                return;
            }
        }
        for (int p = 0; p < points; ++p) {
            // Skip fields with zero columns in the principal matrices.
            auto const du = derivative<firstDerivative>(u, p);
            if constexpr (differentiateFlux) {
                spare[p] = System::template rhs<D>(u[p], du, parameters_, fluxes_[p]);
            } else if constexpr (requires { System::rhsAt(u[p], du, parameters_, cell); }) {
                // A prescribed spatial source is fixed for all Picard iterates.
                emit(p, System::rhsAt(u[p], du, parameters_, cell * points + p));
            } else {
                Fluxes unused;
                emit(p, System::template rhs<D>(u[p], du, parameters_, unused));
            }
        }
        if constexpr (differentiateFlux) {
            constexpr auto offset = Geometry{}.size();
            static_assert(State{}.size() == offset + Flux{}.size());
            for (int p = 0; p < points; ++p) {
                for (int d = D - 1, stride = 1; d >= 0; --d, stride *= N) {
                    int const i = p / stride % N;
                    auto const &row = dg_detail::coefficients<double, Spatial::strong>[i];
                    auto const &center = fluxes_[p][d];
                    for (int j = 0; j < N; ++j) {
                        if (j == i) {
                            continue;
                        }
                        auto const &other = fluxes_[p + (j - i) * stride][d];
                        double const factor = 2.0 * inverseWidth_ * row[j];
                        for (std::size_t f = 0; f < center.size(); ++f) {
                            spare[p][offset + f] -= factor * (other[f] - center[f]);
                        }
                    }
                }
                emit(p, spare[p]);
            }
        }
    }

    // Subtract the *discrete* stationary operator (arXiv:2307.06629).
    // Reference and live states use the same metric derivatives, pressure
    // fluxes, matter coupling and DG or finite-volume spatial operator.
    void equilibriumRates(std::size_t cell, bool limited, auto &equilibrium, Element &balance) {
        auto &reference = scratch_[0];
        for (int p = 0; p < points; ++p) {
            if constexpr (requires { equilibrium.trace(cell, p); }) {
                // Fixed geometry, already projected, distinct tangential traces.
                reference[p].geometry = elements_[cell][p].geometry;
                reference[p].fluid = equilibrium.trace(cell, p);
            } else {
                auto x = coordinates(cell, p);
                if (box_.periodic) {
                    for (int d = 0; d < D; ++d) {
                        if (x[d] == box_.length) {
                            x[d] = 0;
                        }
                    }
                }
                reference[p] = equilibrium(x);
                System::projectEquilibrium(reference[p], parameters_);
            }
        }
        // rates writes the complete nodal rates into its spare argument.
        // External time-dependent forcing belongs only to the live solution.
        std::nullptr_t none{};
        rates(cell, reference, balance, limited ? Volume::subcells : Volume::dg,
            -1, none, nullptr, [](int, State const &) {});
    }

    Predictor predict(std::size_t cell, Element const &u, double dt, Element *&spare, bool limited, auto &source,
        Element const *balance) {
        Predictor q;
        for (int t = 0; t < N; ++t) {
            q[t] = &scratch_[t];
        }
        if constexpr (N == 1) {
            *q[0] = u;
            return q;
        }
        if constexpr (differentiateFlux) {
            if (limited && parameters_.fixedMetric) {
                *q[0] = u;
                q.fill(q[0]);
                return q;
            }
        }
        auto const mode = limited ? Volume::geometry : Volume::dg;
        // The first Picard iterate integrates a constant rate exactly.
        rates(cell, u, *spare, mode, -1, source, balance, [&](int p, State const &r) {
            for (int t = 0; t < N; ++t) {
                double const scale = 0.5 * dt * (1 + Time::nodes[t]);
                for (std::size_t f = 0; f < r.size(); ++f) {
                    (*q[t])[p][f] = u[p][f] + scale * r[f];
                }
            }
        });
        // N-1 Picard iterations followed by the corrector give order N.
        // Rotate a single spare slice through the space-time polynomial.
        for (int sweep = 2; sweep < N; ++sweep) {
            for (int j = 0; j < N; ++j) {
                auto &slice = q[j];
                if constexpr (differentiateFlux) {
                    if (!limiter_.prepare(*slice, parameters_)) {
                        return {};
                    }
                }
                rates(cell, *slice, *spare, mode, j, source, balance, [&](int p, State const &r) {
                    if constexpr (!differentiateFlux) {
                        (*spare)[p] = r;
                    }
                });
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
        if constexpr (differentiateFlux) {
            for (auto *slice : q) {
                if (!limiter_.prepare(*slice, parameters_)) {
                    return {};
                }
            }
        }
        return q;
    }

    // Each space-time face holds N^(D-1) spatial nodes at N times. Keep
    // just the last outgoing trace and the first (periodic) trace per
    // open line of elements. Process every interface exactly once.
    void faces(std::size_t cell, Predictor const &q, double dt, auto &equilibrium) {
        std::size_t stride = 1, offset = N + 1;
        for (int d = D - 1; d >= 0; --d) {
            int const i = cell / stride % cells_;
            auto &previous = scratch_[offset + cell % stride];
            auto *wrap = box_.periodic ? &scratch_[offset + stride + cell % stride] : nullptr;
            for (int a = 0; a < points / N; ++a) {
                int const lo = dgLobattoFaceIndex<D, N - 1>(dg::toFace(d, -1), a);
                int const hi = dgLobattoFaceIndex<D, N - 1>(dg::toFace(d, +1), a);
                if constexpr (requires { System::exterior(coordinates(cell, lo), parameters_); }) {
                    // Use the same path flux and endpoint lift as on an internal
                    // face. A stationary exterior trace is shared by all times.
                    static_assert(N > 1);
                    auto boundary = [&](int p, bool lower) {
                        auto const outside = System::exterior(coordinates(cell, p), parameters_);
                        for (int t = 0; t < N; ++t) {
                            auto const &inside = (*q[t])[p];
                            auto const jump = lower
                                ? System::fluctuations(outside, inside, d, parameters_).right
                                : System::fluctuations(inside, outside, d, parameters_).left;
                            double const scale = dt * inverseWidth_ * Time::weights[t] / Space::weights[0];
                            for (std::size_t f = firstFaceField; f < inside.size(); ++f) {
                                elements_[cell][p][f] -= scale * jump[f];
                            }
                        }
                    };
                    if (!wrap && i == 0) {
                        boundary(lo, true);
                    }
                    if (!wrap && i == cells_ - 1) {
                        boundary(hi, false);
                    }
                }
                for (int t = 0; t < N; ++t) {
                    int const j = a * N + t;
                    // Eq. (34): dt/2 times the Gauss weight and the
                    // inverse normal endpoint mass 2/(h*w_endpoint).
                    double const scale = dt * inverseWidth_ * Time::weights[t] / Space::weights[0];
                    auto apply = [&](std::size_t l, std::size_t r, State const &left,
                                     State const &right) {
                        auto jump = System::fluctuations(left, right, d, parameters_);
                        if constexpr (requires { equilibrium.trace(l, hi); }) {
                            auto const ref = System::fluctuations(
                                State{left.geometry, equilibrium.trace(l, hi)},
                                State{right.geometry, equilibrium.trace(r, lo)}, d, parameters_);
                            for (std::size_t f = 0; f < Flux{}.size(); ++f) {
                                jump.left.fluid[f] -= ref.left.fluid[f];
                                jump.right.fluid[f] -= ref.right.fluid[f];
                            }
                        }
                        for (std::size_t f = firstFaceField; f < left.size(); ++f) {
                            elements_[l][hi][f] -= scale * jump.left[f];
                            elements_[r][lo][f] -= scale * jump.right[f];
                        }
                    };
                    if (i > 0) {
                        apply(cell - stride, cell, previous[j], (*q[t])[lo]);
                    } else if (wrap) {
                        (*wrap)[j] = (*q[t])[lo];
                    }
                    if (i + 1 < cells_) {
                        previous[j] = (*q[t])[hi];
                    } else if (wrap) {
                        apply(cell, cell - i * stride, (*q[t])[hi], (*wrap)[j]);
                    }
                }
            }
            offset += box_.traceCount(stride);
            stride *= cells_;
        }
    }

public:
    explicit Dg(int cellsPerAxis, Parameters const &parameters = {}, Box box = {})
      : cells_(cellsPerAxis)
      , parameters_(parameters)
      , box_(box) {
        parameters_.validate();
        if (cells_ <= 0) {
            throw std::invalid_argument("FO-CCZ4 requires positive cells per axis");
        }
        if (!(box_.length > 0 && std::isfinite(box_.length))) {
            throw std::invalid_argument("FO-CCZ4 requires a positive finite box length");
        }
        inverseWidth_ = cells_ / box_.length;
        std::size_t count = 1, work = N + 1;
        for (int d = 0; d < D; ++d) {
            if (count > elements_.max_size() / cells_) {
                throw std::length_error("FO-CCZ4 mesh too large");
            }
            work += box_.traceCount(count);
            count *= cells_;
        }
        elements_.resize(count);
        scratch_.resize(work);
        if constexpr (differentiateFlux) {
            fluxes_.resize(points);
        }
    }

    void initialize(auto &&initial) {
        initialize(std::forward<decltype(initial)>(initial), [](Element &) {});
    }

    // An element-local operation (e.g. a discrete curl) can use all projected
    // nodes before the first atmosphere correction and shock detection.
    void initialize(auto &&initial, auto &&postprocess) {
        ready_ = false;
        visit([&](std::size_t cell, int p, auto const &x, double) {
            auto &u = elements_[cell][p];
            u = initial(x);
            System::project(u, parameters_);
            if (p == points - 1) {
                postprocess(elements_[cell]);
            }
        });
        if constexpr (!Flux{}.empty()) {
            limiter_.finish(elements_, scratch_, cells_, parameters_, true, box_);
        }
        ready_ = true;
    }

    auto const &statistics() const requires (!Flux{}.empty()) {
        requireState();
        return limiter_.stats;
    }

    void forEachNode(auto &&action) const {
        requireState();
        visit([&](std::size_t cell, int p, auto const &x, double weight) {
            action(x, elements_[cell][p], weight);
        });
    }

    // Geometry diagnostics include the metric and gauge. Use strong derivatives
    // for DG and centered differences between cell averages for FV, with
    // one-sided differences at open boundaries. Weights integrate over [0,L]^D.
    // An optional vector offset also gives the coordinate divergence, e.g.
    // d_i(sqrt(gamma) B^i), without storing gradients for every fluid field.
    template <int vectorStart = -1>
    void forEachNodeWithGradient(auto &&action) const {
        static_assert(vectorStart == -1 || (vectorStart >= 0 && vectorStart + D <= State{}.size()));
        requireState();
        visit([&](std::size_t cell, int p, auto const &x, double weight) {
            auto const &u = elements_[cell];
            double divergence = 0;
            Gradient gradient{};
            if constexpr (N == 1) {
                std::size_t stride = 1;
                for (int d = D - 1; d >= 0; --d, stride *= cells_) {
                    int const i = cell / stride % cells_;
                    auto const wrap = box_.periodic ? (cells_ - 1) * stride : 0;
                    auto const lo = i == 0 ? cell + wrap : cell - stride;
                    auto const hi = i == cells_ - 1 ? cell - wrap : cell + stride;
                    double const scale = inverseWidth_ * (lo == cell || hi == cell ? 1 : 0.5);
                    if constexpr (vectorStart >= 0) {
                        divergence += scale *
                            (elements_[hi][0][vectorStart + d] - elements_[lo][0][vectorStart + d]);
                    }
                    auto const &l = System::spacetime(elements_[lo][0]);
                    auto const &r = System::spacetime(elements_[hi][0]);
                    for (std::size_t f = 0; f < l.size(); ++f) {
                        gradient[d][f] = scale * (r[f] - l[f]);
                    }
                }
            } else {
                gradient = derivative<0, vectorStart>(u, p, &divergence);
            }
            if constexpr (vectorStart >= 0) {
                action(x, u[p], weight, gradient, divergence);
            } else {
                action(x, u[p], weight, gradient);
            }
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
                    local += System::maxSpeed(u, d, parameters_);
                }
                if (!(local > 0 && std::isfinite(local))) {
                    throw std::domain_error("Invalid FO-CCZ4 signal speed");
                }
                speed = std::max(speed, local);
            }
        }
        double courant = cfl / (2 * N - 1);
        if constexpr (differentiateFlux) {
            if (parameters_.limiter) {
                // The smallest Lobatto subcell has width h/(N*(N-1)).
                courant = std::min(courant, 1.0 / (N * (N - 1)));
            }
        }
        return courant / (speed * inverseWidth_);
    }

    // Stream the corrector in place. An interrupted step requires reinitialization.
    void step(double dt) {
        step(dt, nullptr);
    }

    // Additional volume rate at (cell, node, timeNode, state, rate).
    // Both spatial indices are last-axis-fastest. Time node -1 is the
    // start of this step, otherwise use Gauss node j on the time interval.
    // The callback adds to rate and leaves the stage state unchanged.
    void step(double dt, auto &&source) {
        advance(dt, source, nullptr);
    }

    // An analytic equilibrium(x) is continuous at paired Lobatto nodes.
    // At a shared coordinate the two reference traces coincide, so the
    // strong-form HLL and path fluctuations vanish. Open faces copy the
    // interior. For periodic data, use the same endpoint values at 0
    // and length. A discrete trace(cell, node) can instead supply distinct
    // projected fluid states on each side, including floors. Use the fixed
    // live metric and subtract both reference fluctuations. Trace providers
    // must match the exterior flux at open faces. Both forms leave any
    // applied source active only on the live state.
    template <class Equilibrium, class Source = std::nullptr_t>
    void stepBalanced(double dt, Equilibrium &&equilibrium, Source &&source = nullptr)
        requires (differentiateFlux && requires(State &u) { System::projectEquilibrium(u, parameters_); }) {
        if constexpr (requires { equilibrium.trace(0, 0); }) {
            if (!parameters_.fixedMetric) {
                throw std::invalid_argument("Discrete trace balance requires a fixed metric");
            }
        }
        advance(dt, source, equilibrium);
    }

private:
    // Shared by the uniform sweep and the adaptive element driver.
    template <class Trial = std::nullptr_t>
    Predictor volume(std::size_t cell, Element &u, double dt, bool limited, auto &source,
        Element *balance, auto const &rebalance, Trial trial = nullptr) {
        auto *spare = &scratch_[N];
        if (balance) rebalance(limited);
        auto q = predict(cell, u, dt, spare, limited, source, balance);
        // A failed predictor or an inadmissible time-integrated metric
        // gets one coupled, constant-in-time retry from the old solution.
        // No trace has gone to a face yet. Never return a trial buffer.
        auto freeze = [&] {
            if constexpr (differentiateFlux) {
                if (!parameters_.limiter)
                    throw std::domain_error("Inadmissible Valencia predictor, reduce the timestep");
                ++limiter_.stats.predictorFallbacks;
                if (balance && !limited) rebalance(true);
                limited = true;
                spare = &scratch_[N];
                scratch_[0] = u;
                q.fill(&scratch_[0]);
            }
        };
        if (!q[0]) freeze();
        auto correct = [&] {
            auto const mode = limited ? Volume::subcells : Volume::dg;
            bool const constant = q.front() == q.back();
            bool accepted = true;
            for (int t = 0; t < (constant ? 1 : N); ++t) {
                double const scale = constant ? dt : 0.5 * dt * Time::weights[t];
                rates(cell, *q[t], *spare, mode, constant ? -1 : t, source, balance,
                    [&](int p, State const &r) {
                        if constexpr (!std::is_null_pointer_v<Trial>)
                            if (!constant && t == 0) trial.save(p, u[p]);
                        for (std::size_t f = 0; f < r.size(); ++f) {
                            u[p][f] += scale * r[f];
                        }
                        if constexpr (!std::is_null_pointer_v<Trial>)
                            if (t == N - 1) accepted &= trial.accepts(u[p].geometry);
                    });
            }
            return accepted;
        };
        if (!correct()) {
            if constexpr (!std::is_null_pointer_v<Trial>) {
                u = *trial.backup;
                freeze();
                correct(); // The normal nodal projection still checks this retry.
            }
        }
        if constexpr (differentiateFlux)
            if (limited) ++limiter_.stats.limitedCells;
        return q;
    }

    explicit Dg(Parameters const &parameters, std::nullptr_t)
      : cells_(1), parameters_(parameters), inverseWidth_(1), scratch_(N + 1) {
        if constexpr (differentiateFlux) fluxes_.resize(points);
    }

    void advance(double dt, auto &source, auto &&equilibrium) {
        requireState();
        if (!(dt > 0 && std::isfinite(dt))) {
            throw std::invalid_argument("Expected a positive finite FO-CCZ4 timestep");
        }
        constexpr bool balanced = !std::is_same_v<std::remove_cvref_t<decltype(equilibrium)>,
            std::nullptr_t>;
        std::unique_ptr<Element> balance;
        if constexpr (balanced) {
            // One reusable element per sweep, independent of the mesh size.
            balance = std::make_unique_for_overwrite<Element>();
        }
        ready_ = false;
        for (std::size_t cell = 0; cell < elements_.size(); ++cell) {
            bool limited = false;
            if constexpr (differentiateFlux) limited = limiter_.limited(cell);
            auto rebalance = [&](bool flag) {
                if constexpr (balanced) equilibriumRates(cell, flag, equilibrium, *balance);
            };
            auto const q = volume(cell, elements_[cell], dt, limited, source, balance.get(), rebalance);
            faces(cell, q, dt, equilibrium);
        }
        for (auto &u : elements_) {
            for (auto &node : u) {
                System::project(node, parameters_);
            }
        }
        if constexpr (!Flux{}.empty()) {
            limiter_.finish(elements_, scratch_, cells_, parameters_, false, box_);
        }
        ready_ = true;
    }
};

// One reusable local space-time solver, without a uniform mesh or face
// buffers. Returned predictor slices remain valid until the next solve.
template <int D, int N, class System>
class ElementSolver {
    using Solver = Dg<D, N, System>;
    using Element = typename Solver::Element;
    Solver solver_;
    std::unique_ptr<Element> balance_;

public:
    explicit ElementSolver(typename System::Parameters const &params) : solver_(params, nullptr) {}

    template <class Trial = std::nullptr_t>
    auto advance(Element &u, double inverseWidth, double dt, bool limited, Element const *reference,
        Trial trial = nullptr) {
        solver_.inverseWidth_ = inverseWidth;
        std::nullptr_t none{};
        if (reference && !balance_) balance_ = std::make_unique_for_overwrite<Element>();
        auto rebalance = [&](bool flag) {
            auto const mode = flag ? Solver::Volume::subcells : Solver::Volume::dg;
            solver_.rates(0, *reference, *balance_, mode, -1, none, nullptr,
                [&](int p, auto const &r) {
                    if constexpr (!Solver::differentiateFlux) (*balance_)[p] = r;
                });
        };
        return solver_.volume(0, u, dt, limited, none, reference ? balance_.get() : nullptr, rebalance, trial);
    }

    auto const &statistics() const requires (Solver::differentiateFlux) {
        return solver_.limiter_.stats;
    }

    template <int vectorStart>
    auto gradient(Element const &u, int p, double inverseWidth, double &divergence) {
        solver_.inverseWidth_ = inverseWidth;
        return solver_.template derivative<0, vectorStart>(u, p, &divergence);
    }
};

}    // namespace fo_ccz4
