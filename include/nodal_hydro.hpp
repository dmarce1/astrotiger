// Periodic LGL-DGSEM hydro experiment with conservative subcell flux limiting.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "dg/dg_nodal.hpp"
#include "euler_state.hpp"

namespace nodal {

enum class Method { limited, sensor, dg, fv, fct };

// Only relaxed and curvature use the mesh-dependent cap.
enum class DensityBounds { sensor, strict, relaxed, curvature, cubic, boundedCubic };

struct Statistics {
    size_t interfaces = 0;
    size_t limited = 0;
    double fvWeight = 0;
    size_t rescales = 0;
    size_t boundCuts = 0, boundRepairs = 0, boundFailures = 0;
    double maxBoundShortfall = 0;
    size_t predictorFallbacks = 0;
    double minPredictorPressure = std::numeric_limits<double>::infinity();
    double minDensity = std::numeric_limits<double>::infinity();
    double minPressure = std::numeric_limits<double>::infinity();
    double minTau = std::numeric_limits<double>::infinity();
    void accept(Statistics const &trial) {
        interfaces += trial.interfaces;
        limited += trial.limited;
        fvWeight += trial.fvWeight;
        rescales += trial.rescales;
        boundCuts += trial.boundCuts;
        boundRepairs += trial.boundRepairs;
        boundFailures += trial.boundFailures;
        maxBoundShortfall = std::max(maxBoundShortfall, trial.maxBoundShortfall);
        predictorFallbacks += trial.predictorFallbacks;
        minPredictorPressure = std::min(minPredictorPressure, trial.minPredictorPressure);
        minDensity = std::min(minDensity, trial.minDensity);
        minPressure = std::min(minPressure, trial.minPressure);
        minTau = std::min(minTau, trial.minTau);
    }
};

namespace detail {

    namespace sx = std::experimental;

    template <int D, typename V = double>
    using State = EulerState<V, D>;

    template <typename V>
    V select(auto mask, V yes, V no) {
        sx::where(mask, no) = yes;
        return no;
    }

    template <typename V>
    double maximum(V value) {
        if constexpr (sx::is_simd_v<V>) {
            return sx::hmax(value);
        } else {
            return value;
        }
    }

    template <typename V>
    double minimum(V value) {
        if constexpr (sx::is_simd_v<V>) {
            return sx::hmin(value);
        } else {
            return value;
        }
    }

    template <int D>
    struct Edge {
        State<D> flux;
        State<D> bar;
        double speed;
    };

    // One LLF flux and its symmetric intermediate state, shared by the two nodes.
    template <int D>
    Edge<D> interface(State<D> const &left, State<D> const &right, State<D> const &fl,
        State<D> const &fr, double speed) {
        return {0.5 * (fl + fr - speed * (right - left)), 0.5 * (left + right - (fr - fl) / speed),
            speed};
    }

    // The limited intermediate states are b - theta*d on the left and b + theta*d
    // on the right. Bound both with one factor for all conserved components.
    template <int D>
    double fraction(State<D> const &b, State<D> const &d, double left, double right,
        double previousBar, double nextBar, bool local = true) {
        double constexpr safety = 1.0 - 1.e-12;
        double const rho = b.getDensity();
        double const drho = d.getDensity();
        double theta = 1;
        if (local && drho != 0) {
            double const room = drho > 0 ?
                std::min(rho - std::min(left, previousBar), std::max(right, nextBar) - rho) :
                std::min(std::max(left, previousBar) - rho, rho - std::min(right, nextBar));
            theta = std::clamp(room / std::abs(drho), 0.0, 1.0);
        }
        if (theta * std::abs(drho) > safety * rho) {
            theta = safety * rho / std::abs(drho);
        }
        if (theta * std::abs(d.getTau()) > safety * b.getTau()) {
            theta = safety * b.getTau() / std::abs(d.getTau());
        }

        // Require rho*E - |m|^2/2 > 0 for either sign of the correction.
        // Bound theta^2 by theta in the unfavorable quadratic term (MCL, Eq. 34).
        double q = rho * b.getEnergy();
        double linear = rho * d.getEnergy() + drho * b.getEnergy();
        double quadratic = -drho * d.getEnergy();
        for (int a = 0; a < D; ++a) {
            q -= 0.5 * sqr(b[a]);
            linear -= b[a] * d[a];
            quadratic += 0.5 * sqr(d[a]);
        }
        if (!(rho > 0 && b.getTau() > 0 && q > 0)) {
            throw std::domain_error("Inadmissible LLF intermediate state");
        }
        double const bound = std::abs(linear) + std::max(0.0, quadratic);
        if (theta * bound > safety * q) {
            theta = safety * q / bound;
        }
        return theta;
    }

    template <int N, typename V = double>
    using Line = DgNodal<V, 1, N, Quadrature::gaussLobatto>;

    // Rueda-Ramirez et al. (2022), Eqs. 19 and 21. Use the threshold to
    // switch local density bounds on each line. Positivity is always enforced.
    template <int N>
    auto troubled(auto const &node) {
        using V = std::remove_cvref_t<decltype(node(0).getDensity())>;
        static double const threshold =
            0.5 * std::pow(10.0, -1.8 * std::sqrt(std::sqrt(double(N))));
        std::array<V, N> rho;
        for (int i = 0; i < N; ++i) {
            rho[i] = node(i).getDensity();
        }
        auto const modes = Line<N, V>::toLegendre(rho);
        V energy = sqr(modes[0]);
        decltype(energy > 0.0) flag(false);
        for (int k = 1; k < N; ++k) {
            V const power = sqr(modes[k]);
            energy += power;
            if (k >= N - 2) {
                flag |= power > threshold * energy;
            }
        }
        return flag;
    }

    // Prefix sums of the strong derivative give the N-1 internal DG fluxes.
    // Subtracting the constant part makes a uniform state exact.
    template <int D, int N, typename V>
    std::array<State<D, V>, N - 1> dgFluxes(std::array<State<D, V>, N> const &flux) {
        std::array<State<D, V>, N - 1> result;
        for (int f = 0; f < State<D, V>::kFields; ++f) {
            std::array<V, N> values;
            for (int i = 0; i < N; ++i) {
                values[i] = flux[i][f] - flux[0][f];
            }
            auto const derivative = Line<N, V>::strongDerivative(0, values);
            V current = flux[0][f];
            for (int i = 0; i < N - 1; ++i) {
                current += Line<N, V>::weights[i] * derivative[i];
                result[i][f] = current;
            }
        }
        return result;
    }

    // For each overlapping triple of a cubic LGL line, subtract the middle
    // value from the linear interpolant of its two neighbors. Keep only
    // curvature shared by both triples, using the magnitude of their minmod.
    template <DensityBounds policy, typename V>
    V curvatureAllowance(V a, V b, V c, V d) {
        using std::max;
        using std::min;
        constexpr auto x = Line<4>::nodes;
        constexpr double t = (x[1] - x[0]) / (x[2] - x[0]);
        V const left = (1 - t) * (a - b) + t * (c - b);
        V const right = (1 - t) * (d - c) + t * (b - c);
        auto const common = [](V l, V r) { return max(V(0), min(l, r)) + max(V(0), min(-l, -r)); };
        if constexpr (policy == DensityBounds::cubic) {
            // The residuals sample a common multiple of the cubic's second
            // derivative at 1/3 and 2/3. Extrapolate it to both endpoints.
            return common(2 * left - right, 2 * right - left);
        } else {
            return common(left, right);
        }
    }

    // At a constrained node limit positive and negative antidiffusive
    // increments separately, using the frozen FV predictor throughout.
    template <typename V = double>
    struct DensityBudget {
        using Mask = decltype(V(0) > 0.0);
        V plus = 0, minus = 0;
        Mask troubled = Mask(false);

        void add(V amount, Mask local) {
            using std::max;
            using std::min;
            plus += max(V(0), amount);
            minus += min(V(0), amount);
            troubled |= local;
        }

        void limit(V rho, V lower, V upper) {
            auto const ratio = [&](V room, V amount) {
                auto const active = troubled && (amount > room);
                // Inactive lanes can have exactly zero antidiffusion.
                return select(active, room, V(1)) / select(active, amount, V(1));
            };
            plus = ratio(upper - rho, plus);
            minus = ratio(rho - lower, -minus);
        }
    };

    // A common factor per element preserves its mean. Only lanes failing
    // the pressure, density or tracer bound enter the bisection.
    template <int D, typename V>
    V positivityFactor(
        State<D, V> const &low, State<D, V> const &delta, std::type_identity_t<V> factor) {
        V const floor = 0.1 * low.energyResidual(1.0 / low.getDensity());
        auto const admissible = [&](V theta) {
            State<D, V> const u = low + theta * delta;
            auto const valid =
                u.getDensity() >= 0.1 * low.getDensity() && u.getTau() >= 0.1 * low.getTau();
            return valid && u.energyResidual(1.0 / select(valid, u.getDensity(), V(1))) >= floor;
        };
        auto const ok = admissible(factor);
        if (sx::all_of(ok)) {
            return factor;
        }
        V lo = select(ok, factor, V(0));
        for (int k = 0; k < 24; ++k) {
            V const mid = 0.5 * (lo + factor);
            auto const pass = admissible(mid);
            sx::where(pass, lo) = mid;
            sx::where(!pass, factor) = mid;
        }
        return lo;
    }

    template <int D, int N, DensityBounds policy = DensityBounds::sensor,
        RiemannSolver internal = RiemannSolver::llf>
    struct FluxCorrection {
        static_assert(policy != DensityBounds::boundedCubic, "Initial bounds require SimdHydro");
        static constexpr bool useCurvature =
            policy == DensityBounds::curvature || policy == DensityBounds::cubic;
        static_assert(!useCurvature || N == 4);
        static_assert(internal == RiemannSolver::llf || internal == RiemannSolver::hllc);

        template <typename V>
        using ShockMasks = std::array<decltype(V{} < V{}), D>;

        template <typename V, typename Masks = ShockMasks<V>>
        static State<D, V> lowFlux(State<D, V> const &left, State<D, V> const &right, int axis,
            Masks const &shocks = {}) {
            using Face = EulerState<V, D, internal>;
            return solveRiemannProblem(Face(left), Face(right), axis, shocks[axis]);
        }

        static constexpr int kNodes = ipow(N, D);
        static constexpr int kInternalFaces = D * (kNodes / N) * (N - 1);

        static void forEachLine(auto &&visitLine) {
            int step = 1;
            for (int axis = D - 1; axis >= 0; --axis, step *= N) {
                for (int line = 0; line < kNodes / N; ++line) {
                    int const start = line / step * step * N + line % step;
                    visitLine(axis, start, step);
                }
            }
        }

        // Only the N^D nodes in this element exchange antidiffusive flux.
        // Recompute internal FV fluxes to avoid a grid-sized flux buffer.
        template <bool storedDifferences = false, bool interval = false, typename V,
            typename TimeFlux = std::nullptr_t, typename Masks = ShockMasks<V>>
        static V apply(auto const &input, auto const &predicted, auto const &bounds,
            std::array<double, N> const &scale, std::array<State<D, V>, kNodes> &delta,
            Statistics &trial, double relativeCap, TimeFlux const &timeFlux = nullptr,
            Masks const &shocks = {}) {
            // The gravity provider already stores every augmented difference.
            // Read just its mass for the budget, then scatter directly from
            // the provider without a second array of packed face fluxes.
            constexpr bool coupled = requires { timeFlux.scatter(timeFlux(0), 0); };
            static_assert(!coupled || storedDifferences);
            using std::max;
            using std::min;
            using Gas = State<D, V>;
            if constexpr (sx::is_simd_v<V>) {
                trial.interfaces += kInternalFaces * V::size();
            } else {
                trial.interfaces += kInternalFaces;
            }
            // Constant elements have identical DG and FV internal fluxes.
            auto const constant = [&](int i) {
                for (int f = 0; f < Gas::kFields; ++f) {
                    if (!sx::all_of(input(i)[f] == input(0)[f])) {
                        return false;
                    }
                }
                return true;
            };
            int first = 1;
            // Boundary fluxes can change an initially constant element after one FV substep.
            // A later FV input can be uniform even when the ADER predictor is not.
            while (!storedDifferences && !interval && first < kNodes && constant(first)) {
                ++first;
            }
            if (first == kNodes) {
                return V(1);
            }
            std::array<DensityBudget<V>, kNodes> budget{};
            std::array<V, useCurvature ? kNodes : 0> allowance{};
            std::array<Gas, coupled ? 0 : kInternalFaces> flux;
            int edge = 0;
            forEachLine([&](int axis, int start, int step) {
                auto const node = [&](int i) -> decltype(auto) { return input(start + i * step); };
                typename DensityBudget<V>::Mask local(true);
                if constexpr (policy == DensityBounds::sensor) {
                    local = detail::troubled<N>(node);
                    if constexpr (coupled)
                        timeFlux.active += sx::popcount(local);
                } else if constexpr (useCurvature) {
                    V const room = curvatureAllowance<policy>(node(0).getDensity(),
                        node(1).getDensity(), node(2).getDensity(), node(3).getDensity());
                    for (int k = 0; k < N; ++k) {
                        allowance[start + k * step] += room;
                    }
                }
                if constexpr (!storedDifferences) {
                    std::array<Gas, N> physical;
                    std::array<V, N> speed;
                    for (int k = 0; k < N; ++k) {
                        physical[k] = node(k).flux(axis);
                        if constexpr (internal == RiemannSolver::llf) {
                            auto const waves = node(k).eigenvalues(axis);
                            speed[k] = max(-waves.lower(), waves.upper());
                        }
                    }
                    auto const high = [&] {
                        if constexpr (std::is_same_v<TimeFlux, std::nullptr_t>) {
                            return detail::dgFluxes<D, N>(physical);
                        } else {
                            // ADER changes only the target flux. Antidiffusion is
                            // measured against this update's low-order predictor.
                            std::array<Gas, N> average;
                            for (int k = 0; k < N; ++k) {
                                average[k] = timeFlux(start + k * step, axis);
                            }
                            return detail::dgFluxes<D, N>(average);
                        }
                    }();
                    for (int k = 0; k < N - 1; ++k) {
                        auto const low = [&]() -> Gas {
                            if constexpr (internal == RiemannSolver::hllc) {
                                return lowFlux(node(k), node(k + 1), axis, shocks);
                            } else {
                                return 0.5 * (physical[k] + physical[k + 1] -
                                    max(speed[k], speed[k + 1]) * (node(k + 1) - node(k)));
                            }
                        }();
                        flux[edge + k] = high[k] - low;
                    }
                }
                for (int k = 0; k < N - 1; ++k) {
                    int const i = start + k * step;
                    V mass;
                    if constexpr (coupled) {
                        mass = timeFlux.dt * timeFlux.mass(edge++);
                    } else {
                        if constexpr (storedDifferences)
                            flux[edge] = timeFlux(edge);
                        mass = flux[edge++].getDensity();
                    }
                    budget[i].add(-scale[k] * mass, local);
                    budget[i + step].add(scale[k + 1] * mass, local);
                }
            });
            for (int i = 0; i < kNodes; ++i) {
                auto &b = budget[i];
                if (sx::none_of(b.troubled)) {
                    b.plus = b.minus = 1;
                    continue;
                }
                V const rho = predicted(i).getDensity();
                auto const [lower, upper] = bounds(i, rho);
                if constexpr (policy == DensityBounds::curvature) {
                    b.limit(rho, lower - min(allowance[i], relativeCap * lower),
                        upper + min(allowance[i], relativeCap * upper));
                } else if constexpr (policy == DensityBounds::cubic) {
                    b.limit(rho, lower - allowance[i], upper + allowance[i]);
                } else if constexpr (policy == DensityBounds::relaxed) {
                    b.limit(rho, lower * (1 - relativeCap), upper * (1 + relativeCap));
                } else {
                    b.limit(rho, lower, upper);
                }
            }
            edge = 0;
            V limited(0), retained(0);
            forEachLine([&](int, int start, int step) {
                for (int k = 0; k < N - 1; ++k) {
                    int const i = start + k * step;
                    auto const &f = [&]() -> decltype(auto) {
                        if constexpr (coupled)
                            return timeFlux(edge++);
                        else
                            return (flux[edge++]);
                    }();
                    auto const &a = budget[i];
                    auto const &b = budget[i + step];
                    V mass = f.getDensity();
                    if constexpr (policy == DensityBounds::cubic && !coupled) {
                        // A roundoff-sized mass transfer must not limit the transverse
                        // momentum, energy and tracer on this edge. Use the larger of
                        // the two endpoint increments and the smaller density.
                        V const rho = min(predicted(i).getDensity(), predicted(i + step).getDensity());
                        using std::abs;
                        mass = select(abs(mass) * max(scale[k], scale[k + 1]) <= 1.e-12 * rho,
                            V(0), mass);
                    }
                    V theta = select(mass > 0.0, min(a.minus, b.plus),
                        select(mass < 0.0, min(a.plus, b.minus), V(1)));
                    if constexpr (coupled) {
                        if constexpr (requires { timeFlux.audit(edge - 1, i, step, k, theta); })
                            timeFlux.audit(edge - 1, i, step, k, theta);
                        // The augmented energy flux has one mass limiter, but the
                        // potential energy removed from it differs at each endpoint.
                        V const weight = timeFlux.dt * theta;
                        delta[i] -= (weight * scale[k]) * timeFlux.scatter(f, i);
                        delta[i + step] += (weight * scale[k + 1]) * timeFlux.scatter(f, i + step);
                    } else {
                        delta[i] -= (theta * scale[k]) * f;
                        delta[i + step] += (theta * scale[k + 1]) * f;
                    }
                    sx::where(theta < 1.0, limited) += V(1);
                    retained += theta;
                }
            });
            V factor(1);
            for (int i = 0; i < kNodes; ++i) {
                factor = positivityFactor(predicted(i), delta[i], factor);
            }
            if constexpr (sx::is_simd_v<V>) {
                // The stellar audit reports positivity cuts separately.
                if constexpr (!coupled)
                    sx::where(factor < 1.0, limited) = V(kInternalFaces);
                trial.limited += size_t(sx::reduce(limited));
                trial.fvWeight += sx::reduce(V(kInternalFaces) - factor * retained);
                trial.rescales += sx::popcount(factor < 1.0);
            } else {
                trial.limited += factor < 1 ? kInternalFaces : size_t(limited);
                trial.fvWeight += kInternalFaces - factor * retained;
                trial.rescales += factor < 1;
            }
            return factor;
        }
    };

    template <int D, typename V>
    V checkPredictor(State<D, V> const &low, int stage) {
        if (!sx::all_of(low.getDensity() > 0)) {
            throw std::domain_error(
                "Nonpositive predictor density in stage " + std::to_string(stage));
        }
        if (!sx::all_of(low.getTau() > 0)) {
            throw std::domain_error(
                "Nonpositive predictor tracer in stage " + std::to_string(stage));
        }
        V const pressure = State<D, V>::kGammaMinusOne * low.energyResidual(1 / low.getDensity());
        if (!sx::all_of(pressure > 0)) {
            throw std::domain_error(
                "Nonpositive predictor pressure in stage " + std::to_string(stage));
        }
        return pressure;
    }

    template <int D, int N>
    struct Mesh {
        using DG = Line<N>;
        using State = detail::State<D>;
        size_t width_;

        // Mesh-scale cap inspired by Guermond, Popov & Tomas (2019), §7.6.
        // Normalize the element width by the length of the domain.
        double relativeCap_;

        explicit Mesh(int cells)
          : width_(checkedWidth(cells))
          , relativeCap_(h() * std::sqrt(h())) {}

        double h() const {
            return double(N) / width_;
        }

        static size_t checkedWidth(int cells) {
            if (cells < 1) {
                throw std::invalid_argument("Expected at least one element");
            }
            size_t const width = size_t(cells) * N;
            size_t capacity = std::vector<State>().max_size();
            for (int d = 0; d < D; ++d) {
                capacity /= width;
            }
            if (!capacity) {
                throw std::length_error("Nodal grid too large");
            }
            return width;
        }

        // The callback receives the physical coordinates and the volume weight.
        void visit(auto &&callback) const {
            for (size_t i = 0; i < ipow(width_, D); ++i) {
                std::array<double, D> x;
                double weight = 1;
                size_t index = i;
                for (int a = D - 1; a >= 0; --a) {
                    size_t const k = index % width_;
                    index /= width_;
                    x[a] = (k / N + 0.5 * (1 + DG::nodes[k % N])) * h();
                    weight *= 0.5 * h() * DG::weights[k % N];
                }
                callback(i, x, weight);
            }
        }

        State integrate(auto const &values) const {
            std::array<long double, State::kFields> integral{};
            visit([&](size_t i, auto const &, double w) {
                auto const &u = values[i];
                for (int f = 0; f < State::kFields; ++f) {
                    integral[f] += w * u[f];
                }
            });
            State sum;
            std::copy(integral.begin(), integral.end(), sum.begin());
            return sum;
        }
    };
}    // namespace detail

// Each axis stores adjacent elements in order, retaining both copies of a
// Lobatto endpoint. The last axis varies fastest. The domain is [0,1]^D.
template <int D, int N, DensityBounds policy = DensityBounds::sensor>
class Hydro : private detail::Mesh<D, N> {
    using Mesh = detail::Mesh<D, N>;
    using Mesh::h;
    using Mesh::width_;
    static_assert(D >= 1 && D <= 3 && N >= 1 && N <= 4);

public:
    using State = detail::State<D>;
    using DG = detail::Line<N>;
    using Grid = std::vector<State>;

    explicit Hydro(int cells, Method method = Method::limited)
      : Mesh(cells)
      , method_(method)
      , state_(ipow(width_, D))
      , stage_(state_.size())
      , rhs_(state_.size()) {}

    Grid const &state() const {
        return state_;
    }
    Statistics const &statistics() const {
        return statistics_;
    }

    using Mesh::visit;

    void initialize(auto &&initial) {
        visit([&](size_t i, auto const &x, double) {
            state_[i] = initial(x, i);
            checkState(state_[i]);
        });
        statistics_ = {};
    }

    State integral() const {
        return this->integrate(state_);
    }

    double advance(double remaining) {
        return advance(remaining, method_ == Method::fct ? 0.5 / (2 * N - 1) : 0.8);
    }

    // FCT uses the element Courant number dt * sum(max speed) / h.
    // The other methods use a fraction of the subcell convexity bound.
    double advance(double remaining, double cfl) {
        if (!(remaining > 0 && cfl > 0 && cfl <= 1)) {
            throw std::invalid_argument("Expected positive time remaining and 0 < CFL <= 1");
        }
        if (method_ == Method::fct) {
            return advanceFct(remaining, cfl);
        }
        double dt = remaining;
        for (;;) {
            Statistics trial;
            dt = std::min(dt, cfl / residual(state_, trial));
            if (!(dt > 0)) {
                throw std::runtime_error("Nodal step underflow");
            }
            for (size_t i = 0; i < state_.size(); ++i) {
                stage_[i] = state_[i] + dt * rhs_[i];
                checkState(stage_[i]);
            }
            bool retry = false;
            for (double const beta : {0.25, 2.0 / 3.0}) {
                double const rate = residual(stage_, trial);
                if (dt * rate > 1) {
                    dt = std::min(0.9 * dt, cfl / rate);
                    retry = true;
                    break;
                }
                for (size_t i = 0; i < state_.size(); ++i) {
                    stage_[i] = state_[i] + beta * ((stage_[i] - state_[i]) + dt * rhs_[i]);
                    checkState(stage_[i]);
                }
            }
            if (!retry) {
                state_.swap(stage_);
                statistics_.interfaces += trial.interfaces;
                statistics_.limited += trial.limited;
                statistics_.fvWeight += trial.fvWeight;
                return dt;
            }
        }
    }

private:
    using Edge = detail::Edge<D>;
    Method method_;
    Grid state_, stage_, rhs_;
    Statistics statistics_;

    static void checkState(State const &u) {
        if (!u.sanityCheck() || !(u.energyResidual(1.0 / u.getDensity()) > 0)) {
            if (!(u.getDensity() > 0)) {
                throw std::domain_error("Nonpositive nodal density");
            }
            if (!(u.getTau() > 0)) {
                throw std::domain_error("Nonpositive nodal entropy tracer");
            }
            throw std::domain_error("Nonpositive nodal internal energy");
        }
    }

    // The LLF forward Euler update supplies both the baseline and the stencil
    // for the density bounds. No corrections cross an element boundary.
    double advanceFct(double remaining, double courant) {
        Statistics trial;
        double dt = remaining;
        int stage = 0;
        for (double const beta : {1.0, 0.25, 2.0 / 3.0}) {
            ++stage;
            auto const &input = beta == 1 ? state_ : stage_;
            double const speeds = residual<true>(input, trial);
            if (beta == 1) {
                dt = std::min(dt, courant * h() / speeds);
                if (!(dt > 0)) {
                    throw std::runtime_error("FCT step underflow");
                }
            }
            for (size_t i = 0; i < input.size(); ++i) {
                auto &low = rhs_[i];
                low = input[i] + dt * low;
                trial.minPredictorPressure =
                    std::min(trial.minPredictorPressure, detail::checkPredictor(low, stage));
            }
            correct(input, dt, beta, trial);
        }
        state_.swap(stage_);
        statistics_.accept(trial);
        return dt;
    }

    using Correction = detail::FluxCorrection<D, N, policy>;
    static constexpr int kNodes = Correction::kNodes;

    void correct(Grid const &input, double dt, double beta, Statistics &trial) {
        std::array<double, N> scale;
        for (int k = 0; k < N; ++k) {
            scale[k] = 2 * dt / (h() * DG::weights[k]);
        }
        std::array<size_t, kNodes> offsets{};
        for (int i = 0; i < kNodes; ++i) {
            size_t stride = 1;
            int index = i;
            for (int d = 0; d < D; ++d) {
                offsets[i] += (index % N) * stride;
                stride *= width_;
                index /= N;
            }
        }
        for (size_t cell = 0; cell < input.size() / kNodes; ++cell) {
            size_t base = 0, stride = N, index = cell;
            for (int d = 0; d < D; ++d) {
                base += index % (width_ / N) * stride;
                index /= width_ / N;
                stride *= width_;
            }
            auto const at = [&](int i) { return base + offsets[i]; };
            std::array<State, kNodes> delta{};
            auto const bounds = [&](int i, double rho) {
                size_t const j = at(i);
                double lower = rho, upper = rho;
                size_t stride = 1;
                for (int d = 0; d < D; ++d, stride *= width_) {
                    size_t const x = j / stride % width_;
                    size_t const left = x ? j - stride : j + (width_ - 1) * stride;
                    size_t const right = x + 1 < width_ ? j + stride : j - (width_ - 1) * stride;
                    for (size_t const k : {left, right}) {
                        lower = std::min(lower, rhs_[k].getDensity());
                        upper = std::max(upper, rhs_[k].getDensity());
                    }
                }
                return std::pair{lower, upper};
            };
            double const factor =
                Correction::apply([&](int i) -> State const & { return input[at(i)]; },
                    [&](int i) -> State const & { return rhs_[at(i)]; }, bounds, scale, delta,
                    trial, this->relativeCap_);
            for (int i = 0; i < kNodes; ++i) {
                size_t const j = at(i);
                State const fe = rhs_[j] + factor * delta[i];
                checkState(fe);
                auto &result = stage_[j];
                result = beta == 1 ? fe : state_[j] + beta * (fe - state_[j]);
#ifdef NDEBUG
                if (beta != 1) // Otherwise this is the checked forward Euler state.
#endif
                    checkState(result);
                trial.minDensity = std::min(trial.minDensity, result.getDensity());
                trial.minTau = std::min(trial.minTau, result.getTau());
                trial.minPressure = std::min(trial.minPressure,
                    State::kGammaMinusOne * result.energyResidual(1 / result.getDensity()));
            }
        }
    }

    // Sum of directional maximum rates bounds the unsplit multidimensional update.
    template <bool predict = false>
    double residual(Grid const &u, Statistics &stats) {
        double rate = 0;
        size_t stride = 1;
        for (int axis = D - 1; axis >= 0; --axis, stride *= width_) {
            double maximum = 0;
            for (size_t base = 0; base < u.size(); base += stride * width_) {
                for (size_t offset = 0; offset < stride; ++offset) {
                    maximum =
                        std::max(maximum, sweep<predict>(u, base + offset, stride, axis, stats));
                }
            }
            rate += maximum;
        }
        return rate;
    }

    template <bool predict>
    double sweep(Grid const &u, size_t start, size_t stride, int axis, Statistics &stats) {
        auto const speed = [axis](State const &s) {
            auto const waves = s.eigenvalues(axis);
            return std::max(-waves.lower(), waves.upper());
        };
        size_t const end = start + width_ * stride;
        auto const &last = u[end - stride];
        State firstFlux = u[start].flux(axis);
        double firstSpeed = speed(u[start]);
        Edge const periodic = detail::interface(
            last, u[start], last.flux(axis), firstFlux, std::max(speed(last), firstSpeed));
        Edge left = periodic;
        double rate = 0;
        for (size_t base = start; base < end; base += N * stride) {
            auto const node = [&](int i) -> State const & { return u[base + i * stride]; };
            std::array<Edge, N + 1> edges;
            std::array<State, N> flux;
            edges[0] = left;
            flux[0] = firstFlux;
            double priorSpeed = firstSpeed;
            for (int i = 1; i < N; ++i) {
                flux[i] = node(i).flux(axis);
                double const nextSpeed = speed(node(i));
                edges[i] = detail::interface(
                    node(i - 1), node(i), flux[i - 1], flux[i], std::max(priorSpeed, nextSpeed));
                priorSpeed = nextSpeed;
            }
            if (base + N * stride == end) {
                edges[N] = periodic;
            } else {
                firstFlux = node(N).flux(axis);
                firstSpeed = speed(node(N));
                edges[N] = detail::interface(
                    node(N - 1), node(N), flux[N - 1], firstFlux, std::max(priorSpeed, firstSpeed));
            }
            left = edges[N];
            if constexpr (N > 1 && !predict) {
                stats.interfaces += N - 1;
                if (method_ == Method::fv) {
                    stats.fvWeight += N - 1;
                    stats.limited += N - 1;
                } else {
                    bool const local = method_ == Method::limited ||
                        (method_ == Method::sensor && detail::troubled<N>(node));
                    auto const high = detail::dgFluxes<D, N>(flux);
                    for (int i = 1; i < N; ++i) {
                        auto &edge = edges[i];
                        if (method_ == Method::dg) {
                            edge.flux = high[i - 1];
                            continue;
                        }
                        State const delta = high[i - 1] - edge.flux;
                        double const theta = detail::fraction(edge.bar, delta / edge.speed,
                            node(i - 1).getDensity(), node(i).getDensity(),
                            edges[i - 1].bar.getDensity(), edges[i + 1].bar.getDensity(), local);
                        edge.flux = theta == 1 ? high[i - 1] : edge.flux + theta * delta;
                        stats.limited += theta < 1;
                        stats.fvWeight += 1 - theta;
                    }
                }
            }
            for (int i = 0; i < N; ++i) {
                double const scale = 2 / (h() * DG::weights[i]);
                if constexpr (predict) {
                    rate = std::max(rate, edges[i].speed);
                } else {
                    rate = std::max(rate, scale * (edges[i].speed + edges[i + 1].speed));
                }
                auto &out = rhs_[base + i * stride];
                State const update = scale * (edges[i].flux - edges[i + 1].flux);
                if (axis == D - 1) {
                    out = update;
                } else {
                    out += update;
                }
            }
        }
        return rate;
    }
};

}    // namespace nodal
