// Periodic LGL-DGSEM hydro experiment with conservative subcell flux limiting.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include "dg/dg_nodal.hpp"
#include "euler_state.hpp"

namespace nodal {

enum class Method { limited, sensor, dg, fv, fct };

struct Statistics {
    size_t interfaces = 0;
    size_t limited = 0;
    double fvWeight = 0;
    size_t rescales = 0;
    double minPredictorPressure = std::numeric_limits<double>::infinity();
    double minDensity = std::numeric_limits<double>::infinity();
    double minPressure = std::numeric_limits<double>::infinity();
    double minTau = std::numeric_limits<double>::infinity();
};

namespace detail {

    template <int D>
    using State = EulerState<double, D>;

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

    template <int N>
    using Line = DgNodal<double, 1, N, Quadrature::gaussLobatto>;

    // Rueda-Ramirez et al. (2022), Eqs. 19 and 21. Use the threshold to
    // switch local density bounds on each line. Positivity is always enforced.
    template <int N>
    bool troubled(auto const &node) {
        static double const threshold =
            0.5 * std::pow(10.0, -1.8 * std::sqrt(std::sqrt(double(N))));
        std::array<double, N> rho;
        for (int i = 0; i < N; ++i) {
            rho[i] = node(i).getDensity();
        }
        auto const modes = Line<N>::toLegendre(rho);
        double energy = sqr(modes[0]);
        for (int k = 1; k < N; ++k) {
            double const power = sqr(modes[k]);
            energy += power;
            if (k >= N - 2 && power > threshold * energy) {
                return true;
            }
        }
        return false;
    }

    // Prefix sums of the strong derivative give the N-1 internal DG fluxes.
    // Subtracting the constant part makes a uniform state exact.
    template <int D, int N>
    std::array<State<D>, N - 1> dgFluxes(std::array<State<D>, N> const &flux) {
        std::array<State<D>, N - 1> result;
        for (int f = 0; f < State<D>::kFields; ++f) {
            std::array<double, N> values;
            for (int i = 0; i < N; ++i) {
                values[i] = flux[i][f] - flux[0][f];
            }
            auto const derivative = Line<N>::strongDerivative(0, values);
            double current = flux[0][f];
            for (int i = 0; i < N - 1; ++i) {
                current += Line<N>::weights[i] * derivative[i];
                result[i][f] = current;
            }
        }
        return result;
    }

    // At a troubled node constrain positive and negative antidiffusive
    // increments separately, using the unmodified LLF predictor throughout.
    struct DensityBudget {
        double plus = 0, minus = 0;
        bool troubled = false;

        void add(double amount, bool local) {
            plus += std::max(0.0, amount);
            minus += std::min(0.0, amount);
            troubled |= local;
        }

        void limit(double rho, double lower, double upper) {
            plus = plus > upper - rho ? (upper - rho) / plus : 1;
            minus = minus < lower - rho ? (lower - rho) / minus : 1;
        }
    };

    // The admissible set is convex. Scaling all internal flux corrections
    // together preserves the element mean and the linear density bounds.
    template <int D>
    double positivityFactor(State<D> const &low, State<D> const &delta, double factor) {
        double const floor = 0.1 * low.energyResidual(1 / low.getDensity());
        auto const admissible = [&](double theta) {
            State<D> const u = low + theta * delta;
            return u.getDensity() >= 0.1 * low.getDensity() && u.getTau() >= 0.1 * low.getTau() &&
                u.energyResidual(1 / u.getDensity()) >= floor;
        };
        if (admissible(factor)) {
            return factor;
        }
        double lo = 0;
        for (int k = 0; k < 24; ++k) {
            double const mid = 0.5 * (lo + factor);
            if (admissible(mid)) {
                lo = mid;
            } else {
                factor = mid;
            }
        }
        return lo;
    }

}    // namespace detail

// Each axis stores adjacent elements in order, retaining both copies of a
// Lobatto endpoint. The last axis varies fastest. The domain is [0,1]^D.
template <int D, int N>
class Hydro {
    static_assert(D >= 1 && D <= 3 && N >= 1 && N <= 4);

public:
    using State = detail::State<D>;
    using DG = detail::Line<N>;
    using Grid = std::vector<State>;

    explicit Hydro(int cells, Method method = Method::limited)
      : width_(checkedWidth(cells))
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

    // The callback receives the physical coordinates and the volume weight.
    void visit(auto &&callback) const {
        for (size_t i = 0; i < state_.size(); ++i) {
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

    void initialize(auto &&initial) {
        visit([&](size_t i, auto const &x, double) {
            state_[i] = initial(x, i);
            checkState(state_[i]);
        });
        statistics_ = {};
    }

    State integral() const {
        std::array<long double, State::kFields> integral{};
        visit([&](size_t i, auto const &, double w) {
            for (int f = 0; f < State::kFields; ++f) {
                integral[f] += w * state_[i][f];
            }
        });
        State sum;
        std::copy(integral.begin(), integral.end(), sum.begin());
        return sum;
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
    size_t width_;
    Method method_;
    Grid state_, stage_, rhs_;
    Statistics statistics_;

    double h() const {
        return double(N) / width_;
    }

    static size_t checkedWidth(int cells) {
        if (cells < 1) {
            throw std::invalid_argument("Expected at least one element");
        }
        size_t const width = size_t(cells) * N;
        size_t capacity = Grid().max_size();
        for (int d = 0; d < D; ++d) {
            capacity /= width;
        }
        if (!capacity) {
            throw std::length_error("Nodal grid too large");
        }
        return width;
    }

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
        for (double const beta : {1.0, 0.25, 2.0 / 3.0}) {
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
                if (!(low.getDensity() > 0)) {
                    throw std::domain_error("Nonpositive LLF predictor density");
                }
                if (!(low.getTau() > 0)) {
                    throw std::domain_error("Nonpositive LLF predictor tracer");
                }
                double const pressure =
                    State::kGammaMinusOne * low.energyResidual(1 / low.getDensity());
                if (!(pressure > 0)) {
                    throw std::domain_error(beta == 1 ? "Nonpositive LLF pressure in stage 1" :
                            beta == 0.25              ? "Nonpositive LLF pressure in stage 2" :
                                                        "Nonpositive LLF pressure in stage 3");
                }
                trial.minPredictorPressure = std::min(trial.minPredictorPressure, pressure);
            }
            correct(input, dt, beta, trial);
        }
        state_.swap(stage_);
        statistics_.interfaces += trial.interfaces;
        statistics_.limited += trial.limited;
        statistics_.fvWeight += trial.fvWeight;
        statistics_.rescales += trial.rescales;
        statistics_.minPredictorPressure =
            std::min(statistics_.minPredictorPressure, trial.minPredictorPressure);
        statistics_.minDensity = std::min(statistics_.minDensity, trial.minDensity);
        statistics_.minPressure = std::min(statistics_.minPressure, trial.minPressure);
        statistics_.minTau = std::min(statistics_.minTau, trial.minTau);
        return dt;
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
    // Recompute internal LLF fluxes to avoid a grid-sized flux buffer.
    double correctElement(Grid const &input, auto const &at, std::array<double, N> const &scale,
        std::array<State, kNodes> &delta, Statistics &trial) const {
        trial.interfaces += kInternalFaces;
        bool uniform = true;
        for (int i = 1; i < kNodes; ++i) {
            if (input[at(i)] != input[at(0)]) {
                uniform = false;
                break;
            }
        }
        if (uniform) {
            return 1;
        }
        std::array<detail::DensityBudget, kNodes> budget{};
        std::array<State, kInternalFaces> flux;
        int edge = 0;
        forEachLine([&](int axis, int start, int step) {
            auto const node = [&](int i) -> State const & { return input[at(start + i * step)]; };
            bool const local = detail::troubled<N>(node);
            std::array<State, N> physical;
            std::array<double, N> speed;
            for (int k = 0; k < N; ++k) {
                physical[k] = node(k).flux(axis);
                auto const waves = node(k).eigenvalues(axis);
                speed[k] = std::max(-waves.lower(), waves.upper());
            }
            auto const high = detail::dgFluxes<D, N>(physical);
            for (int k = 0; k < N - 1; ++k) {
                int const i = start + k * step;
                auto const low = detail::interface(node(k), node(k + 1), physical[k],
                    physical[k + 1], std::max(speed[k], speed[k + 1]));
                auto &difference = flux[edge++];
                difference = high[k] - low.flux;
                budget[i].add(-scale[k] * difference.getDensity(), local);
                budget[i + step].add(scale[k + 1] * difference.getDensity(), local);
            }
        });
        for (int i = 0; i < kNodes; ++i) {
            auto &b = budget[i];
            if (!b.troubled) {
                b.plus = b.minus = 1;
                continue;
            }
            size_t const j = at(i);
            double const rho = rhs_[j].getDensity();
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
            b.limit(rho, lower, upper);
        }
        edge = 0;
        size_t limited = 0;
        double retained = 0;
        forEachLine([&](int, int start, int step) {
            for (int k = 0; k < N - 1; ++k) {
                int const i = start + k * step;
                auto const &f = flux[edge++];
                auto const &a = budget[i];
                auto const &b = budget[i + step];
                double const theta = f.getDensity() > 0 ? std::min(a.minus, b.plus) :
                    f.getDensity() < 0                  ? std::min(a.plus, b.minus) :
                                                          1;
                delta[i] -= (theta * scale[k]) * f;
                delta[i + step] += (theta * scale[k + 1]) * f;
                limited += theta < 1;
                retained += theta;
            }
        });
        double factor = 1;
        for (int i = 0; i < kNodes; ++i) {
            factor = detail::positivityFactor(rhs_[at(i)], delta[i], factor);
        }
        trial.limited += factor < 1 ? kInternalFaces : limited;
        trial.fvWeight += kInternalFaces - factor * retained;
        trial.rescales += factor < 1;
        return factor;
    }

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
            double const factor = correctElement(input, at, scale, delta, trial);
            for (int i = 0; i < kNodes; ++i) {
                size_t const j = at(i);
                State const fe = rhs_[j] + factor * delta[i];
                checkState(fe);
                auto &result = stage_[j];
                result = beta == 1 ? fe : state_[j] + beta * (fe - state_[j]);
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
