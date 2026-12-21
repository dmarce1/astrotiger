// Periodic LGL-DGSEM hydro experiment with conservative subcell flux limiting.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <vector>

#include "dg/dg_nodal.hpp"
#include "euler_state.hpp"

namespace nodal {

enum class Method { limited, sensor, dg, fv };

struct Statistics {
    size_t interfaces = 0;
    size_t limited = 0;
    double fvWeight = 0;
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

    // SSPRK(3,3). Recheck the forward Euler bound before each stage.
    double advance(double remaining, double cfl = 0.8) {
        if (!(remaining > 0 && cfl > 0 && cfl <= 1)) {
            throw std::invalid_argument("Expected positive time remaining and 0 < CFL <= 1");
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

    // Sum of directional maximum rates bounds the unsplit multidimensional update.
    double residual(Grid const &u, Statistics &stats) {
        double rate = 0;
        size_t stride = 1;
        for (int axis = D - 1; axis >= 0; --axis, stride *= width_) {
            double maximum = 0;
            for (size_t base = 0; base < u.size(); base += stride * width_) {
                for (size_t offset = 0; offset < stride; ++offset) {
                    maximum = std::max(maximum, sweep(u, base + offset, stride, axis, stats));
                }
            }
            rate += maximum;
        }
        return rate;
    }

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
            if constexpr (N > 1) {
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
                rate = std::max(rate, scale * (edges[i].speed + edges[i + 1].speed));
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
