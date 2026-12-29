// Periodic Valencia evolution shared by the scalar and SVT Poisson gauges.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

#include "linear_gr_poisson.hpp"

namespace linear_gr::poisson {

struct Parameters {
    double gamma = 5.0 / 3;
    bool limiter = true;
    double shockThreshold = 0.2;
    valencia::Atmosphere atmosphere{};

    void validate() const {
        valencia::Parameters{.gamma = gamma, .limiter = limiter,
            .shockThreshold = shockThreshold, .atmosphere = atmosphere}.validate();
    }
};

namespace detail {

template <int D, int N>
struct Scalar : Solver<D, N> {
    using Solver<D, N>::Solver;
    using Node = State;
    using Slice = Metric;
    using Gradient = Derivatives<D>;
    static constexpr bool waves = false;

    static double volume(Potentials u) {
        double const b = 1 - 2 * u.psi;
        return b * std::sqrt(b);
    }

    static double speed(Potentials u) {
        return std::sqrt((1 + 2 * u.phi) / (1 - 2 * u.psi));
    }
};

} // namespace detail

template <int D, int N, class Gravity = detail::Scalar<D, N>>
class Dg {
    using State = typename Gravity::Node;
    using Metric = typename Gravity::Slice;
    using Gradient = typename Gravity::Gradient;
    using Space = DgNodal<double, 1, N, detail::rule<N>>;
    using Spatial = dg_detail::NodalMatrices<N, detail::rule<N>>;
    static constexpr int points = kSquareSize<D, N>;
    using Fluid = valencia::Conserved;
    using Element = std::array<State, points>;
    using Flux = std::array<Fluid, D>;
    using Limiter = valencia::detail::Limiter<D, N, Fluid, Metric>;
    int cells_;
    Parameters params_;
    double length_, dx_;
    Gravity gravity_;
    Limiter limiter_;
    std::vector<Element> elements_, work_;
    std::vector<std::array<Fluid, points>> original_;
    std::vector<std::array<Gradient, points>> gradients_;
    bool ready_ = false;

    void requireState() const {
        if (!ready_) {
            throw std::logic_error("Initialize the Poisson-gauge GRHD grid first");
        }
    }

    void visit(auto &&action) const {
        for (std::size_t c = 0; c < elements_.size(); ++c) {
            for (int p = 0; p < points; ++p) {
                std::array<double, 3> x{};
                double weight = 1;
                auto cell = c;
                int node = p;
                for (int d = D - 1; d >= 0; --d) {
                    x[d] = dx_ * (cell % cells_ + 0.5 * (1 + Space::nodes[node % N]));
                    weight *= 0.5 * dx_ * Space::weights[node % N];
                    cell /= cells_;
                    node /= N;
                }
                action(c, p, x, weight);
            }
        }
    }

    // Valencia stores sqrt(gamma) times its conserved densities. Iterate
    // the algebraic volume conversion with the scalar constraint at fixed
    // conserved state. The SVT tensor is fixed during this iteration.
    void constrain() {
        auto field = [&](std::size_t c, int p) -> auto & { return work_[c][p].geometry; };
        auto derivative = [&](std::size_t c, int p) -> auto & { return gradients_[c][p]; };
        bool checkFloors = false;
        for (int iteration = 0; ; ++iteration) {
            if (iteration == 32) {
                throw std::runtime_error("Scalar gravity density conversion did not converge");
            }
            // E is the sum of the two densitized energies divided by sqrt(gamma).
            // No primitive recovery or stress transforms during iteration.
            gravity_.template solve<true>([&](std::size_t c, int p) {
                auto const &u = elements_[c][p];
                double const e = (u.fluid[valencia::mass] + u.fluid[valencia::tau]) /
                    Gravity::volume(u.geometry);
                return detail::Matter{e, {}, {}};
            }, field, derivative);
            double change = 0;
            for (std::size_t c = 0; c < elements_.size(); ++c) {
                for (int p = 0; p < points; ++p) {
                    double &psi = elements_[c][p].geometry.psi;
                    double const next = field(c, p).psi;
                    poisson::Metric::validate({0., next});
                    change = std::max(change, std::abs(next - psi));
                    psi = next;
                }
            }
            if (change <= 16 * std::numeric_limits<double>::epsilon()) {
                // Changing Psi changes proper density and pressure at fixed
                // densitized matter. Recheck floors in the converged metric
                // without clearing the shock flags or resetting statistics.
                if (checkFloors) {
                    auto floors = params_;
                    floors.limiter = false;
                    auto const before = limiter_.stats.atmosphereResets;
                    limiter_.finish(elements_, work_, cells_, floors, false, {length_, true});
                    if (limiter_.stats.atmosphereResets != before) {
                        // The corrected energy is a new source for Psi.
                        checkFloors = false;
                        continue;
                    }
                }
                break;
            }
            checkFloors = params_.atmosphere.enabled();
        }
        // Cache the velocities once in the idle rate slots for all stress
        // projections. The final solve also refreshes every derivative.
        for (std::size_t c = 0; c < elements_.size(); ++c) {
            for (int p = 0; p < points; ++p) {
                auto const &u = elements_[c][p];
                valencia::Point const gas(Metric{}(u.geometry), u.fluid, params_.gamma);
                auto const &v = gas.primitive.velocity;
                work_[c][p].fluid = {v[0], v[1], v[2], gas.energy, 1 / gas.volume};
            }
        }
        gravity_.solve([&](std::size_t c, int p) {
            auto const &v = work_[c][p].fluid;
            auto const &u = elements_[c][p].fluid;
            return detail::Matter{v[3], {u[0] * v[4], u[1] * v[4], u[2] * v[4]},
                {v[0], v[1], v[2]}};
        }, [&](std::size_t c, int p) -> auto & { return elements_[c][p].geometry; }, derivative);
        for (auto const &cell : elements_) {
            for (auto const &u : cell) {
                Metric::validate(u.geometry);
            }
        }
    }

    // Hydrodynamic volume terms, also used by Valencia's existing subcell
    // fallback. Neither potential has a hyperbolic flux or evolution rate.
    struct Volume {
        template <int Dim>
        static State rhs(State const &u, Gradient const &du, Parameters const &params,
            std::array<Fluid, Dim> &flux, valencia::detail::Bounds *speeds = nullptr) {
            auto const g = slice(u.geometry, du);
            valencia::Point const gas(g, u.fluid, params.gamma);
            for (int d = 0; d < Dim; ++d) {
                flux[d] = gas.flux(g, u.fluid, d);
                if (speeds) {
                    speeds[d] = valencia::Coupled::bounds(g, gas, d);
                }
            }
            return {{}, valencia::sources(g, gas)};
        }
    };

    void volume(std::size_t c) {
        auto const &u = elements_[c];
        auto &rate = work_[c];
        std::array<Flux, points> flux;
        if constexpr (N > 1) {
            if (limiter_.limited(c)) {
                ++limiter_.stats.limitedCells;
                Limiter::template subcells<Volume>(u, rate, flux, params_, 1 / dx_,
                    [&](int p) -> auto const & { return gradients_[c][p]; });
                return;
            }
        }
        for (int p = 0; p < points; ++p) {
            rate[p] = Volume::template rhs<D>(u[p], gradients_[c][p], params_, flux[p]);
        }
        if constexpr (N > 1) {
            for (int d = D - 1, stride = 1; d >= 0; --d, stride *= N) {
                for (int p = 0; p < points; ++p) {
                    int const i = p / stride % N;
                    auto const &row = dg_detail::coefficients<double, Spatial::strong>[i];
                    for (int j = 0; j < N; ++j) {
                        if (i == j) {
                            continue;
                        }
                        auto const &f = flux[p + (j - i) * stride][d];
                        double const factor = -2 * row[j] / dx_;
                        for (std::size_t k = 0; k < f.size(); ++k) {
                            auto &r = rate[p].fluid[k];
                            r = std::fma(factor, f[k] - flux[p][d][k], r);
                        }
                    }
                }
            }
        }
    }

    void faces() {
        double const scale = 2 / (dx_ * Space::weights[0]);
        std::size_t stride = 1;
        for (int d = D - 1; d >= 0; --d, stride *= cells_) {
            for (std::size_t c = 0; c < elements_.size(); ++c) {
                auto const next = (c / stride % cells_ + 1 == std::size_t(cells_)) ?
                    c - (cells_ - 1) * stride : c + stride;
                for (int a = 0; a < points / N; ++a) {
                    int const hi = dgLobattoFaceIndex<D, N - 1>(dg::toFace(d, 1), a);
                    int const lo = dgLobattoFaceIndex<D, N - 1>(dg::toFace(d, -1), a);
                    auto const &l = elements_[c][hi], &r = elements_[next][lo];
                    auto const gl = Metric{}(l.geometry), gr = Metric{}(r.geometry);
                    valencia::Point const left(gl, l.fluid, params_.gamma);
                    valencia::Point const right(gr, r.fluid, params_.gamma);
                    auto const fl = left.flux(gl, l.fluid, d), fr = right.flux(gr, r.fluid, d);
                    auto const sl = valencia::Coupled::bounds(gl, left, d);
                    auto const sr = valencia::Coupled::bounds(gr, right, d);
                    auto const f = valencia::hll(l.fluid, r.fluid, fl, fr,
                        std::min(sl.lower, sr.lower), std::max(sl.upper, sr.upper));
                    for (std::size_t k = 0; k < f.size(); ++k) {
                        work_[c][hi].fluid[k] -= scale * (f[k] - fl[k]);
                        work_[next][lo].fluid[k] -= scale * (fr[k] - f[k]);
                    }
                }
            }
        }
    }

    void stage(double dt, double fraction) {
        for (std::size_t c = 0; c < elements_.size(); ++c) {
            volume(c);
        }
        faces();
        for (std::size_t c = 0; c < elements_.size(); ++c) {
            for (int p = 0; p < points; ++p) {
                auto &u = elements_[c][p].fluid;
                for (std::size_t k = 0; k < u.size(); ++k) {
                    double const predicted = std::fma(dt, work_[c][p].fluid[k], u[k]);
                    double const start = original_[c][p][k];
                    u[k] = fraction == 1 ? predicted : std::fma(fraction, predicted - start, start);
                }
            }
        }
        if constexpr (Gravity::waves) {
            gravity_.advance(dt, fraction, elements_, gradients_);
        }
        limiter_.finish(elements_, work_, cells_, params_, false, {length_, true});
        constrain();
    }

public:
    explicit Dg(int cells, Parameters params = {}, double length = 1)
      : cells_(cells), params_(params), length_(length), dx_(cells > 0 ? length / cells : 0.),
        gravity_(cells, length) {
        params_.validate();
        std::size_t count = 1, scratch = N + 1;
        for (int d = 0; d < D; ++d) {
            if (count > elements_.max_size() / cells_) {
                throw std::length_error("Poisson grid too large");
            }
            scratch = N + 1 + 2 * count; // adjacent and periodic pressure traces
            count *= cells_;
        }
        elements_.resize(count);
        work_.resize(std::max(count, scratch));
        original_.resize(count);
        gradients_.resize(count);
    }

    // The initializer supplies densitized Valencia conserved data.
    void initialize(auto &&initial) {
        ready_ = false;
        visit([&](auto c, int p, auto const &x, double) {
            elements_[c][p] = initial(x);
            Metric::validate(elements_[c][p].geometry);
        });
        if constexpr (Gravity::waves) {
            gravity_.initialize(elements_, gradients_);
        }
        limiter_.finish(elements_, work_, cells_, params_, true, {length_, true});
        constrain();
        ready_ = true;
    }

    void forEachNode(auto &&action) const {
        requireState();
        visit([&](auto c, int p, auto const &x, double w) {
            action(x, elements_[c][p], w, gradients_[c][p]);
        });
    }

    auto const &statistics() const {
        requireState();
        return limiter_.stats;
    }

    double stableStep(double cfl = 0.4) const {
        requireState();
        if (!(cfl > 0 && cfl <= 1)) {
            throw std::invalid_argument("Invalid Poisson GRHD Courant number");
        }
        double speed = 0;
        for (auto const &cell : elements_) {
            for (auto const &u : cell) {
                speed = std::max(speed, Gravity::speed(u.geometry));
            }
        }
        double courant = cfl / (2 * N - 1);
        if constexpr (N > 1) {
            if (params_.limiter) {
                courant = std::min(courant, 1.0 / (N * (N - 1)));
            }
        }
        if constexpr (Gravity::waves) {
            // SSPRK3 is stable for imaginary arguments up to sqrt(3).
            // The grid resolves |k| <= pi N sqrt(D) / dx.
            courant = std::min(courant, 0.5 / N);
        }
        return courant * dx_ / (D * speed);
    }

    // SSPRK(3,3). The atmosphere corrections in intermediate Euler states
    // are blended by the very same coefficients as the conserved variables.
    void step(double dt) {
        requireState();
        if (!(dt > 0 && std::isfinite(dt))) {
            throw std::invalid_argument("Invalid Poisson GRHD step");
        }
        ready_ = false;
        for (std::size_t c = 0; c < elements_.size(); ++c) {
            for (int p = 0; p < points; ++p) {
                original_[c][p] = elements_[c][p].fluid;
            }
        }
        auto &stats = limiter_.stats;
        double const mass = stats.massChange, energy = stats.energyChange;
        for (double fraction : {1., 0.25, 2. / 3}) {
            stats.massChange = mass + fraction * (stats.massChange - mass);
            stats.energyChange = energy + fraction * (stats.energyChange - energy);
            stage(dt, fraction);
        }
        ready_ = true;
    }
};

} // namespace linear_gr::poisson
