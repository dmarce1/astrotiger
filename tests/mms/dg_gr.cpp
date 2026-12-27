#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#ifdef ASTROTIGER_NUCLEAR
#include "burn.hpp"
#include "dg_reactive.hpp"
#include "nuclear.hpp"
#endif
#include "dg.hpp"
#include "fo_ccz4_dg.hpp"
#include "grmhd_coupled.hpp"
#include "physics.hpp"
#include "spectral.hpp"
#include "valencia_coupled.hpp"

namespace manufactured::dg {
namespace {
    namespace gr = fo_ccz4;
    constexpr double length = std::numbers::sqrt3;
    constexpr double speed = 0.5;
    constexpr double normal = 1 / length;
    constexpr std::array<double, 3> transverse{
        1 / std::numbers::sqrt2, -1 / std::numbers::sqrt2, 0};

    // Rotate the longitudinal x and transverse y axes to n=(1,1,1)/sqrt(3)
    // and b=(1,-1,0)/sqrt(2). Both the prescribed state and its residual
    // are diagonal in that frame. The box spans one cycle along each axis.
    // See FoCcz4Wave.ObliqueHarmonicGauge and the exactGr stress tensor.
    template <class State>
    State rotate(Physics const& model, In row) {
        auto const g = model.metric(row);
        State u{};
        for (int f : {gr::logAlpha, gr::logPhi, gr::K, gr::theta}) {
            u[f] = g[f];
        }
        for (int i = 0; i < 3; ++i) {
            for (int f : {gr::A, gr::P, gr::gammaHat}) {
                u[f + i] = normal * g[f];
            }
            for (int j = i; j < 3; ++j) {
                auto tensor = [&](int start) {
                    double const x = g[start + gr::metric(0, 0)];
                    double const y = g[start + gr::metric(1, 1)];
                    double const z = g[start + gr::metric(2, 2)];
                    return (i == j ? z : 0) + (x - z) / 3 +
                        transverse[i] * transverse[j] * (y - z);
                };
                u[gr::metric(i, j)] = tensor(0);
                u[gr::at(i, j)] = tensor(gr::at(0, 0));
                for (int k = 0; k < 3; ++k) {
                    u[gr::D(k, i, j)] = normal * tensor(gr::D(0, 0, 0));
                }
            }
        }
        if constexpr (requires { u.fluid; }) {
            auto const v = model.gas(row);
            u.fluid[valencia::mass] = v[valencia::mass];
            u.fluid[valencia::tau] = v[valencia::tau];
            for (int i = 0; i < 3; ++i) {
                u.fluid[i] = normal * v[0];
                if constexpr (std::is_same_v<State, grmhd::State>) {
                    u.fluid[grmhd::magnetic + i] = transverse[i] * v[grmhd::magnetic + 1];
                }
            }
#ifdef ASTROTIGER_NUCLEAR
            if constexpr (std::is_same_v<State, Reactive::State>) {
                auto const species = model.fuel(row);
                std::copy(species.begin(), species.end(), u.fluid.begin() + v.size());
            }
#endif
        }
        return u;
    }

    // Differentiate the physical profile once. The predictor and corrector
    // sample this common periodic table at their actual space-time nodes.
    struct Profile {
        static constexpr int samples = 256;
        static constexpr std::size_t maxFluid = grmhd::Conserved{}.size();
#ifdef ASTROTIGER_NUCLEAR
        static constexpr std::size_t maxFields = gr::State{}.size() +
            std::max(maxFluid, valencia::Conserved{}.size() + ::nuclear::count);
#else
        static constexpr std::size_t maxFields = gr::State{}.size() + maxFluid;
#endif
        using Row = std::array<double, maxFields>;
        Physics const& model;
        Physics withoutBurn;
        std::vector<double> forcing;

        explicit Profile(Physics const& physics)
          : model(physics)
          , withoutBurn(physics)
          , forcing(samples * model.fields) {
            withoutBurn.fuel = {};
            std::vector<double> source(forcing.size());
            for (int i = 0; i < samples; ++i) {
                Row state{};
                auto const flux = Out(forcing).subspan(i * model.fields, model.fields);
                auto const rhs = Out(source).subspan(i * model.fields, model.fields);
                auto const values = Out(state).first(model.fields);
                model.exact(double(i) / samples, 0, values, flux, rhs);
                if (model.fuel) {
                    // At rest the species flux vanishes. Manufacture the full
                    // derivative of D X_i and subtract D alpha R_i, W=1.
                    double const d = model.gas(values)[valencia::mass];
                    for (double& x : model.fuel(values)) {
                        x *= d;
                    }
                    for (double& r : model.fuel(rhs)) {
                        r *= d;
                    }
                }
                for (std::size_t j = 0; j < model.fields; ++j) {
                    flux[j] -= speed * state[j];
                }
            }
            differentiate(forcing, samples);
            for (std::size_t j = 0; j < forcing.size(); ++j) {
                forcing[j] -= source[j];
            }
        }

        template <class State>
        State solution(double phase) const {
            Row state{}, flux{}, source{};
            auto const values = Out(state).first(model.fields);
            withoutBurn.exact(phase, 0, values, Out(flux).first(model.fields),
                Out(source).first(model.fields));
#ifdef ASTROTIGER_NUCLEAR
            if (model.fuel) {
                composition(
                    2 * std::numbers::pi * phase, model.fuel(values), model.fuel(Out(flux)));
                double const d = model.gas(values)[valencia::mass];
                for (double& x : model.fuel(values)) {
                    x *= d;
                }
            }
#endif
            return rotate<State>(model, state);
        }

        template <class State>
        State source(double phase) const {
            // Twelve-point Lagrange interpolation. Left and right products
            // remain well-defined even at an exact sample.
            constexpr int count = 12;
            double const x = samples * (phase - std::floor(phase));
            int const first = static_cast<int>(x) + 1 - count / 2;
            double const z = x - first;
            std::array<double, count> left;
            left[0] = 1;
            for (int j = 1; j < count; ++j) {
                left[j] = left[j - 1] * (z - (j - 1)) / j;
            }
            double right = 1;
            Row row{};
            for (int j = count - 1; j >= 0; --j) {
                double const weight = left[j] * right;
                auto const base = ((first + j + samples) % samples) * model.fields;
                for (std::size_t f = 0; f < model.fields; ++f) {
                    row[f] += weight * forcing[base + f];
                }
                right *= (j - z) / (count - j);
            }
            return rotate<State>(model, row);
        }
    };

    template <int N>
    using Space = DgNodal<double, 1, N,
        N == 1 ? Quadrature::gaussLegendre : Quadrature::gaussLobatto>;
    template <int N>
    using Gauss = DgNodal<double, 1, N, Quadrature::gaussLegendre>;

    // For nodes (a,b,c) of cell (i,j,k) the phase modulo one depends only
    // on i+j+k modulo width and the sum of the three nodal offsets. Reuse
    // the forcing across cells, permutations and all Picard iterations.
    template <int N, class State>
    struct Sources {
        static constexpr int points = N * N * N;
        static constexpr int times = N == 1 ? 1 : N + 1;
        int width;
        std::array<int, points> shifts{};
        std::array<std::size_t, points> groups{};
        std::vector<double> offsets;
        std::vector<State> table;

        explicit Sources(int cells)
          : width(cells) {
            for (int p = 0; p < points; ++p) {
                auto const& xi = Space<N>::nodes;
                double const sum = 0.5 * (3 + xi[p % N] + xi[p / N % N] + xi[p / (N * N)]);
                shifts[p] = static_cast<int>(std::floor(sum + 1.e-14));
                double const fraction = sum - shifts[p];
                auto it = std::find_if(offsets.begin(), offsets.end(),
                    [&](double f) { return std::abs(f - fraction) < 1.e-14; });
                groups[p] = it - offsets.begin();
                if (it == offsets.end()) {
                    offsets.push_back(fraction);
                }
            }
            table.resize(times * offsets.size() * width);
        }

        void prepare(Profile const& profile, double time, double dt) {
            std::size_t j = 0;
            for (int t = -1; t < times - 1; ++t) {
                double const stage = t < 0 ? time : time + 0.5 * dt * (1 + Gauss<N>::nodes[t]);
                for (double offset : offsets) {
                    for (int i = 0; i < width; ++i) {
                        table[j++] = profile.source<State>((i + offset) / width - speed * stage);
                    }
                }
            }
        }

        void operator()(std::size_t cell, int node, int t, State const&, State& rate) const {
            auto const plane = (cell + cell / width + cell / width / width + shifts[node]) % width;
            auto const index = ((t + 1) * offsets.size() + groups[node]) * width + plane;
            auto const& q = table[index];
            for (std::size_t f = 0; f < rate.size(); ++f) {
                rate[f] += q[f];
            }
        }
    };

    // Evaluate the degree N-1 polynomial on a separate Gauss tensor rule.
    // N=1 reduces to the cell value. Weights are normalized by box volume.
    // Store just one element at a time.
    template <int N, class State>
    void measure(auto const& grid, Profile const& profile, int width, double time, Result& result) {
        auto const& xi = Space<N>::nodes;
        auto const& xg = Gauss<N>::nodes;
        std::array<std::array<double, N>, N> basis;
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                double value = 1;
                for (int k = 0; k < N; ++k) {
                    if (k != j) {
                        value *= (xg[i] - xi[k]) / (xi[j] - xi[k]);
                    }
                }
                basis[i][j] = value;
            }
        }
        constexpr int points = N * N * N;
        std::vector<State> element(points);
        double phase = 0;
        int count = 0;
        grid.forEachNode([&](auto const& x, State const& u, double) {
            if (count == 0) {
                phase = normal * (x[0] + x[1] + x[2]) - speed * time;
            }
            element[count++] = u;
            if (count != points) {
                return;
            }
            count = 0;
            for (int stride = 1; stride < points; stride *= N) {
                for (int base = 0; base < points; ++base) {
                    if (base / stride % N != 0) {
                        continue;
                    }
                    for (std::size_t f = 0; f < u.size(); ++f) {
                        std::array<double, N> values{};
                        for (int i = 0; i < N; ++i) {
                            for (int j = 0; j < N; ++j) {
                                values[i] += basis[i][j] * element[base + stride * j][f];
                            }
                        }
                        for (int i = 0; i < N; ++i) {
                            element[base + stride * i][f] = values[i];
                        }
                    }
                }
            }
            for (int p = 0; p < points; ++p) {
                double sample = phase, weight = 1;
                int node = p;
                for (int d = 0; d < 3; ++d) {
                    sample += 0.5 * (xg[node % N] - xi[0]) / width;
                    weight *= 0.5 * Gauss<N>::weights[node % N] / width;
                    node /= N;
                }
                auto const exact = profile.solution<State>(sample);
                for (std::size_t f = 0; f < gr::State{}.size(); ++f) {
                    result.blocks.front().add(element[p][f], exact[f], weight);
                }
                if constexpr (requires { u.fluid; }) {
                    auto const& gas = element[p].fluid;
                    auto const gasFields = profile.model.gas.size;
                    for (std::size_t f = 0; f < gasFields; ++f) {
                        result.blocks[1].add(gas[f], exact.fluid[f], weight);
                    }
                    // Report the evolved isotope densities, then the mass
                    // fractions as a separate diagnostic of composition.
                    for (std::size_t f = gasFields; f < gas.size(); ++f) {
                        result.blocks[2].add(gas[f], exact.fluid[f], weight);
                        result.blocks[3].add(gas[f] / gas[valencia::mass],
                            exact.fluid[f] / exact.fluid[valencia::mass], weight);
                    }
                }
            }
        });
    }

    template <int N, class System>
    Result evolve(Profile const& profile, int width, double end, double cfl) {
        using State = typename System::State;
        typename System::Parameters parameters{};
        if constexpr (requires { parameters.limiter; }) {
            parameters.limiter = false;
        }
        gr::Dg<3, N, System> grid(width, parameters, {.length = length, .periodic = true});
        grid.initialize([&](auto const& x) {
            return profile.solution<State>(normal * (x[0] + x[1] + x[2]));
        });
        Result result;
        result.blocks.push_back({"gr"});
        if (profile.model.gas) {
            result.blocks.push_back({std::string(profile.model.gas.name)});
        }
        if (profile.model.fuel) {
            result.blocks.push_back({"nuclear_DX"});
            result.blocks.push_back({"nuclear_X"});
        }
        Sources<N, State> source(width);
        for (double t = 0; t < end;) {
            double const dt = std::min(grid.stableStep(cfl), end - t);
            if (!(t + dt > t)) {
                throw std::runtime_error("GR MMS timestep failed to advance");
            }
            source.prepare(profile, t, dt);
            grid.step(dt, source);
            t += dt;
            ++result.steps;
        }
        measure<N, State>(grid, profile, width, end, result);
        return result;
    }
}    // namespace

Result relativity(std::string const& physics, int order, int width, double finalTime, double cfl) {
    Physics const model(physics);
    if (!model.metric || model.poisson || model.light ||
        (model.fuel && (!model.gas || model.magnetic))) {
        throw std::invalid_argument("GR DG MMS supports gr, hydro+gr, mhd+gr and hydro+gr+nuclear");
    }
    if (order < 1 || order > 4 || width <= 0 || !(finalTime > 0 && std::isfinite(finalTime))) {
        throw std::invalid_argument("GR MMS needs order 1-4 and positive width and time");
    }
    Profile const profile(model);
    auto run = [&]<class System>() {
        switch (order) {
        case 1:
            return evolve<1, System>(profile, width, finalTime, cfl);
        case 2:
            return evolve<2, System>(profile, width, finalTime, cfl);
        case 3:
            return evolve<3, System>(profile, width, finalTime, cfl);
        default:
            return evolve<4, System>(profile, width, finalTime, cfl);
        }
    };
#ifdef ASTROTIGER_NUCLEAR
    if (model.fuel) {
        return run.template operator()<Reactive>();
    }
#endif
    if (model.magnetic) {
        return run.template operator()<grmhd::Coupled>();
    }
    if (model.gas) {
        return run.template operator()<valencia::Coupled>();
    }
    return run.template operator()<gr::Vacuum>();
}

}    // namespace manufactured::dg
