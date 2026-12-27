// Periodic three-dimensional DG convergence study with time-dependent forcing.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <type_traits>
#include <valarray>
#include <vector>

#include <hpx/parallel/algorithms/for_loop.hpp>

#include "ader.hpp"
#include "euler_state.hpp"
#include "hyper_subgrid.hpp"
#include "imex_runge_kutta.hpp"
#include "mms_study.hpp"
#include "options.hpp"
#include "radiation_state.hpp"
#include "runge_kutta.hpp"

namespace mms {
namespace {

template <int order>
struct Sources {
    static constexpr int kPoints = kNodeSize<1, order, kSolverQuadrature>;
    static constexpr int kNodes = kNodeSize<3, order, kSolverQuadrature>;
    using Row = std::array<std::valarray<double>, kModeSize<3, order>>;
    std::array<Row const*, 9> state{};
    std::array<Row*, 9> increment{};
    Row* tauIncrement = nullptr;

    using RK = ImexRungeKutta<order>;
    // Store the physical gas impulse, work and tracer rate. Radiation receives
    // the opposite impulse and work multiplied by chat/c (He et al. 2024, Eq. 26).
    std::vector<std::array<Row, 5>> exchangeIncrements;
    ImplicitExchange const implicitExchange;
    double const radiationScale = 1 / getOptions().radiation.clightRsla;

    struct Phase {
        double cosine, sine;
        Phase() = default;
        explicit Phase(double const x)
          : cosine(std::cos(2 * std::numbers::pi * x))
          , sine(std::sin(2 * std::numbers::pi * x)) {}
    };
    std::vector<Phase> phase;
    int const width;

    Sources(int const width, Mode const mode)
      : width(width) {
        if (mode == Mode::coupled && order > 1) {
            exchangeIncrements.resize(RK::stageCount());
            for (auto& stage : exchangeIncrements) {
                for (auto& field : stage) {
                    for (auto& row : field) {
                        row.resize(width * width * width);
                    }
                }
            }
        }
        phase.reserve(width * kPoints);
        for (int i = 0; i < width; ++i) {
            for (int q = 0; q < kPoints; ++q) {
                double const node = getQuadraturePoint<double, 1, order, kSolverQuadrature>(q)[0];
                phase.emplace_back((i + 0.5 * (1 + node)) / width);
            }
        }
    }

    void bind(int const offset, auto const& values, auto& rhs) {
        // Keep the original physical-field norms independent of the auxiliary tracer.
        constexpr bool hasTau = requires { rhs.getTau(); };
        if constexpr (hasTau) {
            tauIncrement = &rhs.getTau();
        }
        for (int f = 0; f < values.fieldCount() - int(hasTau); ++f) {
            state[offset + f] = &values[f];
            increment[offset + f] = &rhs[f];
        }
    }

    // Order one has just the cell mean. Keep the solved state directly,
    // avoiding both a stored source increment and a second rate evaluation.
    void solveEuler(auto& gas, auto& rad, double const dt) const {
        hpx::experimental::for_loop(hpx::execution::par, 0, width * width * width, [&](int cell) {
            Fields u;
            for (int f = 0; f < 9; ++f) {
                u[f] = (f < 5 ? gas[f] : rad[f - 5])[0][cell];
            }
            implicitExchange(u, dt, &gas.getTau()[0][cell]);
            for (int f = 0; f < 9; ++f) {
                (f < 5 ? gas[f] : rad[f - 5])[0][cell] = u[f];
            }
        });
    }

    void applyExchange(auto& gas, auto& rad, int const stage, double const weight) const {
        if (weight != 0) {
            double const radWeight = radiationScale * weight;
            for (int f = 0; f < 4; ++f) {
                for (int m = 0; m < kModeSize<3, order>; ++m) {
                    auto const& delta = exchangeIncrements[stage][f][m];
                    rad[f][m] -= radWeight * delta;
                    gas[f == 3 ? 4 : f][m] += weight * delta;
                }
            }
            for (int m = 0; m < kModeSize<3, order>; ++m) {
                gas.getTau()[m] += weight * exchangeIncrements[stage][4][m];
            }
        }
    }

    void solve(auto& gas, auto& radiation, int const stage, double const dt) {
        auto& rad = radiation.prepareStage(stage);
        double const diagonal = RK::implicitA(stage, stage);
        // prepareStage used A_explicit for the combined increments. Replace
        // that weight on each earlier exchange by its implicit coefficient.
        for (int j = 0; j < stage; ++j) {
            applyExchange(gas, rad, j, RK::implicitA(stage, j) - RK::a(stage, j));
        }
        radiation.enforceRealizability();
        auto& rhs = exchangeIncrements[stage];
        hpx::experimental::for_loop(hpx::execution::par, 0, width * width * width, [&](int cell) {
            std::array<std::array<double, kNodes>, 9> nodes;
            for (int f = 0; f < 9; ++f) {
                auto const& row = f < 5 ? gas[f] : rad[f - 5];
                nodes[f] = dgSynthesize<double, 3, order, kSolverQuadrature>(
                    cell_simd::load<double>(row, cell));
            }
            auto const tau = dgSynthesize<double, 3, order, kSolverQuadrature>(
                cell_simd::load<double>(gas.getTau(), cell));
            for (int q = 0; q < kNodes; ++q) {
                Fields u;
                for (int f = 0; f < 9; ++f) {
                    u[f] = nodes[f][q];
                }
                // Evaluate the rate at the solved state. Dividing a small
                // difference by the diagonal step would amplify solver error.
                double tauRate;
                auto const rate = implicitExchange.stageRate(u, diagonal * dt, tau[q], tauRate);
                for (int f = 0; f < 4; ++f) {
                    nodes[f][q] = dt * rate[f == 3 ? 4 : f];
                }
                nodes[4][q] = dt * tauRate;
            }
            for (int f = 0; f < 5; ++f) {
                auto const delta = dgAnalyze<double, 3, order, kSolverQuadrature>(nodes[f]);
                cell_simd::store(rhs[f], cell, delta);
            }
        });
        applyExchange(gas, rad, stage, diagonal);
    }

    void aderStep(auto& gas, Profile const& profile, double time, double dt) {
        std::array<Phase, kPoints> times;
        for (int q = 0; q < kPoints; ++q) {
            double const tau = getQuadraturePoint<double, 1, order, kSolverQuadrature>(q)[0];
            times[q] = Phase(time + 0.5 * dt * (1 + tau));
        }
        gas.template aderStep<false>(dt, [&](auto const& cell, auto& nodes) {
            using V = std::remove_cvref_t<decltype(nodes[0][0])>;
            auto const sampleLane = [&](int lane) {
                for (int q = 0; q < kNodeSize<4, order, kSolverQuadrature>; ++q) {
                    auto const& t = times[q / kNodes];
                    auto const& x = phase[cell[0] * kPoints + q / (kPoints * kPoints) % kPoints];
                    auto const& y = phase[cell[1] * kPoints + q / kPoints % kPoints];
                    auto const& z = phase[(cell[2] + lane) * kPoints + q % kPoints];
                    auto const sample = profile.evaluate({t.cosine, x.cosine, y.cosine, z.cosine},
                        {t.sine, x.sine, y.sine, z.sine});
                    auto const source = hydroForcing(sample);
                    for (size_t f = 0; f < source.size(); ++f) {
                        if constexpr (std::experimental::is_simd_v<V>) {
                            nodes[f][q][lane] = source[f];
                        } else {
                            nodes[f][q] = source[f];
                        }
                    }
                }
            };
            if constexpr (std::experimental::is_simd_v<V>) {
                for (size_t lane = 0; lane < V::size(); ++lane) {
                    sampleLane(lane);
                }
            } else {
                sampleLane(0);
            }
        });
    }

    void add(Profile const& profile, Mode const mode, int const stage, double const time,
        double const dt) const {
        int const first = mode == Mode::radiation ? 5 : 0;
        int const end = mode == Mode::hydro ? 5 : 9;
        Phase const t(time);
        hpx::experimental::for_loop(hpx::execution::par, 0, width * width * width, [&](int cell) {
            std::array<std::array<double, kNodes>, 9> nodes;
            std::array<double, kNodes> tauSource;
            int const i = (cell / width / width) * kPoints;
            int const j = (cell / width % width) * kPoints;
            int const k = (cell % width) * kPoints;
            for (int q = 0; q < kNodes; ++q) {
                auto const& x = phase[i + q / kPoints / kPoints];
                auto const& y = phase[j + q / kPoints % kPoints];
                auto const& z = phase[k + q % kPoints];
                auto const sample = profile.evaluate({t.cosine, x.cosine, y.cosine, z.cosine},
                    {t.sine, x.sine, y.sine, z.sine});
                if (mode == Mode::hydro) {
                    auto const source = hydroForcing(sample);
                    for (int f = 0; f < 5; ++f) {
                        nodes[f][q] = source[f];
                    }
                    tauSource[q] = source[5];
                } else {
                    auto const source = forcing(sample, mode == Mode::coupled,
                        tauIncrement ? &tauSource[q] : nullptr, radiationScale);
                    for (int f = first; f < end; ++f) {
                        nodes[f][q] = source[f];
                    }
                }
            }
            auto const addSource = [&](Row& row, auto const& values) {
                auto const modes = dgAnalyze<double, 3, order, kSolverQuadrature>(values);
                for (int m = 0; m < kModeSize<3, order>; ++m) {
                    row[m][cell] += dt * modes[m];
                }
            };
            for (int f = first; f < end; ++f) {
                addSource(*increment[f], nodes[f]);
            }
            if (tauIncrement) {
                addSource(*tauIncrement, tauSource);
            }
        });
        // Orders 2-4 share final weights and can combine both increments.
        if (mode == Mode::coupled && order > 1) {
            for (int f = 0; f < 4; ++f) {
                for (int m = 0; m < kModeSize<3, order>; ++m) {
                    auto const& delta = exchangeIncrements[stage][f][m];
                    (*increment[5 + f])[m] -= radiationScale * delta;
                    (*increment[f == 3 ? 4 : f])[m] += delta;
                }
            }
            for (int m = 0; m < kModeSize<3, order>; ++m) {
                (*tauIncrement)[m] += exchangeIncrements[stage][4][m];
            }
        }
    }
};

template <int order, int width, bool coupled, bool useAder = false>
Result evolve(Profile const& profile, Mode const mode, double const finalTime, double const cfl,
    GasSource<order>* extra = nullptr) {
    using RK =
        std::conditional_t<coupled, ImexTransport<order>, typename RungeKutta<double, order>::type>;
    using Gas =
        HyperSubgrid<double, 3, width, order, std::conditional_t<useAder, Ader, RK>, EulerStateHLLC>;
    using Rad = HyperSubgrid<double, 3, width, order, RK, RadiationState>;
    std::unique_ptr<Gas> gas;
    std::unique_ptr<Rad> rad;
    if (mode != Mode::radiation) {
        gas = std::make_unique<Gas>();
        gas->initialize([&](auto const& x) {
            auto const values = profile.valuesAt(x, 0);
            auto const u = conservedValues(values);
            using Euler = EulerStateHLLC<double, 3>;
            return Euler({u[0], u[1], u[2], u[3], u[4], Euler::entropyTracer(values[4])});
        });
    }
    if (mode != Mode::hydro) {
        rad = std::make_unique<Rad>();
        rad->initialize([&](auto const& x) {
            auto const u = conservedValues(profile.valuesAt(x, 0));
            return RadiationState<double, 3>({u[5], u[6], u[7], u[8]});
        });
    }
    Sources<order> sources(width, mode);
    int steps = 0;
    double time = 0;
    auto const start = std::chrono::steady_clock::now();
    while (time < finalTime) {
        double dt = finalTime - time;
        if (gas) {
            dt = std::min(dt, cfl * gas->beginStep());
        }
        if (rad) {
            // The manufactured time derivative still varies at full speed.
            // Refine its quadrature with the grid even under reduced light speed.
            dt = std::min(dt, cfl * rad->beginStep());
        }
        if (!(time + dt > time)) {
            throw std::runtime_error("MMS time step stalled");
        }
        // The manufactured solution is smooth. Disable shock limiting for both integrators.
        if constexpr (useAder) {
            sources.aderStep(*gas, profile, time, dt);
        } else {
            auto const update = [&](double const dt) {
                double const radDt = dt * sources.radiationScale;
                for (int s = 0; s < RK::stageCount(); ++s) {
                    if constexpr (coupled) {
                        if constexpr (order > 1) {
                            sources.solve(gas->prepareStage(s), *rad, s, dt);
                        }
                        sources.bind(0, gas->state(), gas->stageDerivative(dt, s));
                        constexpr double tau = kChi / width;
                        sources.bind(5, rad->state(), rad->stageDerivative(radDt, s, tau));
                    } else if (gas) {
                        sources.bind(0, gas->state(), gas->template subStep<false>(dt, s));
                    } else {
                        sources.bind(5, rad->state(), rad->template subStep<false>(radDt, s));
                    }
                    double const stageTime = time + RK::c(s) * dt;
                    sources.add(profile, mode, s, stageTime, dt);
                    if (extra)
                        extra->add(sources.state, sources.increment, stageTime, dt);
                }
                if constexpr (coupled && order == 1) {
                    sources.solveEuler(
                        gas->template endStep<false>(), rad->template endStep<false>(), dt);
                    rad->enforceRealizability();
                } else {
                    if (gas) {
                        gas->template endStep<false>();
                    }
                    if (rad) {
                        rad->template endStep<false>();
                    }
                }
            };
            if constexpr (coupled) {
                dt = rad->advanceRadiation(time, dt, update, gas.get());
            } else if (rad) {
                dt = rad->advanceRadiation(time, dt, update);
            } else {
                update(dt);
            }
        }
        time += dt;
        ++steps;
    }
    std::chrono::duration<double> const elapsed = std::chrono::steady_clock::now() - start;
    if constexpr (useAder) {
        for (int f = 0; f < 5; ++f) {
            sources.state[f] = &gas->state()[f];
        }
    }
    if (extra)
        extra->finish(sources.state, time);
    return {measure<order>(profile, time, width, sources.state), steps, elapsed.count()};
}

}    // namespace

template <int order>
Result runWithSource(Profile const& profile, Mode const mode, int const width, double const finalTime,
    Integrator const integrator, double const cfl, GasSource<order>* source) {
    if (source && (mode == Mode::radiation || integrator != Integrator::rk))
        throw std::invalid_argument("Additional gas sources require Runge-Kutta hydro");
    if (!(finalTime > 0 && std::isfinite(finalTime))) {
        throw std::invalid_argument("Expected a positive finite MMS end time");
    }
    if (!(cfl > 0 && cfl <= 1)) {
        throw std::invalid_argument("Expected 0 < MMS CFL factor <= 1");
    }
    auto const solve = [&]<int n>() {
        if (integrator == Integrator::ader) {
            if (mode != Mode::hydro) {
                throw std::invalid_argument("ADER supports only --mode=hydro");
            }
            return evolve<order, n, false, true>(profile, mode, finalTime, cfl);
        }
        return mode == Mode::coupled ? evolve<order, n, true>(profile, mode, finalTime, cfl, source)
                                     : evolve<order, n, false>(profile, mode, finalTime, cfl, source);
    };
    switch (width) {
    case 4: return solve.template operator()<4>();
    case 8: return solve.template operator()<8>();
    case 16: return solve.template operator()<16>();
    case 32: return solve.template operator()<32>();
    case 64: return solve.template operator()<64>();
    default: throw std::invalid_argument("Unsupported MMS grid width");
    }
}

template Result runWithSource<MMS_ORDER>(Profile const&, Mode, int, double, Integrator, double,
    GasSource<MMS_ORDER>*);

}    // namespace mms
