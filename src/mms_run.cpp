// Periodic three-dimensional DG convergence study with time-dependent forcing.
#include <algorithm>
#include <array>
#include <cmath>
#include <memory>
#include <numbers>
#include <stdexcept>
#include <type_traits>
#include <valarray>
#include <vector>

#include <hpx/parallel/algorithms/for_loop.hpp>

#include "hyper_subgrid.hpp"
#include "imex_runge_kutta.hpp"
#include "mms_study.hpp"
#include "radiation_state.hpp"
#include "runge_kutta.hpp"

namespace mms {
namespace {

template <int order>
struct Sources {
    using Row = std::array<std::valarray<double>, kModeSize<3, order>>;
    std::array<Row const*, 9> state{};
    std::array<Row*, 9> increment{};

    using RK = ImexRungeKutta<order>;
    // Store just the four radiation increments. Gas receives the opposite
    // impulse and work, and exchange leaves the mass unchanged.
    std::vector<std::array<Row, 4>> radiation;
    ImplicitExchange const implicitExchange;

    struct Phase {
        double cosine, sine;
        explicit Phase(double const x)
          : cosine(std::cos(2 * std::numbers::pi * x))
          , sine(std::sin(2 * std::numbers::pi * x)) {}
    };
    std::vector<Phase> phase;
    int const width;

    Sources(int const width, Mode const mode)
      : width(width) {
        if (mode == Mode::coupled && order > 1) {
            radiation.resize(RK::stageCount());
            for (auto& stage : radiation) {
                for (auto& field : stage) {
                    for (auto& row : field) {
                        row.resize(width * width * width);
                    }
                }
            }
        }
        phase.reserve(width * order);
        for (int i = 0; i < width; ++i) {
            for (int q = 0; q < order; ++q) {
                double const node = getQuadraturePoint<double, 1, order>(q)[0];
                phase.emplace_back((i + 0.5 * (1 + node)) / width);
            }
        }
    }

    void bind(int const offset, auto const& values, auto& rhs) {
        for (int f = 0; f < values.fieldCount(); ++f) {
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
            implicitExchange(u, dt);
            for (int f = 0; f < 9; ++f) {
                (f < 5 ? gas[f] : rad[f - 5])[0][cell] = u[f];
            }
        });
    }

    void applyExchange(auto& gas, auto& rad, int const stage, double const weight) const {
        if (weight != 0) {
            for (int f = 0; f < 4; ++f) {
                for (int m = 0; m < kModeSize<3, order>; ++m) {
                    auto const correction = weight * radiation[stage][f][m];
                    rad[f][m] += correction;
                    gas[f == 3 ? 4 : f][m] -= correction;
                }
            }
        }
    }

    void solve(auto& gas, auto& rad, int const stage, double const dt) {
        constexpr int kNodes = kNodeSize<3, order>;
        double const diagonal = RK::implicitA(stage, stage);
        // prepareStage used A_explicit for the combined increments. Replace
        // that weight on each earlier exchange by its implicit coefficient.
        for (int j = 0; j < stage; ++j) {
            applyExchange(gas, rad, j, RK::implicitA(stage, j) - RK::a(stage, j));
        }
        auto& rhs = radiation[stage];
        hpx::experimental::for_loop(hpx::execution::par, 0, width * width * width, [&](int cell) {
            std::array<std::array<double, kNodes>, 9> nodes;
            for (int f = 0; f < 9; ++f) {
                auto const& row = f < 5 ? gas[f] : rad[f - 5];
                nodes[f] = dgSynthesize<double, 3, order>(cell_simd::load<double>(row, cell));
            }
            for (int q = 0; q < kNodes; ++q) {
                Fields u;
                for (int f = 0; f < 9; ++f) {
                    u[f] = nodes[f][q];
                }
                if (diagonal != 0) {
                    implicitExchange(u, diagonal * dt);
                }
                // Evaluate the rate at the solved state. Dividing a small
                // difference by the diagonal step would amplify solver error.
                auto const rate = exchange(u);
                for (int f = 0; f < 4; ++f) {
                    nodes[f][q] = dt * rate[5 + f];
                }
            }
            for (int f = 0; f < 4; ++f) {
                auto const delta = dgAnalyze<double, 3, order>(nodes[f]);
                cell_simd::store(rhs[f], cell, delta);
            }
        });
        applyExchange(gas, rad, stage, diagonal);
    }

    void add(Profile const& profile, Mode const mode, int const stage, double const time,
        double const dt) const {
        constexpr int kNodes = kNodeSize<3, order>;
        int const first = mode == Mode::radiation ? 5 : 0;
        int const end = mode == Mode::hydro ? 5 : 9;
        Phase const t(time);
        hpx::experimental::for_loop(hpx::execution::par, 0, width * width * width, [&](int cell) {
            std::array<std::array<double, kNodes>, 9> nodes;
            int const i = (cell / width / width) * order;
            int const j = (cell / width % width) * order;
            int const k = (cell % width) * order;
            for (int q = 0; q < kNodes; ++q) {
                auto const& x = phase[i + q / order / order];
                auto const& y = phase[j + q / order % order];
                auto const& z = phase[k + q % order];
                auto const sample = profile.evaluate({t.cosine, x.cosine, y.cosine, z.cosine},
                    {t.sine, x.sine, y.sine, z.sine});
                auto const source = forcing(sample, mode == Mode::coupled);
                for (int f = first; f < end; ++f) {
                    nodes[f][q] = source[f];
                }
            }
            for (int f = first; f < end; ++f) {
                auto const modes = dgAnalyze<double, 3, order>(nodes[f]);
                for (int m = 0; m < kModeSize<3, order>; ++m) {
                    (*increment[f])[m][cell] += dt * modes[m];
                }
            }
        });
        // Orders 2-4 share final weights and can combine both increments.
        if (mode == Mode::coupled && order > 1) {
            for (int f = 0; f < 4; ++f) {
                for (int m = 0; m < kModeSize<3, order>; ++m) {
                    auto const& delta = radiation[stage][f][m];
                    (*increment[5 + f])[m] += delta;
                    (*increment[f == 3 ? 4 : f])[m] -= delta;
                }
            }
        }
    }
};

template <int order, int width, bool coupled>
Result evolve(Profile const& profile, Mode const mode, double const finalTime) {
    using RK = std::conditional_t<coupled, ImexTransport<order>, typename RungeKutta<double, order>::type>;
    using Gas = HyperSubgrid<double, 3, width, order, RK, EulerStateHLLC>;
    using Rad = HyperSubgrid<double, 3, width, order, RK, RadiationState>;
    std::unique_ptr<Gas> gas;
    std::unique_ptr<Rad> rad;
    if (mode != Mode::radiation) {
        gas = std::make_unique<Gas>();
        gas->initialize([&](auto const& x) {
            auto const u = conserved(profile(x, 0));
            return EulerStateHLLC<double, 3>({u[0], u[1], u[2], u[3], u[4]});
        });
    }
    if (mode != Mode::hydro) {
        rad = std::make_unique<Rad>();
        rad->initialize([&](auto const& x) {
            auto const u = conserved(profile(x, 0));
            return RadiationState<double, 3>({u[5], u[6], u[7], u[8]});
        });
    }
    Sources<order> sources(width, mode);
    int steps = 0;
    double time = 0;
    while (time < finalTime) {
        double dt = finalTime - time;
        if (gas) {
            dt = std::min(dt, 0.8 * gas->beginStep());
        }
        if (rad) {
            dt = std::min(dt, 0.8 * rad->beginStep());
        }
        if (!(time + dt > time)) {
            throw std::runtime_error("MMS time step stalled");
        }
        // Smooth data need no shock limiting. Both subsystems share the same stage.
        for (int s = 0; s < RK::stageCount(); ++s) {
            if constexpr (coupled) {
                if constexpr (order > 1) {
                    sources.solve(gas->prepareStage(s), rad->prepareStage(s), s, dt);
                }
                sources.bind(0, gas->state(), gas->stageDerivative(dt, s));
                constexpr double tau = kChi / width;
                sources.bind(5, rad->state(), rad->stageDerivative(dt, s, tau));
            } else if (gas) {
                sources.bind(0, gas->state(), gas->template subStep<false>(dt, s));
            } else {
                sources.bind(5, rad->state(), rad->template subStep<false>(dt, s));
            }
            sources.add(profile, mode, s, time + RK::c(s) * dt, dt);
        }
        if constexpr (coupled && order == 1) {
            sources.solveEuler(gas->template endStep<false>(), rad->template endStep<false>(), dt);
        } else {
            if (gas) {
                gas->template endStep<false>();
            }
            if (rad) {
                rad->template endStep<false>();
            }
        }
        time += dt;
        ++steps;
    }
    return {measure<order>(profile, time, width, sources.state), steps};
}

}    // namespace

template <int order>
Result run(Profile const& profile, Mode const mode, int const width, double const finalTime) {
    auto const solve = [&]<int n>() {
        return mode == Mode::coupled ? evolve<order, n, true>(profile, mode, finalTime)
                                     : evolve<order, n, false>(profile, mode, finalTime);
    };
    switch (width) {
    case 8: return solve.template operator()<8>();
    case 16: return solve.template operator()<16>();
    case 32: return solve.template operator()<32>();
    default: throw std::invalid_argument("Unsupported MMS grid width");
    }
}

template Result run<MMS_ORDER>(Profile const&, Mode, int, double);

}    // namespace mms
