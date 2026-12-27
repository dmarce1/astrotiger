#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <stdexcept>
#include <vector>

#include "dg.hpp"
#include "hyper_subgrid.hpp"
#include "mhd_state.hpp"
#include "mms_problem.hpp"
#include "options.hpp"
#include "runge_kutta.hpp"

namespace manufactured::dg {
namespace {

using State = MHDState<double, 3>;
using Vector = std::array<double, 3>;
constexpr double kTau = 2 * std::numbers::pi;

struct Phase {
    double c, s;
    explicit Phase(double x)
      : c(std::cos(kTau * x))
      , s(std::sin(kTau * x)) {}
};

struct Sample {
    mms::Sample gas;
    Vector b, bt;
    std::array<Vector, 3> db{};    // db[j][i] = d_j B_i

    Sample(mms::Profile const& profile, Phase t, std::array<Phase, 3> const& x)
      : gas(profile.evaluate({t.c, x[0].c, x[1].c, x[2].c}, {t.s, x[0].s, x[1].s, x[2].s})) {
        // Cyclic transverse waves B_i = B0_i + a sin(2 pi (x_j + t))
        // + b cos(2 pi (x_k - t)) make each diagonal derivative identically zero.
        constexpr Vector background{0.20, -0.18, 0.12};
        for (int i = 0; i < 3; ++i) {
            int const j = (i + 1) % 3, k = (i + 2) % 3;
            b[i] = background[i] + 0.08 * (x[j].s * t.c + x[j].c * t.s)
                + 0.05 * (x[k].c * t.c + x[k].s * t.s);
            db[j][i] = 0.08 * kTau * (x[j].c * t.c - x[j].s * t.s);
            db[k][i] = -0.05 * kTau * (x[k].s * t.c - x[k].c * t.s);
            bt[i] = db[j][i] - db[k][i];
        }
    }

    State conserved() const {
        auto const& u = gas.value;
        return State::fromPrimitive(u[0], {u[1], u[2], u[3]}, (mms::kGamma - 1) * u[4], b);
    }

    // Expand the ideal MHD conservation laws independently of the numerical
    // flux. The GLM equation needs no forcing when div B = psi = 0.
    std::array<double, 8> forcing() const {
        auto const euler = mms::hydroForcing(gas);
        std::array<double, 8> rhs;
        std::copy_n(euler.begin(), 5, rhs.begin());
        auto const& u = gas.value;
        double b2 = 0;
        for (int i = 0; i < 3; ++i) {
            b2 += b[i] * b[i];
            rhs[4] += b[i] * bt[i];
            rhs[5 + i] = bt[i];
        }
        for (int j = 0; j < 3; ++j) {
            auto const& du = gas.derivative[1 + j];
            double dPressure = 0, dVelocityDotB = 0;
            for (int i = 0; i < 3; ++i) {
                dPressure += b[i] * db[j][i];
                dVelocityDotB += du[1 + i] * b[i] + u[1 + i] * db[j][i];
                rhs[i] -= b[j] * db[j][i];
                rhs[5 + i] += du[1 + j] * b[i] + u[1 + j] * db[j][i] - b[j] * du[1 + i];
            }
            rhs[j] += dPressure;
            // Magnetic contribution to F_E,j = |B|^2 v_j - (v.B) B_j.
            rhs[4] += 2 * dPressure * u[1 + j] + b2 * du[1 + j] - dVelocityDotB * b[j];
        }
        return rhs;
    }
};

State exact(mms::Profile const& profile, Phase t, Vector const& x) {
    return Sample(profile, t, {Phase(x[0]), Phase(x[1]), Phase(x[2])}).conserved();
}

template <int P>
struct Forcing {
    static constexpr int points = kNodeSize<1, P, kSolverQuadrature>;
    static constexpr int nodes = kNodeSize<3, P, kSolverQuadrature>;
    int width;
    std::vector<Phase> phases;

    explicit Forcing(int n)
      : width(n) {
        phases.reserve(n * points);
        for (int cell = 0; cell < n; ++cell) {
            for (int q = 0; q < points; ++q) {
                double const x = getQuadraturePoint<double, 1, P, kSolverQuadrature>(q)[0];
                phases.emplace_back((cell + 0.5 * (1 + x)) / n);
            }
        }
    }

    void add(mms::Profile const& profile, double time, double dt, auto& delta) const {
        Phase const t(time);
        for (int cell = 0; cell < width * width * width; ++cell) {
            int const i = cell / width / width * points;
            int const j = cell / width % width * points;
            int const k = cell % width * points;
            std::array<std::array<double, nodes>, 8> values;
            for (int q = 0; q < nodes; ++q) {
                auto const rhs = Sample(profile, t, {phases[i + q / points / points],
                    phases[j + q / points % points], phases[k + q % points]}).forcing();
                for (int f = 0; f < 8; ++f)
                    values[f][q] = rhs[f];
            }
            for (int f = 0; f < 8; ++f) {
                auto const modes = dgAnalyze<double, 3, P, kSolverQuadrature>(values[f]);
                for (std::size_t m = 0; m < modes.size(); ++m)
                    delta[f][m][cell] += dt * modes[m];
            }
        }
    }
};

template <int P, int N>
Result evolve(mms::Profile const& profile, double finalTime, double cfl,
    mms::GasSource<P>* extra) {
    using RK = typename RungeKutta<double, P>::type;
    HyperSubgrid<double, 3, N, P, RK, MHDState> grid;
    Phase const initial(0);
    grid.initialize([&](Vector const& x) { return exact(profile, initial, x); });
    Forcing<P> const source(N);
    typename mms::GasSource<P>::State rows{};
    for (int f = 0; f < 5; ++f)
        rows[f] = &grid.state()[f];
    Result result;
    double time = 0;
    while (time < finalTime) {
        double const dt = std::min(cfl * grid.beginStep(), finalTime - time);
        if (!(time + dt > time))
            throw std::runtime_error("MHD MMS time step stalled");
        for (int s = 0; s < RK::stageCount(); ++s) {
            auto& delta = grid.template subStep<false>(dt, s);
            double const stageTime = time + RK::c(s) * dt;
            source.add(profile, stageTime, dt, delta);
            if (extra) {
                typename mms::GasSource<P>::Increment increment{};
                for (int f = 0; f < 5; ++f)
                    increment[f] = &delta[f];
                extra->add(rows, increment, stageTime, dt);
            }
        }
        grid.template endStep<false>();
        time += dt;
        ++result.steps;
    }
    if (extra)
        extra->finish(rows, time);
    result.blocks.push_back({"mhd_fluid"});
    result.blocks.push_back({"mhd_magnetic"});
    Phase const end(time);
    auto const& state = grid.state();
    integrate<P>(N, [&](int cell, Vector const& x, auto const& basis, double weight) {
        auto const ref = exact(profile, end, x);
        for (int f = 0; f < State::fieldCount(); ++f) {
            double numerical = 0;
            for (std::size_t m = 0; m < basis.size(); ++m)
                numerical += basis[m] * state[f][m][cell];
            result.blocks[f < 5 ? 0 : 1].add(numerical, ref[f], weight);
        }
    });
    return result;
}

}    // namespace

template <int P>
Result magnetic(mms::Profile const& profile, int width, double finalTime, double cfl,
    mms::GasSource<P>* extra) {
    if (getOptions().hydro.mhdCleaning != MhdCleaning::glm)
        throw std::invalid_argument("MHD MMS forcing requires GLM cleaning");
    if (!(std::isfinite(finalTime) && finalTime > 0 && cfl > 0 && cfl <= 1))
        throw std::invalid_argument("Invalid MHD MMS integration parameters");
    switch (width) {
    case 4: return evolve<P, 4>(profile, finalTime, cfl, extra);
    case 8: return evolve<P, 8>(profile, finalTime, cfl, extra);
    case 16: return evolve<P, 16>(profile, finalTime, cfl, extra);
    case 32: return evolve<P, 32>(profile, finalTime, cfl, extra);
    default: throw std::invalid_argument("Unsupported MHD MMS width");
    }
}

template Result magnetic<MMS_ORDER>(mms::Profile const&, int, double, double,
    mms::GasSource<MMS_ORDER>*);

}    // namespace manufactured::dg
