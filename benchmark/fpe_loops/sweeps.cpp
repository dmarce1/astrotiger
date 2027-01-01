// Compare the same sweep workloads on either side of the targeted cleanup.
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <string_view>
#include <utility>
#include <vector>

#include "benchmark_slab.hpp"
#include "compton_gas.hpp"
#include "constants.hpp"
#include "gray_exchange_step.hpp"
#include "grrad_spectrum.hpp"
#include "grrad_validated.hpp"
#include "mcfld/p1_interface.hpp"
#include "multigroup_dg.hpp"
#include "radiation_state.hpp"

namespace {

template <int order>
double moving(int n) {
    using namespace problems::slab;
    double const c = getCodeConstants().c;
    double const dt = .01 / c;
    constexpr double gamma = 5. / 3.;
#ifndef FPE_BEFORE
    GrayStage const stage(1., gamma, dt, 1.);
#endif
    double sum = 0.;
    for (int i = 0; i < n; ++i) {
        double const rho = 1 + (i % 31) / 64.;
        double const e = .005 * rho * c * c;
        Cell cell{};
        cell.gas[1] = rho;
        cell.gas[2] = 2 * e;
        cell.gas[3] = Gas::entropyTracer(2 * e);
        cell.u = {e, .05 * e, e / 3, .03 * e};
        Opacities const opacity{0., rho, rho};
#ifdef FPE_BEFORE
        exchange<order>(cell, 1., opacity, gamma, dt, 1.);
#else
        exchange<order>(cell, opacity, stage);
#endif
        sum += cell.u.e + cell.u.h + cell.u.p + cell.u.q + c * cell.gas[0] + cell.gas[2];
    }
    return sum;
}

// Isolate the local solve used by uniform and adaptive Cartesian grids.
double fixed(int n) {
    using namespace radiation::detail;
    double const c = getCodeConstants().c;
    Opacities const opacity{0., 1., 1.};
    GrayStage const stage(1., 5. / 3, .01 / c, 1.);
#ifndef FPE_BEFORE
    M1Step const step(1., opacity, stage);
#endif
    double sum = 0.;
    for (int i = 0; i < n; ++i) {
        double const e = .005 * (1 + (i % 31) / 64.) * c * c;
        std::array<double, 4> u{.1 * e, 0, 0, e};
        std::array<double, 4> gas{0, 0, 0, 2 * e};
#ifdef FPE_BEFORE
        M1Step const step(1., opacity, stage);
#endif
        double tau = problems::slab::Gas::entropyTracer(2 * e);
        step.solve(u, gas, &tau);
        sum += u[0] + u[3] + gas[0] * c + gas[3] + tau;
    }
    return sum;
}

double emission(int n) {
    using namespace mcfld;
    auto const c = units::make<Velocity>(1.);
    VelocityVector const v{.05 * c, -.02 * c, .03 * c};
    std::uint64_t state = 42;
    P1Emission angular;
    double sum = 0.;
    for (int i = 0; i < n; ++i) {
        auto const normal = moving_interface::axisNormal(i % 3, i % 2 ? 1 : -1);
        angular.slope = (i % 5) * .125;
        for (int k = 0; k < 16; ++k) {
            auto const d = angular.sample(v, c, normal, state);
            sum += d[0] + d[1] + d[2];
        }
    }
    return sum;
}

double opacity(int n) {
    using namespace grrad;
    std::array<fo_ccz4::State, 32> geometry;
    std::array<Material, 32> matter;
    for (std::size_t i = 0; i < matter.size(); ++i) {
        geometry[i] = fo_ccz4::minkowski();
        matter[i] = {{.01 * i, .05, 0}, .1, .2, .5 + .01 * i};
    }
    double sum = 0.;
    auto const visit = [&](std::size_t, Frame const& frame, Material const& m) {
        sum += frame.volume * m.equilibrium * (1 + m.velocity[0]);
    };
    for (int i = 0; i < n; ++i) {
        matter[i % matter.size()].equilibrium += .001;
#ifdef FPE_BEFORE
        detail::forEachPoint(matter.size(), geometry, matter, visit);
#else
        detail::validateOpacity(matter[0].absorption, matter[0].scattering);
        detail::forEachPoint(matter.size(), geometry, matter, visit, true);
#endif
    }
    return sum;
}

double spectral(int n) {
    using namespace radiation;
    double const temp = 1.e10;
    auto const c = getCodeConstants();
    double const bb = c.aR * std::pow(temp, 4);
    double const gamma = 5. / 3, mu = temp * c.kB / ((gamma - 1) * c.amu * .01);
    std::array const groups{FrequencyGroup{temp, 0, 2},
        FrequencyGroup{std::numeric_limits<double>::infinity(), 0, 2}};
    MultigroupExchange<1> solver(groups, Redistribution::none, Compton::full);
    grrad::Frame const frame(fo_ccz4::minkowski());
#ifndef FPE_BEFORE
    auto const stage = grrad::detail::spectralStage(solver.full(), mu, gamma);
#endif
    double sum = 0.;
    for (int i = 0; i < n; ++i) {
        double const rho = bb * (1 + (i % 31) / 64.) / 1.e-4;
        valencia::Conserved const gas{0., 0., 0., rho, .01 * rho};
        std::array<MultigroupExchange<1>::Moments, 2> u{};
        u[0][0] = .001 * bb;
        u[1][0] = .002 * bb;
#ifdef FPE_BEFORE
        auto const gain = grrad::spectrumRate(frame, solver, u, gas, mu, gamma, 0.);
#else
        auto const gain = grrad::detail::spectrumRate(frame, solver, u, gas, stage, 0.);
#endif
        sum += u[0][0] + 2 * u[1][0] + .25 * gain[valencia::tau];
    }
    return sum;
}

// Second-order IMEX with actual lepton predictors, projections and streaming.
double lepton(int n) {
    using namespace radiation;
    constexpr int cells = 8;
    using Grid = HyperSubgrid<double, 1, cells, 2, ImexTransport<2>, RadiationState>;
    auto const c = getCodeConstants();
    double const mu = .5, b = pairMassUnit(mu, c);
    double const rest = electronMass() / c.kB;
    double const bb = c.aR * std::pow(.5 * rest, 4);
    double const rho = .025 * bb / (b * c.c * c.c);
    std::array const groups{FrequencyGroup{.8 * rest, 0, 0}, FrequencyGroup{1.2 * rest, 0, 0},
        FrequencyGroup{2 * rest, 0, 0}, FrequencyGroup{std::numeric_limits<double>::infinity(), 0, 0}};
    PairModel model{{1., 2.}};
    model.leptonTransport = true;
    model.leptonScattering = .5;
    std::array const bins{0., .02};
    std::array const gas{0., 0., 0., rho * c.c * c.c * b * (3 + 4 * bins[1])};
    std::vector<Grid> grids(groups.size());
    for (auto& grid : grids)
        grid.initialize([&](auto const&) { return RadiationState<double, 1>({0., .001 * bb}); });
    problems::MultigroupDG<2, 1, 1> dg(cells, gas, groups, Redistribution::none, Compton::full,
        bins[1], model, bins, {}, {}, {}, .1);
    double sum = 0.;
    for (int i = 0; i < n; ++i) {
        dg.advance(grids, .001 / c.c, rho, mu, 4. / 3, 1., 1. / cells);
        sum += dg.pairFlux(i % cells, 1, 0) + dg.gas[3][0][i % cells] / bb;
    }
    return sum;
}

}    // namespace

int main(int argc, char** argv) {
    if (argc != 2 || std::atoi(argv[1]) < 1) return 2;
    auto const path = std::string_view(argv[0]);
    auto const name = path.substr(path.rfind('/') + 1);
    for (auto const& [label, run] : std::array<std::pair<std::string_view, double (*)(int)>, 8>{{
             {"slab1", moving<1>}, {"slab2", moving<2>}, {"slab3", moving<3>}, {"fixed", fixed},
             {"emission", emission}, {"opacity", opacity}, {"spectral", spectral}, {"lepton", lepton}}}) {
        if (name != label) continue;
        int const n = std::atoi(argv[1]);
        using Clock = std::chrono::steady_clock;
        auto const start = Clock::now();
        double const sum = run(n);
        auto const elapsed = std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - start);
        if (!std::isfinite(sum)) return 1;
        std::printf("%lld %a\n", static_cast<long long>(elapsed.count()), sum);
        return 0;
    }
    return 2;
}
