// Optically thick M1 diffusion in a stationary, purely scattering medium.
#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <valarray>

#include <hpx/hpx_init.hpp>

#include "hyper_subgrid.hpp"
#include "imex_runge_kutta.hpp"
#include "radiation_state.hpp"

namespace {

constexpr double kWave = 2 * std::numbers::pi;
constexpr double kAmplitude = 0.1;
constexpr int kSteps = 4;

template <int order, int width>
using Grid = HyperSubgrid<double, 3, width, order, ImexTransport<order>, RadiationState>;

// The same IMEX stages as in the coupled MMS. With stationary scatterers,
// S_E = 0 and S_F = -chi F, so each modal implicit solve is a division.
template <int order>
struct Scattering {
    using RK = ImexTransport<order>;
    using Row = std::array<std::valarray<double>, kModeSize<3, order>>;
    std::array<std::array<Row, 3>, RK::stageCount() - 1> source;

    void advance(auto& grid, double const dt, double const chi, double const faceDepth) {
        double const z = chi * dt;
        grid.beginStep();
        if constexpr (order == 1) {
            grid.stageDerivative(dt, 0, faceDepth);
            auto& u = grid.template endStep<false>();
            double const scale = 1 / (1 + z);
            for (int d = 0; d < 3; ++d) {
                u[d][0] *= scale;
            }
            return;
        }
        for (int s = 0; s < RK::stageCount(); ++s) {
            auto& u = grid.prepareStage(s);
            double const scale = 1 / (1 + z * RK::implicitA(s, s));
            for (int d = 0; d < 3; ++d) {
                for (int m = 0; m < kModeSize<3, order>; ++m) {
                    auto& flux = u[d][m];
                    for (int j = 0; j < s; ++j) {
                        flux += (RK::implicitA(s, j) - RK::a(s, j)) * source[j][d][m];
                    }
                    flux *= scale;
                }
            }
            auto& delta = grid.stageDerivative(dt, s, faceDepth);
            for (int d = 0; d < 3; ++d) {
                for (int m = 0; m < kModeSize<3, order>; ++m) {
                    if (s + 1 < RK::stageCount()) {
                        source[s][d][m] = -z * u[d][m];
                        delta[d][m] += source[s][d][m];
                    } else {
                        delta[d][m] -= z * u[d][m];
                    }
                }
            }
        }
        grid.template endStep<false>();
    }
};

struct Mode {
    double energy, flux;
};

// Project cell averages onto the diagonal wave. A common normalization
// cancels from both the decay rate and the flux-to-energy ratio.
template <int order, int width>
Mode measure(Grid<order, width> const& grid) {
    auto const& u = grid.state();
    long double energy = 0, flux = 0;
    for (int i = 0; i < width * width * width; ++i) {
        double const phase =
            kWave * (i / width / width + i / width % width + i % width + 1.5) / width;
        energy += (u[3][0][i] - 1) * std::cos(phase);
        flux += (u[0][0][i] + u[1][0][i] + u[2][0][i]) * std::sin(phase);
    }
    return {double(energy), double(flux)};
}

struct Ratios {
    double firstStep, decay, flux;
};

template <int order, int width>
Ratios run(double const tau, bool const attenuate) {
    double const chi = width * tau;
    double const dt = 0.8 / (std::numbers::sqrt3 * width * (2 * order - 1));
    Grid<order, width> grid;
    grid.initialize([chi](auto const& x) {
        double const phase = kWave * (x[0] + x[1] + x[2]);
        double const f = kWave * kAmplitude * std::sin(phase) / (3 * chi);
        return RadiationState<double, 3>({f, f, f, 1 + kAmplitude * std::cos(phase)});
    });

    Scattering<order> scattering;
    auto const advance = [&](int const steps) {
        for (int step = 0; step < steps; ++step) {
            scattering.advance(grid, dt, chi, attenuate ? tau : 0);
        }
        return measure(grid);
    };
    // The continuum decay rate is |k|^2/(3 chi), with k = 2 pi (1,1,1).
    // Report startup separately from the rate after flux relaxation.
    auto const initial = measure(grid);
    auto const first = advance(1);
    auto const start = advance(kSteps - 1);
    auto const end = advance(kSteps);
    double const scale = chi / (kWave * kWave * dt);
    double const firstRatio = -scale * std::log(first.energy / initial.energy);
    double const ratio = -scale * std::log(end.energy / start.energy) / kSteps;
    double const fluxRatio = chi * end.flux / (kWave * end.energy);
    std::printf("%d,%d,%.0f,%s,%.17g,%.17g,%.17g\n", order, width, tau,
        attenuate ? "attenuated" : "hll", firstRatio, ratio, fluxRatio);
    std::fflush(stdout);
    return {firstRatio, ratio, fluxRatio};
}

template <int order>
bool study(bool const quick) {
    if (!quick) {
        run<order, 16>(1e4, false);
        run<order, 8>(1e4, true);
        run<order, 32>(1e4, true);
    }
    // Fixed-mesh truncation error remains even at infinite optical depth.
    // Also require the measured rate to settle as the mean free path shrinks.
    constexpr double tolerance[] = {0.06, 0.015, 0.0005, 0.0001};
    double previous = 0;
    bool ok = true;
    for (double const tau : {1e2, 1e3, 1e4, 1e5}) {
        auto const ratios = run<order, 16>(tau, true);
        for (double const value : {ratios.firstStep, ratios.decay, ratios.flux}) {
            ok &= std::abs(value - 1) < tolerance[order - 1];
        }
        if (tau > 1e2) {
            ok &= std::abs(ratios.decay - previous) < 10 / tau;
        }
        previous = ratios.decay;
    }
    if (!ok) {
        std::fprintf(stderr, "Order %d failed the fixed-grid diffusion check\n", order);
    }
    return ok;
}

int studyAll(hpx::program_options::variables_map& options) {
    bool const quick = options.count("quick");
    std::puts("order,width,tau,flux,first_step_diffusion_ratio,diffusion_ratio,end_flux_ratio");
    bool ok = study<1>(quick);
    ok &= study<2>(quick);
    ok &= study<3>(quick);
    ok &= study<4>(quick);
    hpx::local::finalize();
    return ok ? 0 : 1;
}

}    // namespace

int main(int argc, char* argv[]) {
    hpx::program_options::options_description options("Radiation diffusion");
    options.add_options()("quick", "Check the optical depth sweep only");
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    params.desc_cmdline = options;
    return hpx::init(studyAll, argc, argv, params);
}
