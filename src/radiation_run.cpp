#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <stdexcept>
#include <string>
#include <type_traits>

#include "constants.hpp"
#include "gaussian_pulse.hpp"
#include "hyper_subgrid.hpp"
#include "imex_runge_kutta.hpp"
#include "opacities.hpp"
#include "problems.hpp"
#include "radiation_problems.hpp"
#include "radiation_state.hpp"
#include "scattering.hpp"

namespace problems {
namespace {

    constexpr int width = kSlab.width;
    constexpr double dx = 1.0 / width;

    std::ofstream profile(Run const& run, char const* fields) {
        std::ofstream file;
        if (run.output) {
            file.exceptions(std::ios::badbit | std::ios::failbit);
            file.open(std::string(run.name) + ".csv");
            file << "x,E,F" << fields << '\n' << std::setprecision(17);
        }
        return file;
    }

    int advance(double finalTime, double maxStep, auto step) {
        double time = 0;
        int steps = 0;
        while (time < finalTime) {
            double const dt = std::min(finalTime - time, maxStep);
            if (!(time + dt > time)) {
                throw std::runtime_error("Radiation time step stalled");
            }
            step(dt);
            time += dt;
            ++steps;
        }
        return steps;
    }

    void checkEnergy(double energy, double expected) {
        if (!(std::abs(energy - expected) <= 1e-10 * expected)) {
            throw std::runtime_error("Radiation energy budget failed");
        }
    }

    template <template <typename, int> typename State>
    void gaussian(Run const& run) {
        constexpr int order = kPulse.order;
        constexpr double chi = kGaussianOpacities.chi;
        HyperSubgrid<double, 1, width, order, ImexTransport<order>, State> grid;
        grid.initialize(
            [](auto const& x) { return State<double, 1>({0, GaussianPulse::energy(x[0])}); });
        auto const& u = grid.state();
        double const initial = u[1][0].sum();
        Scattering<order, 1> scattering;
        int const steps = advance(run.finalTime, 0.6 * dx / (2 * order - 1), [&](double dt) {
            if constexpr (std::is_same_v<State<double, 1>, Moments>) {
                scattering.advance(grid, dt, chi, chi * dx, limitPulse);
            } else {
                scattering.advance(grid, dt, chi, chi * dx);
            }
        });
        checkEnergy(u[1][0].sum(), initial);
        GaussianPulse const reference(run.finalTime, dx);
        auto file = profile(run, ",E_telegraph,F_telegraph");
        double e2 = 0, f2 = 0;
        for (int i = 0; i < width; ++i) {
            double const x = (i + 0.5) * dx;
            auto const [e, f] = reference(x);
            double const energy = u[1][0][i], flux = u[0][0][i];
            if (!(energy > 0 && std::abs(flux) <= energy)) {
                throw std::runtime_error("Invalid Gaussian pulse moments");
            }
            e2 += sqr(energy - e);
            f2 += sqr(flux - f);
            if (run.output) {
                file << x << ',' << energy << ',' << flux << ',' << e << ',' << f << '\n';
            }
        }
        std::printf("steps=%d telegraph_l2_E=%.12g telegraph_l2_F=%.12g\n", steps,
            std::sqrt(dx * e2), std::sqrt(dx * f2));
    }

}    // namespace

void runGaussian(Run const& run) {
    gaussian<P1State>(run);
}

void runGaussianM1(Run const& run) {
    gaussian<RadiationState>(run);
}

void runFront(Run const& run) {
    HyperSubgrid<double, 1, width, 1, ImexTransport<1>, RadiationState> grid;
    double const hot = getCodeConstants().aR * sqr(sqr(5000.0));
    grid.initialize([hot](auto const& x) { return radiationFront(x[0], hot); });
    auto const& u = grid.state();
    double const initial = u[1][0].sum();
    int const steps = advance(run.finalTime, 0.4 * dx, [&](double dt) {
        grid.beginStep();
        grid.stageDerivative(dt, 0);
        grid.endStep<false>();
    });
    checkEnergy(u[1][0].sum(), initial);
    checkEnergy(u[0][0].sum(), 0.45 * width * hot);
    auto file = profile(run, "");
    for (int i = 0; i < width; ++i) {
        double const energy = u[1][0][i], flux = u[0][0][i];
        if (!(energy > 0 && std::abs(flux) <= energy)) {
            throw std::runtime_error("Invalid M1 front moments");
        }
        if (run.output) {
            file << (i + 0.5) * dx << ',' << energy << ',' << flux << '\n';
        }
    }
    std::printf(
        "steps=%d energy=%.15g flux=%.15g\n", steps, dx * u[1][0].sum(), dx * u[0][0].sum());
}

void runMarshak(Run const& run) {
    constexpr double cold = 1e-12;
    std::array<Moments, width> radiation;
    std::array<double, width> material;
    radiation.fill(Moments({0, cold}));
    material.fill(cold);
    double injected = 0;
    int const steps = advance(run.finalTime, 0.4 * dx, [&](double dt) {
        // First-order HLL with physical end faces. Carry the shared face forward
        // so the old cell can be overwritten immediately after its last use.
        auto left = marshakFlux(radiation.front(), -1, 4);
        auto const right = marshakFlux(radiation.back(), 1, cold);
        injected += dt * (left[1] - right[1]);
        for (int i = 0; i < width; ++i) {
            auto& u = radiation[i];
            auto const face = i + 1 == width ?
                right :
                solveRiemannProblem(u, radiation[i + 1], 0, kMarshakOpacities.chi * dx);
            for (int f = 0; f < 2; ++f) {
                u[f] += (dt / dx) * (left[f] - face[f]);
            }
            marshakExchange(u, material[i], dt);
            left = face;
        }
    });

    auto file = profile(run, ",material");
    double total = 0;
    for (int i = 0; i < width; ++i) {
        auto const& u = radiation[i];
        if (!(u.sanityCheck() && material[i] > 0)) {
            throw std::runtime_error("Invalid Marshak state");
        }
        total += dx * (u[1] + material[i]);
        if (run.output) {
            file << (i + 0.5) * dx << ',' << u[1] << ',' << u[0] << ',' << material[i] << '\n';
        }
    }
    checkEnergy(total, 2 * cold + injected);
    std::printf(
        "steps=%d energy=%.15g net_incident=%.15g material_left=%.15g material_right=%.15g\n",
        steps, total, injected, material.front(), material.back());
}

void runDiffusion(Run const& run) {
    constexpr int n = kDiffusion.width, order = kDiffusion.order;
    constexpr double tau = 1e4;
    HyperSubgrid<double, 3, n, order, ImexTransport<order>, RadiationState> grid;
    diffusion::initialize(grid, n * tau);
    if (run.output) {
        grid.output(run.name.data(), 0, 0);
    }
    Scattering<order, 3> scattering;
    constexpr double maxStep = 0.8 / (std::numbers::sqrt3 * n * (2 * order - 1));
    int const steps = advance(
        run.finalTime, maxStep, [&](double dt) { scattering.advance(grid, dt, n * tau, tau); });
    auto const& energy = grid.state()[3][0];
    checkEnergy(energy.sum(), n * n * n);
    if (run.output) {
        grid.output(run.name.data(), steps, run.finalTime);
    }
    std::printf("steps=%d tau=%g energy_min=%.15g energy_max=%.15g\n", steps, tau, energy.min(),
        energy.max());
}

}    // namespace problems
