#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <stdexcept>
#include <string>

#include "options.hpp"
#include "problems.hpp"
#include "valencia_coupled.hpp"

namespace valencia {

State expandingGas(double x, double gamma, bool perturbed) {
    using std::numbers::pi;
    // gamma_ij = psi^4 delta_ij, K_ij = K gamma_ij/3 and S_i = 0.
    // The Hamiltonian constraint determines E from R = -8 psi^(-5) Delta psi.
    double const amplitude = perturbed ? 1.e-4 : 0;
    double const k = 2 * pi;
    double const delta = amplitude * std::sin(k * x), psi = 1 + delta;
    auto g = fo_ccz4::minkowski();
    g[fo_ccz4::K] = -0.6;
    g[fo_ccz4::logPhi] = -2 * std::log1p(delta);
    g[fo_ccz4::P] = -2 * k * amplitude * std::cos(k * x) / psi;
    double const curvature = 8 * k * k * delta / std::pow(psi, 5);
    double const energy = (curvature + 2 * g[fo_ccz4::K] * g[fo_ccz4::K] / 3) / (16 * pi);
    Primitive const initial{0.75 * energy, {}, 0.25 * (gamma - 1) * energy};
    return {g, fromPrimitive(g, initial, gamma)};
}

} // namespace valencia

namespace problems {
namespace {

template <int N>
void evolve(Run const &run) {
    using namespace valencia;
    Parameters const p{.gamma = getOptions().hydro.gamma};
    Dg<1, N> grid(run.width, p);
    bool const perturbed = run.name == "grhd_wave";
    grid.initialize([&](auto const &x) { return expandingGas(x[0], p.gamma, perturbed); });
    double initialMass = 0;
    grid.forEachNode([&](auto const &, State const &u, double w) {
        initialMass += w * u.fluid[mass];
    });
    double time = 0;
    std::size_t steps = 0;
    while (time < run.finalTime) {
        double const dt = std::min(grid.stableStep(0.4), run.finalTime - time);
        if (!(time + dt > time)) {
            throw std::runtime_error("Valencia timestep underflow");
        }
        grid.step(dt);
        time += dt;
        ++steps;
    }

    std::ofstream csv;
    if (run.output) {
        csv.exceptions(std::ios::failbit | std::ios::badbit);
        csv.open(std::string(run.name) + ".csv");
        csv << "x,rho,pressure,v_x,v_y,v_z,sqrt_gamma_D,sqrt_gamma_tau,alpha,phi,K,Theta,H,M_x,M_y,M_z\n"
            << std::setprecision(17);
    }
    double finalMass = 0, h = 0, m = 0;
    grid.forEachNodeWithGradient([&](auto const &x, State const &u, double w,
                                     fo_ccz4::Gradient const &dg) {
        auto const &g = u.geometry;
        Point const gas(g, u.fluid, p.gamma);
        auto const residual = constraints(g, dg, gas);
        finalMass += w * u.fluid[mass];
        h += w * residual.hamiltonian * residual.hamiltonian;
        for (double value : residual.momentum) {
            m += w * value * value;
        }
        if (run.output) {
            csv << x[0] << ',' << gas.primitive.rho << ',' << gas.primitive.pressure;
            for (double v : gas.primitive.velocity) {
                csv << ',' << v;
            }
            csv << ',' << u.fluid[mass] << ',' << u.fluid[tau] << ',' << gas.lapse << ','
                << std::exp(g[fo_ccz4::logPhi]) << ',' << g[fo_ccz4::K] << ','
                << g[fo_ccz4::theta] << ',' << residual.hamiltonian;
            for (double value : residual.momentum) {
                csv << ',' << value;
            }
            csv << '\n';
        }
    });
    if (run.output) {
        csv.close();
    }
    if (!std::isfinite(finalMass + h + m)) {
        throw std::runtime_error("Nonfinite Valencia diagnostics");
    }
    std::printf("valencia steps=%zu t=%.12g gamma=%.12g mass=%.12g relative_mass_change=%.12g "
                "hamiltonian_l2=%.12g momentum_l2=%.12g\n",
        steps, time, p.gamma, finalMass, (finalMass - initialMass) / initialMass,
        std::sqrt(h), std::sqrt(m));
}

} // namespace

void runValencia(Run const &run) {
    switch (run.order) {
    case 1:
        return evolve<1>(run);
    case 2:
        return evolve<2>(run);
    case 3:
        return evolve<3>(run);
    case 4:
        return evolve<4>(run);
    default:
        throw std::invalid_argument("Valencia requires grid.order 1, 2, 3 or 4");
    }
}

} // namespace problems
