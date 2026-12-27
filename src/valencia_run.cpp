#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <stdexcept>
#include <string>
#include <type_traits>

#include "grmhd_coupled.hpp"
#include "grmhd_wave.hpp"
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

namespace grmhd {

State expandingGas(double x, double gamma, bool perturbed) {
    // Preserve the constraint-satisfying total E of the GRHD initial slice.
    // A uniform densitized normal field makes d_i(sqrt(gamma) B^i) zero.
    auto const seed = valencia::expandingGas(x, gamma, perturbed);
    auto const &g = seed.geometry;
    double const phi = std::exp(g[fo_ccz4::logPhi]);
    double const invVolume = phi * phi * phi;
    double const wave = perturbed ? 0.2 * std::sin(2 * std::numbers::pi * x) : 0;
    Vector const field{0.02 * invVolume, 0.025 * (1 + wave) * invVolume, 0};
    double const magneticEnergy = 0.5 * (field[0] * field[0] + field[1] * field[1]) / (phi * phi);
    double const gas = (seed.fluid[mass] + seed.fluid[tau]) * invVolume - magneticEnergy;
    return {g, fromPrimitive(g, {0.75 * gas, {}, 0.25 * (gamma - 1) * gas, field, 0}, gamma)};
}

} // namespace grmhd

namespace problems {
namespace {

template <int N, class Model>
void evolve(Run const &run) {
    using State = typename Model::State;
    using Point = typename Model::Point;
    using valencia::mass;
    using valencia::tau;
    constexpr bool magnetized = std::is_same_v<Model, grmhd::Coupled>;
    typename Model::Parameters const p{.gamma = getOptions().hydro.gamma,
        .fixedMetric = run.name == "grmhd_alfven"};
    fo_ccz4::Dg<1, N, Model> grid(run.width, p);
    grid.initialize([&](auto const &x) {
        if constexpr (magnetized) {
            if (p.fixedMetric) {
                auto const g = fo_ccz4::minkowski();
                return State{g, grmhd::fromPrimitive(g, grmhd::alfvenWave(x[0], 0, p.gamma), p.gamma)};
            }
            return grmhd::expandingGas(x[0], p.gamma, true);
        } else {
            return valencia::expandingGas(x[0], p.gamma, run.name == "grhd_wave");
        }
    });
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
        csv << "x,rho,pressure,v_x,v_y,v_z,sqrt_gamma_D,sqrt_gamma_tau,alpha,phi,K,Theta";
        if (!p.fixedMetric) {
            csv << ",H,M_x,M_y,M_z";
        }
        if constexpr (magnetized) {
            csv << ",B_x,B_y,B_z,cleaning,div_B";
        }
        csv << '\n' << std::setprecision(17);
    }
    double finalMass = 0, h = 0, m = 0, divergence = 0, error = 0;
    constexpr int field = magnetized ? int(fo_ccz4::State{}.size()) + grmhd::magnetic : -1;
    grid.template forEachNodeWithGradient<field>([&](auto const &x, State const &u, double w,
        fo_ccz4::Gradient const &dg, double div = 0) {
        auto const &g = u.geometry;
        Point const gas(g, u.fluid, p.gamma);
        finalMass += w * u.fluid[mass];
        fo_ccz4::Constraints residual{};
        if (!p.fixedMetric) {
            residual = constraints(g, dg, gas);
            h += w * residual.hamiltonian * residual.hamiltonian;
            for (double value : residual.momentum) {
                m += w * value * value;
            }
        }
        if constexpr (magnetized) {
            div /= gas.volume;
            divergence += w * div * div;
            if (p.fixedMetric) {
                auto const exact = grmhd::alfvenWave(x[0], time, p.gamma);
                for (int i = 0; i < 3; ++i) {
                    double const delta = gas.primitive.magnetic[i] - exact.magnetic[i];
                    error += w * delta * delta;
                }
            }
        }
        if (run.output) {
            csv << x[0] << ',' << gas.primitive.rho << ',' << gas.primitive.pressure;
            for (double v : gas.primitive.velocity) {
                csv << ',' << v;
            }
            csv << ',' << u.fluid[mass] << ',' << u.fluid[tau] << ',' << gas.lapse << ','
                << std::exp(g[fo_ccz4::logPhi]) << ',' << g[fo_ccz4::K] << ','
                << g[fo_ccz4::theta];
            if (!p.fixedMetric) {
                csv << ',' << residual.hamiltonian;
                for (double value : residual.momentum) {
                    csv << ',' << value;
                }
            }
            if constexpr (magnetized) {
                for (double b : gas.primitive.magnetic) {
                    csv << ',' << b;
                }
                csv << ',' << gas.primitive.cleaning << ',' << div;
            }
            csv << '\n';
        }
    });
    if (run.output) {
        csv.close();
    }
    if (!std::isfinite(finalMass + h + m + divergence + error)) {
        throw std::runtime_error("Nonfinite Valencia diagnostics");
    }
    std::printf("%s steps=%zu t=%.12g gamma=%.12g mass=%.12g relative_mass_change=%.12g",
        magnetized ? "grmhd" : "valencia", steps, time, p.gamma, finalMass,
        (finalMass - initialMass) / initialMass);
    if (!p.fixedMetric) {
        std::printf(" hamiltonian_l2=%.12g momentum_l2=%.12g", std::sqrt(h), std::sqrt(m));
    }
    if constexpr (magnetized) {
        std::printf(" div_B_l2=%.12g", std::sqrt(divergence));
        if (p.fixedMetric) {
            std::printf(" magnetic_error_l2=%.12g", std::sqrt(error));
        }
    }
    std::printf("\n");
}

template <class Model>
void dispatch(Run const &run) {
    switch (run.order) {
    case 1:
        return evolve<1, Model>(run);
    case 2:
        return evolve<2, Model>(run);
    case 3:
        return evolve<3, Model>(run);
    case 4:
        return evolve<4, Model>(run);
    default:
        throw std::invalid_argument("Valencia requires grid.order 1, 2, 3 or 4");
    }
}

} // namespace

void runValencia(Run const &run) {
    if (run.name.starts_with("grmhd_")) {
        return dispatch<grmhd::Coupled>(run);
    }
    return dispatch<valencia::Coupled>(run);
}

} // namespace problems
