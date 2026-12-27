#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <numbers>
#include <stdexcept>
#include <string>

#include "linear_gr_poisson_dg.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems {
namespace {

    using namespace linear_gr::poisson;

    template <int D, int N>
    void evolve(Run const &run) {
        auto const &gas = getOptions().hydro;
        Parameters const params{.gamma = gas.gamma, .limiter = gas.valenciaLimiter,
            .shockThreshold = gas.shockThreshold,
            .atmosphere = {gas.atmosphereDensity, gas.atmospherePressure, gas.atmosphereCutoff,
                gas.maxMagnetization}};
        Dg<D, N> grid(run.width, params);
        grid.initialize([&](auto const &x) {
            constexpr double k = 2 * std::numbers::pi;
            double const contrast = 1.e-4 * std::cos(k * (x[0] + x[1] + x[2]));
            double const potential = -4 * std::numbers::pi * contrast / (D * k * k);
            Potentials const g{potential, potential};
            valencia::Primitive const v{1.e-3 + contrast, {}, (gas.gamma - 1) * 5.e-5};
            return State{g, valencia::fromPrimitive(Metric{}(g), v, gas.gamma)};
        });
        double initial = 0;
        grid.forEachNode([&](auto const &, State const &u, double w, auto const &) {
            initial += w * u.fluid[valencia::mass];
        });
        double const correction = grid.statistics().massChange;
        double time = 0;
        std::size_t steps = 0;
        while (time < run.finalTime) {
            double const dt = std::min(grid.stableStep(), run.finalTime - time);
            if (!(time + dt > time)) {
                throw std::runtime_error("Poisson GRHD timestep underflow");
            }
            grid.step(dt);
            time += dt;
            ++steps;
        }

        std::ofstream out;
        if (run.output) {
            out.exceptions(std::ios::failbit | std::ios::badbit);
            out.open(std::string(run.name) + ".csv");
            out << "x,rho,pressure,v_x,sqrt_gamma_D,sqrt_gamma_tau,alpha,phi,psi,"
                   "dx_phi,dx_psi,dt_psi,K";
            if constexpr (D > 1) {
                out << ",y,z,v_y,v_z,dy_phi,dy_psi,dz_phi,dz_psi";
            }
            out << '\n' << std::setprecision(17);
        }
        double mass = 0, speed = 0, lapse = 0, curvature = 0, slip = 0;
        grid.forEachNode([&](auto const &x, State const &u, double w, auto const &du) {
            auto const g = slice(u.geometry, du);
            valencia::Point const point(g, u.fluid, params.gamma);
            auto const &v = point.primitive;
            auto const [phi, psi] = u.geometry;
            speed = std::max(speed, std::abs(v.velocity[0]));
            lapse = std::max(lapse, std::abs(phi));
            curvature = std::max(curvature, std::abs(psi));
            slip = std::max(slip, std::abs(phi - psi));
            mass += w * u.fluid[valencia::mass];
            if (run.output) {
                out << x[0] << ',' << v.rho << ',' << v.pressure << ',' << v.velocity[0] << ','
                    << u.fluid[valencia::mass] << ',' << u.fluid[valencia::tau] << ','
                    << point.lapse << ',' << phi << ',' << psi << ',' << du.phi[0] << ','
                    << du.psi[0] << ',' << du.psiTime << ',' << g[fo_ccz4::K];
                if constexpr (D > 1) {
                    out << ',' << x[1] << ',' << x[2] << ',' << v.velocity[1] << ',' << v.velocity[2]
                        << ',' << du.phi[1] << ',' << du.psi[1] << ',' << (D == 3 ? du.phi[2] : 0.)
                        << ',' << (D == 3 ? du.psi[2] : 0.);
                }
                out << '\n';
            }
        });
        if (run.output) {
            out.close();
        }
        auto const &stats = grid.statistics();
        double const drift = (mass - initial - (stats.massChange - correction)) / initial;
        if (!std::isfinite(drift + speed + lapse + curvature + slip)) {
            throw std::runtime_error("Nonfinite Poisson GRHD diagnostics");
        }
        std::printf("%.*s steps=%zu t=%.12g peak_vx=%.12g peak_phi=%.12g peak_psi=%.12g "
                    "peak_slip=%.12g limited_cells=%zu atmosphere_resets=%zu "
                    "corrected_relative_mass_change=%.12g\n",
            int(run.name.size()), run.name.data(), steps, time, speed, lapse, curvature, slip,
            stats.limitedCells, stats.atmosphereResets, drift);
    }
    template <int D>
    void dispatch(Run const &run) {
        switch (run.order) {
        case 1:
            return evolve<D, 1>(run);
        case 2:
            return evolve<D, 2>(run);
        case 3:
            return evolve<D, 3>(run);
        case 4:
            return evolve<D, 4>(run);
        default:
            throw std::invalid_argument("Poisson GRHD requires grid.order 1 through 4");
        }
    }

} // namespace

void runGrhdPoisson(Run const &run) {
    if (run.name == "grhd_poisson") {
        return dispatch<1>(run);
    }
#ifdef ASTROTIGER_POISSON_FFTW
    if (run.name == "grhd_poisson_2d") {
        return dispatch<2>(run);
    }
    if (run.name == "grhd_poisson_3d") {
        return dispatch<3>(run);
    }
#endif
    throw std::invalid_argument("Unknown or unavailable Poisson GRHD problem");
}

} // namespace problems
