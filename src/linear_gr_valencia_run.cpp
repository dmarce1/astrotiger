#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <stdexcept>

#include "linear_gr_valencia.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems {
namespace {
    using namespace linear_gr::hydro;

    template <int N>
    void evolve(Run const &run) {
        auto const &gas = getOptions().hydro;
        Parameters const p{.gamma = gas.gamma,
            .limiter = gas.valenciaLimiter,
            .shockThreshold = gas.shockThreshold,
            .atmosphere = {gas.atmosphereDensity, gas.atmospherePressure, gas.atmosphereCutoff,
                gas.maxMagnetization},
            .background = periodicBackground(gas.gamma)};
        Dg<1, N> grid(run.width, p);
        grid.initialize([&](auto const &x) { return periodicGas(x[0], p.gamma); });
        double initialMass = 0;
        grid.forEachNode([&](auto const &, State const &u, double w) {
            initialMass += w * u.fluid[valencia::mass];
        });
        double const initialCorrection = grid.statistics().massChange;
        double time = 0;
        std::size_t steps = 0;
        while (time < run.finalTime) {
            double const dt = std::min(grid.stableStep(0.4), run.finalTime - time);
            if (!(time + dt > time)) {
                throw std::runtime_error("Harmonic GRHD timestep underflow");
            }
            grid.step(dt);
            time += dt;
            ++steps;
        }

        std::ofstream csv;
        if (run.output) {
            csv.exceptions(std::ios::failbit | std::ios::badbit);
            csv.open("grhd_linear_gr.csv");
            csv << "x,rho,pressure,v_x,sqrt_gamma_D,sqrt_gamma_tau,alpha,beta_x,hbar_tt,"
                   "hbar_tx,pi_tt,T_tt_minus_background,C_t,C_x,C_y,C_z\n" << std::setprecision(17);
        }
        double mass = 0, harmonic = 0, rate = 0, reduction = 0, peakV = 0, peakH = 0;
        grid.forEachNodeWithGradient([&](auto const &x, State const &u, double w,
                                        linear_gr::Gradient const &du) {
            auto const &g = u.geometry;
            auto const adm = Coupled::MetricOnly{}(g);
            valencia::Point const point(adm, u.fluid, p.gamma);
            auto const t = source(adm, point, p);
            auto const residual = linear_gr::constraints(g, du, t);
            auto const &v = point.primitive;
            mass += w * u.fluid[valencia::mass];
            peakV = std::max(peakV, std::abs(v.velocity[0]));
            peakH = std::max(peakH, std::abs(g.h[0]));
            for (double c : residual.harmonic) {
                harmonic += w * c * c;
            }
            for (double c : residual.harmonicRate) {
                rate += w * c * c;
            }
            for (auto const &row : residual.reduction) {
                for (double c : row) {
                    reduction += w * c * c;
                }
            }
            if (run.output) {
                csv << x[0] << ',' << v.rho << ',' << v.pressure << ',' << v.velocity[0] << ','
                    << u.fluid[valencia::mass] << ',' << u.fluid[valencia::tau] << ','
                    << point.lapse << ',' << adm[fo_ccz4::beta] << ',' << g.h[0] << ','
                    << g.h[1] << ',' << g.pi[0] << ',' << t[0];
                for (double c : residual.harmonic) {
                    csv << ',' << c;
                }
                csv << '\n';
            }
        });
        if (run.output) {
            csv.close();
        }
        auto const &stats = grid.statistics();
        double const corrected = mass - initialMass - (stats.massChange - initialCorrection);
#ifndef NDEBUG
        if (!std::isfinite(corrected + harmonic + rate + reduction + peakV + peakH)) {
            throw std::runtime_error("Nonfinite harmonic GRHD diagnostics");
        }
#endif
        std::printf("grhd_linear_gr steps=%zu t=%.12g peak_vx=%.12g peak_hbar_tt=%.12g "
                    "harmonic_l2=%.12g harmonic_rate_l2=%.12g reduction_l2=%.12g "
                    "limited_cells=%zu atmosphere_resets=%zu corrected_relative_mass_change=%.12g\n",
            steps, time, peakV, peakH, std::sqrt(harmonic), std::sqrt(rate), std::sqrt(reduction),
            stats.limitedCells, stats.atmosphereResets, corrected / initialMass);
    }
}    // namespace

void runLinearGrHydro(Run const &run) {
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
        throw std::invalid_argument("Harmonic GRHD requires grid.order 1, 2, 3 or 4");
    }
}

}    // namespace problems
