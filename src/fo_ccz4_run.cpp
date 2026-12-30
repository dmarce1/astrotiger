#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <stdexcept>

#include "fo_ccz4_dg.hpp"
#include "fo_ccz4_wave.hpp"
#include "problems.hpp"

namespace problems {
namespace {

template <int N>
void gaugeWaveRun(Run const &run) {
    using namespace fo_ccz4;
    Parameters p;
    p.k1 = p.k2 = p.k3 = p.eta = 0; // undamped test of Sec. IV B
    Dg<1, N> grid(run.width, p);
    grid.initialize([](auto const &x) { return gaugeWave(x, 0); });
    std::size_t steps = 0;
    double time = 0;
    while (time < run.finalTime) {
        double const dt = std::min(grid.stableStep(0.5), run.finalTime - time);
        if (!(time + dt > time)) {
            throw std::runtime_error("FO-CCZ4 timestep underflow");
        }
        grid.step(dt);
        time += dt;
        ++steps;
    }

    std::ofstream csv;
    if (run.output) {
        csv.exceptions(std::ios::failbit | std::ios::badbit);
        csv.open("gauge_wave.csv");
        csv << "x,alpha,alpha_exact,gamma_xx,gamma_xx_exact,K,K_exact,Theta,H,M_x,M_y,M_z\n"
            << std::setprecision(17);
    }
    double state = 0, lapse = 0, h = 0, m = 0;
    grid.forEachNodeWithGradient([&](auto const &x, State const &u, double w, Gradient const &du) {
        auto const exact = gaugeWave(x, time);
        for (std::size_t i = 0; i < u.size(); ++i) {
            double const delta = u[i] - exact[i];
            state = std::fma(w * delta, delta, state);
        }
        double const alpha = std::exp(u[logAlpha]), reference = std::exp(exact[logAlpha]);
        double const da = alpha - reference;
        lapse = std::fma(w * da, da, lapse);
        auto const residual = constraints(u, du);
        if (run.output) {
            csv << x[0] << ',' << alpha << ',' << reference
                << ',' << u[metric(0, 0)] * std::exp(-2 * u[logPhi]) << ','
                << std::exp(2 * exact[logAlpha]) << ',' << u[K] << ',' << exact[K] << ','
                << u[theta] << ',' << residual.hamiltonian;
            for (double v : residual.momentum) {
                csv << ',' << v;
            }
            csv << '\n';
        }
        h = std::fma(w * residual.hamiltonian, residual.hamiltonian, h);
        for (double v : residual.momentum) {
            m = std::fma(w * v, v, m);
        }
    });
    if (run.output) {
        csv.close();
    }
#ifndef NDEBUG
    if (!std::isfinite(state + lapse + h + m)) {
        throw std::runtime_error("Nonfinite FO-CCZ4 gauge-wave diagnostics");
    }
#endif
    std::printf("fo_ccz4 steps=%zu t=%.12g state_l2=%.12g lapse_l2=%.12g "
                "hamiltonian_l2=%.12g momentum_l2=%.12g\n",
        steps, time, std::sqrt(state), std::sqrt(lapse), std::sqrt(h), std::sqrt(m));
}

} // namespace

void runFoCcz4(Run const &run) {
    switch (run.order) {
    case 2:
        return gaugeWaveRun<2>(run);
    case 3:
        return gaugeWaveRun<3>(run);
    case 4:
        return gaugeWaveRun<4>(run);
    default:
        throw std::invalid_argument("gauge_wave requires grid.order 2, 3 or 4");
    }
}

} // namespace problems
