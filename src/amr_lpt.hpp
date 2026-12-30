// Common gas and particle start for the stationary periodic AMR solver.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_layout.hpp"
#include "dark_matter_detail.hpp"
#include "euler_state.hpp"
#include "lpt.hpp"
#include "options.hpp"

namespace problems {

using LptGas = EulerStateHLLC<double, 3>;

struct GasProjection {
    double a, length, baryons, cold, internal;
    long double inverseVolume;
    dark_matter::detail::Cloud cloud;
    bool live;

    // The same arithmetic applies to local bodies and crossing clouds.
    void convert(dark_matter::Particle &body) const {
        if (live) return;    // Generator already supplies comoving x and p = a v_pec.
        for (int d = 0; d < 3; ++d) {
            body.position[d] = dark_matter::detail::wrap(a * body.position[d], length);
            body.momentum[d] /= a;
        }
    }

    void deposit(dark_matter::Particle const &body, auto const &add) const {
        double energy = internal;
        for (double p : body.momentum) energy += 0.5 * p * p;
        double const density = double(inverseVolume * body.mass * baryons);
        cloud.visit(body.position, [&](int i, int j, int k, double weight) {
            add(i, j, k, weight * density, energy, body.momentum);
        });
    }
};

inline GasProjection gasProjection(int width, double length, double specificHeat = 0) {
    auto const &options = getOptions();
    auto const &bg = options.lpt.background;
    double const a = options.lptEpoch;
    if (!(bg.omegaC > 0 && bg.omegaB > 0)) {
        throw std::invalid_argument("cosmology_3d requires positive lpt.omegaB and lpt.omegaC");
    }
    double const matter = bg.omegaB + bg.omegaC;
    double const baryons = bg.omegaB / matter;
    double const cold = bg.omegaC / matter;
    // The console sends the already converted specific energy to owners.
    bool const live = options.grid.scale.enabled();
    double const internal = specificHeat ? specificHeat :
        (bg.baryonPressureRatio(a) * LptGas::kInverseGammaMinusOne) * (live ? a * a : 1.);
    if (!(internal > 0 && std::isfinite(internal))) {
        throw std::invalid_argument("Invalid initial gas thermal energy");
    }
    return {a, length, baryons, cold, internal,
        dark_matter::detail::inverseCellVolume(width, length), {width, length}, live};
}

std::pair<double, double> initialEntropy(auto &mesh) {
    double low = std::numeric_limits<double>::infinity(), high = 0;
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        if (!mesh.owns(p)) continue;
        auto &fields = mesh.state(p);
        auto const &density = fields[3][0];
        for (std::size_t cell = 0; cell < density.size(); ++cell) {
            double const rho = density[cell];
            if (!(rho > 0 && std::isfinite(rho))) {
                throw std::invalid_argument("Empty or invalid 2LPT gas cell. Increase initial.particleCount "
                                            "or decrease grid.cellsPerAxis");
            }
            low = std::min(low, rho);
            high = std::max(high, rho);
            double kinetic = 0;
            for (int d = 0; d < 3; ++d) {
                double const momentum = fields[d][0][cell];
                kinetic += 0.5 * (momentum / rho) * momentum;
            }
            // Conservatively mixing streams retains the subcell velocity
            // variance as heat. The entropy tracer uses this same energy.
            double const heat = fields[4][0][cell] - kinetic;
            if (!(heat > 0 && std::isfinite(heat))) {
                throw std::overflow_error("Invalid initial 2LPT gas energy");
            }
            fields[5][0][cell] = LptGas::entropyTracer(heat);
        }
    }
    return {low, high};
}

inline void reportGas(GasProjection const &projection, std::array<double, 5> const &gas,
    double low, double high) {
    auto const &options = getOptions();
    auto const a = projection.a, length = projection.length, internal = projection.internal;
    double const volume = length * length * length;
    double const gasMass = gas[3] * volume;
    std::printf("lpt_epoch=%.17g physical_box=%.17g distributed_2lpt=%d "
                "gas_mass=%.17g gas_density_min=%.17g gas_density_max=%.17g "
                "gas_px=%.17g gas_py=%.17g gas_pz=%.17g gas_energy=%.17g gas_specific_internal=%.17g\n",
        a, projection.live ? a * length : length, int(options.amr.distributed), gasMass, low, high,
        gas[0] * volume, gas[1] * volume, gas[2] * volume, gas[4] * volume, internal);
}

// Initial higher modes are zero. Conservative regridding acts on these
// cell means after both the local and distributed starts.
std::vector<dark_matter::Particle> initialGasAndMatter(auto &mesh, double length, double gravity) {
    auto const &options = getOptions();
    auto const projection = gasProjection(mesh.baseWidth(), length);
    auto particles = dark_matter::generate2Lpt(options.lpt, options.lptEpoch,
        options.grid.boxLength, options.initial.particleCount, gravity);
    int const stride = amr::refinementPower(mesh.maxLevel());
    for (auto &body : particles) {
        projection.convert(body);
        projection.deposit(body, [&](int i, int j, int k, double rho, double energy, auto const &v) {
            auto const p = mesh.leafAt({i * stride, j * stride, k * stride});
            auto const cell = mesh.region(p).box.flatten({i, j, k});
            auto &fields = mesh.state(p);
            fields[3][0][cell] += rho;
            fields[4][0][cell] += rho * energy;
            for (int d = 0; d < 3; ++d) fields[d][0][cell] += rho * v[d];
        });
        body.mass *= projection.cold;
    }
    dark_matter::validate(particles, length);
    auto const [low, high] = initialEntropy(mesh);
    reportGas(projection, mesh.totals(), low, high);
    return particles;
}

}    // namespace problems
