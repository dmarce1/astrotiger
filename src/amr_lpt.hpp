// Common gas and particle start for the stationary periodic AMR solver.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <vector>

#include "amr_layout.hpp"
#include "dark_matter_detail.hpp"
#include "euler_state.hpp"
#include "lpt.hpp"
#include "options.hpp"

namespace problems {

// The synchronized AMR driver already owns the checkpoint rows and base
// patches here. Use the same bounded slab gather as the local KDK driver.
// No Fourier grid or additional Eulerian density array is needed here.
inline std::vector<dark_matter::Particle> initialMatter(Options const &options, double gravity) {
    auto const count = options.initial.particleCount;
    auto const length = options.grid.boxLength;
    if (options.amr.distributed) {
#ifdef ASTROTIGER_DISTRIBUTED_2LPT
        return dark_matter::generate2LptDistributed(options.lpt, options.lptEpoch, length, count, gravity);
#else
        throw std::invalid_argument("Distributed 2LPT requires ASTROTIGER_DISTRIBUTED_2LPT=ON");
#endif
    }
    return dark_matter::generate2Lpt(options.lpt, options.lptEpoch, length, count, gravity);
}

std::vector<dark_matter::Particle> initialGasAndMatter(auto &mesh, double length, double gravity) {
    using Gas = EulerStateHLLC<double, 3>;
    auto const &options = getOptions();
    auto const &bg = options.lpt.background;
    double const a = options.lptEpoch;
    if (!(bg.omegaC > 0 && bg.omegaB > 0)) {
        throw std::invalid_argument("cosmology_3d requires positive lpt.omegaB and lpt.omegaC");
    }
    double const matter = bg.omegaB + bg.omegaC;
    double const baryons = bg.omegaB / matter;
    double const cold = bg.omegaC / matter;
    double const internal = bg.baryonPressureRatio(a) * Gas::kInverseGammaMinusOne;
    if (!(internal > 0 && std::isfinite(internal))) {
        throw std::invalid_argument("Invalid initial gas thermal energy");
    }
    int const width = mesh.baseWidth();
    auto const inverseVolume = dark_matter::detail::inverseCellVolume(width, length);
    dark_matter::detail::Cloud const cloud(width, length);
    auto particles = initialMatter(options, gravity);

    // Fresh level-zero patches have zero coefficients. Accumulate the gas
    // means directly in their DG storage, in global lattice ID order. The
    // normal conservative regrid transfers these means to any refined leaves.
    int const stride = amr::refinementPower(mesh.maxLevel());
    for (auto &body : particles) {
        // x is comoving and p = a^2 dx/dt. Use a physical periodic snapshot
        // with peculiar velocities, without a nonperiodic Hubble flow.
        double energy = internal;
        for (int d = 0; d < 3; ++d) {
            body.position[d] = dark_matter::detail::wrap(a * body.position[d], length);
            body.momentum[d] /= a;
            energy += 0.5 * body.momentum[d] * body.momentum[d];
        }
        double const density = double(inverseVolume * body.mass * baryons);
        body.mass *= cold;
        cloud.visit(body.position, [&](int i, int j, int k, double weight) {
            auto const p = mesh.leafAt({i * stride, j * stride, k * stride});
            auto const cell = mesh.region(p).box.flatten({i, j, k});
            auto &fields = mesh.state(p);
            double const rho = weight * density;
            fields[3][0][cell] += rho;
            fields[4][0][cell] += rho * energy;
            for (int d = 0; d < 3; ++d) {
                fields[d][0][cell] += rho * body.momentum[d];
            }
        });
    }
    dark_matter::validate(particles, length);
    double low = std::numeric_limits<double>::infinity(), high = 0;
    for (std::size_t p = 0; p < mesh.size(); ++p) {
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
            fields[5][0][cell] = Gas::entropyTracer(heat);
        }
    }
    auto const gas = mesh.totals();
    double const volume = length * length * length;
    double const gasMass = gas[3] * volume;
    std::printf("lpt_epoch=%.17g physical_box=%.17g distributed_2lpt=%d "
                "gas_mass=%.17g gas_density_min=%.17g gas_density_max=%.17g "
                "gas_px=%.17g gas_py=%.17g gas_pz=%.17g gas_energy=%.17g gas_specific_internal=%.17g\n",
        a, length, int(options.amr.distributed), gasMass, low, high,
        gas[0] * volume, gas[1] * volume, gas[2] * volume, gas[4] * volume, internal);
    return particles;
}

}    // namespace problems
