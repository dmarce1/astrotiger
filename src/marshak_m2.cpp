#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>

#include "m2_closure.hpp"
#include "opacities.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "radiation.hpp"

namespace problems {
namespace {

    using Slab = std::array<double, 3>;    // E, Fx/c, Pxx

    Slab physicalFlux(Slab const& u) {
        auto const q = radiation::closeM2Slab(
            {u[0], u[1], 0, 0, u[2], 0, 0, 0.5 * (u[0] - u[2]), 0});
        return {u[1], u[2], q(0, 0, 0)};
    }

    Slab boundaryFlux(Slab const& u, int outward, double bath) {
        auto flux = radiation::outgoingM2Slab(u[0], u[1], u[2], outward);
        // Incoming isotropic bath integrated over the opposite hemisphere.
        flux[0] -= outward * bath / 4;
        flux[1] += bath / 6;
        flux[2] -= outward * bath / 8;
        return flux;
    }

}    // namespace

void runMarshakM2(Run const& run) {
    constexpr int width = kSlab.width;
    constexpr double dx = 1.0 / width, cold = 1e-12;
    double const ratio = getOptions().radiation.clightRsla;
    std::array<Slab, width> rad;
    std::array<double, width> material;
    rad.fill({cold, 0, cold / 3});
    material.fill(cold);
    double injected = 0;
    int steps = 0;
    for (double time = 0; time < run.finalTime; ++steps) {
        double const dt = std::min(run.finalTime - time, 0.4 * dx * ratio);
        if (!(time + dt > time)) {
            throw std::runtime_error("M2 Marshak time step stalled");
        }
        auto left = boundaryFlux(rad.front(), -1, 4);
        auto const right = boundaryFlux(rad.back(), 1, cold);
        injected += dt * (left[0] - right[0]);
        // Carry the physical flux forward so each cell needs one closure for
        // its two interior Lax-Friedrichs faces.
        auto flux = physicalFlux(rad.front());
        for (int i = 0; i < width; ++i) {
            auto& u = rad[i];
            auto face = right;
            if (i + 1 < width) {
                auto const& v = rad[i + 1];
                auto const next = physicalFlux(v);
                for (int f = 0; f < 3; ++f) {
                    face[f] = 0.5 * (flux[f] + next[f] + (u[f] - v[f]));
                }
                flux = next;
            }
            for (int f = 0; f < 3; ++f) {
                u[f] += dt / (ratio * dx) * (left[f] - face[f]);
            }
            // Isotropic emission changes the pressure trace. Extinction
            // damps the flux and the traceless part of the pressure.
            Slab exchange{u[1], u[2] - u[0] / 3, u[0]};
            stationaryExchange(exchange, material[i], kMarshakOpacities, dt / ratio, ratio);
            u = {exchange[2], exchange[0], exchange[1] + exchange[2] / 3};
            if (!(u[0] > 0 && u[1] * u[1] <= u[0] * u[2] && u[2] <= u[0] && material[i] > 0)) {
                throw std::runtime_error("Invalid M2 Marshak state");
            }
            left = face;
        }
        time += dt;
    }

    std::ofstream file;
    if (run.output) {
        file.exceptions(std::ios::badbit | std::ios::failbit);
        file.open(std::string(run.name) + ".csv");
        file << "x,E,F,Pxx,material\n" << std::setprecision(17);
    }
    double total = 0;
    for (int i = 0; i < width; ++i) {
        auto const& u = rad[i];
        total += dx * (ratio * u[0] + material[i]);
        if (run.output) {
            file << (i + 0.5) * dx << ',' << u[0] << ',' << u[1] << ',' << u[2] << ','
                 << material[i] << '\n';
        }
    }
    if (run.output) {
        file.close();
    }
    double const expected = (1 + ratio) * cold + injected;
    if (!(std::abs(total - expected) <= 1e-10 * expected)) {
        throw std::runtime_error("M2 Marshak energy budget failed");
    }
    std::printf(
        "steps=%d energy=%.15g net_incident=%.15g material_left=%.15g material_right=%.15g\n",
        steps, total, injected, material.front(), material.back());
}

}    // namespace problems
