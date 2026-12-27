#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <utility>

#include "m2_closure.hpp"
#include "m3_closure.hpp"
#include "m4_closure.hpp"
#include "opacities.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "radiation.hpp"

namespace problems {
namespace {

    // E, Fx/c, Pxx, Qxxx and Rxxxx through the chosen rank.
    template <std::size_t N>
    using Slab = std::array<double, N>;

    radiation::M3 tensor(Slab<4> const& u) {
        return {u[0], u[1], 0, 0, u[2], 0, 0, (u[0] - u[2]) / 2, 0, u[3], 0, 0,
            (u[1] - u[3]) / 2, 0, 0, 0};
    }

    radiation::M4 tensor(Slab<5> const& u) {
        // Average the transverse factors over a ring of constant x cosine.
        radiation::M4 v{u[0], u[1], 0, 0, u[2], 0, 0, (u[0] - u[2]) / 2, 0, u[3], 0, 0,
            (u[1] - u[3]) / 2};
        v[16] = u[4];
        v[19] = (u[2] - u[4]) / 2;
        v[23] = .75 * (v[7] - v[19]);
        return v;
    }

    Slab<5> physicalFlux(Slab<5> const& u) {
        auto const s = radiation::closeM4Slab(tensor(u));
        return {u[1], u[2], u[3], u[4], s.s[0]};
    }

    Slab<3> physicalFlux(Slab<3> const& u) {
        auto const q = radiation::closeM2Slab(
            {u[0], u[1], 0, 0, u[2], 0, 0, 0.5 * (u[0] - u[2]), 0});
        return {u[1], u[2], q(0, 0, 0)};
    }

    Slab<4> physicalFlux(Slab<4> const& u) {
        auto const r = radiation::closeM3Slab(tensor(u));
        return {u[1], u[2], u[3], r(0, 0, 0, 0)};
    }

    template <std::size_t N>
    Slab<N> boundaryFlux(Slab<N> const& u, int outward, double bath) {
        Slab<N> flux;
        if constexpr (N == 5) {
            flux = radiation::outgoingM4Slab(u[0], u[1], u[2], u[3], u[4], outward);
            flux[3] += bath / 10;
            flux[4] -= outward * bath / 12;
        } else if constexpr (N == 4) {
            flux = radiation::outgoingM3Slab(u[0], u[1], u[2], u[3], outward);
            flux[3] += bath / 10;
        } else {
            flux = radiation::outgoingM2Slab(u[0], u[1], u[2], outward);
        }
        // Incoming isotropic bath integrated over the opposite hemisphere.
        flux[0] -= outward * bath / 4;
        flux[1] += bath / 6;
        flux[2] -= outward * bath / 8;
        return flux;
    }

    template <std::size_t N>
    void marshak(Run const& run) {
        constexpr int width = kSlab.width;
        constexpr double dx = 1.0 / width, cold = 1e-12;
        double const ratio = getOptions().radiation.clightRsla;
        std::array<Slab<N>, width> rad;
        std::array<double, width> material;
        Slab<N> initial{cold, 0, cold / 3};
        if constexpr (N == 5)
            initial[4] = cold / 5;
        rad.fill(initial);
        material.fill(cold);
        double injected = 0;
        int steps = 0;
        for (double time = 0; time < run.finalTime; ++steps) {
            double const dt = std::min(run.finalTime - time, 0.4 * dx * ratio);
            if (!(time + dt > time)) {
                throw std::runtime_error("Marshak time step stalled");
            }
            double const courant = dt / (ratio * dx);
            double const reducedDt = dt / ratio;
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
                    for (std::size_t f = 0; f < N; ++f) {
                        face[f] = 0.5 * (flux[f] + next[f] + (u[f] - v[f]));
                    }
                    flux = next;
                }
                for (std::size_t f = 0; f < N; ++f) {
                    u[f] += courant * (left[f] - face[f]);
                }
                // Put E last and damp departures from isotropic emission.
                if constexpr (N == 5)
                    u[4] -= u[0] / 5;
                u[2] -= u[0] / 3;
                std::swap(u[0], u.back());
                stationaryExchange(u, material[i], kMarshakOpacities, reducedDt, ratio);
                std::swap(u[0], u.back());
                u[2] += u[0] / 3;
                if constexpr (N == 5)
                    u[4] += u[0] / 5;
                if (!(u[0] > 0 && u[1] * u[1] <= u[0] * u[2] && u[2] <= u[0] && material[i] > 0)) {
                    throw std::runtime_error("Invalid Marshak state");
                }
                left = face;
            }
            time += dt;
        }

        std::ofstream file;
        if (run.output) {
            file.exceptions(std::ios::badbit | std::ios::failbit);
            file.open(std::string(run.name) + ".csv");
            file << (N == 5 ? "x,E,F,Pxx,Qxxx,Rxxxx,material\n" :
                         N == 4 ? "x,E,F,Pxx,Qxxx,material\n" : "x,E,F,Pxx,material\n")
                 << std::setprecision(17);
        }
        double total = 0;
        for (int i = 0; i < width; ++i) {
            auto const& u = rad[i];
            if constexpr (N == 5) {
                if (!radiation::m4Realizable(tensor(u), true)) {
                    throw std::runtime_error("Invalid M4 Marshak moments");
                }
            } else if constexpr (N == 4) {
                if (!radiation::m3Realizable(tensor(u), true)) {
                    throw std::runtime_error("Invalid M3 Marshak moments");
                }
            }
            total += dx * (ratio * u[0] + material[i]);
            if (run.output) {
                file << (i + 0.5) * dx;
                for (double value : u) {
                    file << ',' << value;
                }
                file << ',' << material[i] << '\n';
            }
        }
        if (run.output) {
            file.close();
        }
        double const expected = (1 + ratio) * cold + injected;
        if (!(std::abs(total - expected) <= 1e-10 * expected)) {
            throw std::runtime_error("Marshak energy budget failed");
        }
        std::printf(
            "steps=%d energy=%.15g net_incident=%.15g material_left=%.15g material_right=%.15g\n",
            steps, total, injected, material.front(), material.back());
    }

}    // namespace

void runMarshakM2(Run const& run) {
    marshak<3>(run);
}

void runMarshakM3(Run const& run) {
    marshak<4>(run);
}

void runMarshakM4(Run const& run) {
    marshak<5>(run);
}

}    // namespace problems
