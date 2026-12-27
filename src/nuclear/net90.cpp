#include <algorithm>
#include <array>
#include <cmath>
#include <mutex>
#include <stdexcept>

#include "backend.hpp"

namespace nuclear {
namespace {

    static_assert(count == 89);

    extern "C" void astro_net90_species(int* z, int* a);
    extern "C" void astro_net90_step(double rho, double t, double dt, double cv, double dedYe,
        double const* xin, double* xout, double* tOut, double* heat, int* success);

    // The upstream Fortran module shares Newton workspace and the electron
    // abundance across calls. Only the Fortran step needs serialization.
    std::mutex workspace;

    void checkTable(double rho, double t, helmholtz::Composition mix) {
        double const rhoYe = rho * (mix.zbar / mix.abar);
        if (!(t >= 1.e7 && t < 1.e11 && rhoYe >= 1.e6 && rhoYe <= 1.e11)) {
            throw std::out_of_range("net90 requires T in [1e7,1e11) and rho Ye in [1e6,1e11]");
        }
    }

}    // namespace

Isotopes const& isotopes() {
    static auto const nuclei = [] {
        std::array<int, count> z, a;
        astro_net90_species(z.data(), a.data());
        Isotopes result{};
        for (std::size_t i = 0; i < count; ++i) {
            result[i] = {static_cast<unsigned>(z[i]), static_cast<unsigned>(a[i])};
        }
        return result;
    }();
    return nuclei;
}

double detail::integrate(double rho, double t, double dt, Fractions& x) {
    auto const& table = eos();
    auto mix = composition(x);
    checkTable(rho, t, mix);
    double elapsed = 0;
    double heat = 0;
    double step = std::min(dt, 2.e-3);
    for (int attempts = 0; elapsed < dt; ++attempts) {
        if (attempts >= 150000 || elapsed + step <= elapsed || step < 1.e-30) {
            throw std::runtime_error("net90 timestep exhausted");
        }
        auto const gas = table.evaluate({t, rho, mix.abar, mix.zbar});
        double const dedYe = mix.abar * gas.gas.energy.d_zbar;
        Fractions trial;
        double next, delta;
        int success;
        {
            std::lock_guard lock(workspace);
            astro_net90_step(rho, t, step, gas.response.cv, dedYe, x.data(), trial.data(), &next,
                &delta, &success);
        }
        // Follow the upstream one-zone driver's 1% temperature limit, with
        // rejection and retry before any change is committed.
        if (!success || !(std::abs(next - t) <= 0.01 * t && std::isfinite(delta))) {
            step *= 0.5;
            continue;
        }
        auto const after = composition(trial);
        try {
            next = table.temperature_from_energy(rho, gas.total.energy.value + delta, after, next);
        } catch (std::out_of_range const&) {
            step *= 0.5;
            continue;
        }
        if (std::abs(next - t) > 0.01 * t) {
            step *= 0.5;
            continue;
        }
        try {
            checkTable(rho, next, after);
        } catch (std::out_of_range const&) {
            // A valid initial state may leave the table during a trial step.
            throw std::runtime_error("net90 trial left the rate table");
        }
        mix = after;
        x = trial;
        heat += delta;
        t = next;
        elapsed += step;
        step = std::min({dt - elapsed, step * 1.25, 2.e-3});
    }
    return heat;
}

}    // namespace nuclear
