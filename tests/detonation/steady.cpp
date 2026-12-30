// Shock-attached, prescribed-speed planar reaction structure. No shock
// smearing or source limiter. Follow the subsonic branch only, terminating
// before the sonic point. Kushnir (2019), equations (1) and (4).
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>

#include <helmholtz/eos.hpp>

#include "planar_detonation.hpp"

namespace {

struct State {
    double y = 0.25; // v/v0 = rho0/rho in the shock frame
    double temperature = 3.e9;
    double q = 0;
    double distance = 0;
    nuclear::Fractions x;
};

struct Wave {
    helmholtz::Eos eos;
    double rho0, speed, p0, e0;
    Wave(double rho, double d, nuclear::Fractions const &x) : rho0(rho), speed(d) {
        auto const m = detonation::plasma(x);
        auto const fuel = eos.evaluate({2.e8, rho0, m.abar, m.zbar});
        p0 = fuel.total.pressure.value;
        e0 = fuel.total.energy.value;
    }

    // Solve p_EOS(rho, e_H, X) = p_Rayleigh. Conservation of mass fixes
    // velocity, energy fixes e_H, and de_H/dy = -p_Rayleigh/rho0.
    void recover(State &a) const {
        auto const mix = detonation::plasma(a.x);
        double const ram = rho0 * speed * speed;
        for (int it = 0; it < 24; ++it) {
            double const rho = rho0 / a.y;
            double const p = p0 + ram * (1 - a.y);
            double const e = e0 + a.q + 0.5 * (p + p0) * (1 - a.y) / rho0;
            a.temperature = eos.temperature_from_energy(rho, e, mix, a.temperature);
            auto const z = eos.evaluate({a.temperature, rho, mix.abar, mix.zbar});
            auto const &pressure = z.total.pressure;
            auto const &energy = z.total.energy;
            double const residual = pressure.value - p;
            if (std::abs(residual) < 1.e-11 * p &&
                std::abs(energy.value - e) < 1.e-11 * e &&
                a.y * speed < z.response.newtonian_sound_speed)
                return;
            double const drho = -rho / a.y;
            double const dt = (-p / rho0 - energy.d_density * drho) / energy.d_temperature;
            double const slope = pressure.d_density * drho + pressure.d_temperature * dt + ram;
            if (!(slope < 0))
                break;
            a.y -= std::clamp(residual / slope, -0.05, 0.05);
            if (!(a.y > 0 && a.y < 1))
                break;
        }
        throw std::runtime_error("Lost the strong branch of the reactive Hugoniot");
    }
};

struct Crossing {
    double distance, heat;
};

Crossing structure(bool carbon, double rho0, double speed, double tolerance) {
    using namespace detonation;
    Problem const p{carbon ? Fuel::carbonOxygen : Fuel::helium, Start::slab, 1., 8};
    State a;
    a.x = p.mixture();
    Wave const wave(rho0, speed, a.x);
    wave.recover(a);
    nuclear::Network const net;
    auto const slot = carbon ? isotope(6, 12) : isotope(2, 4);
    double dt = carbon ? 1.e-11 : 1.e-8;
    double target = carbon ? 0.05 : 0.9;
    for (int step = 0; step < 20000; ++step) {
        State next = a;
        auto const change = net.burn(rho0 / a.y, a.temperature, dt, next.x);
        double moved = 0;
        for (std::size_t j = 0; j < next.x.size(); ++j)
            moved += std::abs(a.x[j] - next.x[j]);
        // Reject and shorten the actual travel interval, never the reaction
        // clock alone. Rerun the burn from the last accepted composition.
        double const error = std::max(0.5 * moved, std::abs(change.specificHeatRelease) / 1.e18);
        if (error > tolerance) {
            dt *= 0.5;
            continue;
        }
        next.q += change.specificHeatRelease;
        wave.recover(next);
        next.distance += 0.5 * wave.speed * (a.y + next.y) * dt;
        if (next.x[slot] <= target) {
            double const weight = (a.x[slot] - target) / (a.x[slot] - next.x[slot]);
            Crossing const z{std::lerp(a.distance, next.distance, weight),
                std::lerp(a.q, next.q, weight)};
            std::cout << "steady network=" << nuclear::name << " fuel=" << (carbon ? "co" : "he")
                      << " rho0=" << rho0 << " max_change=" << tolerance << " D_input=" << wave.speed
                      << " X=" << target << " x_cm=" << z.distance << " q=" << z.heat << '\n';
            if (target != 0.9)
                return z;
            target = 0.5;
        }
        if (error < 0.4 * tolerance)
            dt *= 1.5;
        a = next;
    }
    throw std::runtime_error("Failed to reach the requested fuel depletion");
}

void converge(bool carbon, double rho, double speed) {
    structure(carbon, rho, speed, 0.01);
    auto const mid = structure(carbon, rho, speed, 0.005);
    auto const fine = structure(carbon, rho, speed, 0.0025);
    if (!(fine.heat > 0 && fine.distance > 0 &&
            std::abs(mid.heat / fine.heat - 1) < 0.05 &&
            std::abs(mid.distance / fine.distance - 1) < 0.05))
        throw std::runtime_error("Reaction structure not converged to 5 percent");
}

}    // namespace

int main() try {
    std::cout << std::setprecision(12);
    converge(true, 1.e7, 1.157e9);     // Kushnir §5.1.1
    converge(false, 1.e7, 1.432e9);    // §5.2.1
    converge(false, 1.e6, 1.5342e9);   // slab density, published CJ speed (Table 8)
    return 0;
} catch (std::exception const &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
