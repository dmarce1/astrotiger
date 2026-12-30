// Shock-attached, prescribed-speed planar reaction structure. No shock
// smearing or source limiter. Follow the subsonic branch only, terminating
// before the sonic point. Kushnir (2019), equations (1) and (4).
#include <algorithm>
#include <charconv>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>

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

struct LostBranch : std::runtime_error {
    LostBranch() : std::runtime_error("Lost the strong branch of the reactive Hugoniot") {}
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
        throw LostBranch{};
    }
};

// One accepted interval advances the physical clock as well as the network.
bool advance(Wave const &wave, nuclear::Network const &net, State const &a, State &next,
    double tolerance, double &dt, double &error) {
    next = a;
    auto const change = net.burn(wave.rho0 / a.y, a.temperature, dt, next.x);
    double moved = 0;
    for (std::size_t j = 0; j < next.x.size(); ++j)
        moved += std::abs(a.x[j] - next.x[j]);
    // Reject and shorten the actual travel interval, never the reaction
    // clock alone. Rerun the burn from the last accepted composition.
    error = std::max(0.5 * moved, std::abs(change.specificHeatRelease) / 1.e18);
    if (error > tolerance) {
        dt *= 0.5;
        return false;
    }
    next.q += change.specificHeatRelease;
    wave.recover(next);
    next.distance += 0.5 * wave.speed * (a.y + next.y) * dt;
    return true;
}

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
        State next;
        double error;
        if (!advance(wave, net, a, next, tolerance, dt, error))
            continue;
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

double number(std::string_view text) {
    double value;
    auto const end = text.data() + text.size();
    auto const [ptr, error] = std::from_chars(text.data(), end, value);
    if (ptr != end || error != std::errc{} || !(value > 0 && std::isfinite(value)))
        throw std::invalid_argument("Expected a finite positive number");
    return value;
}

// Use the measured local speed, never the asymptotic CJ speed, when
// testing the corresponding finite-age reaction structure.
void compare(std::string_view fuel, double speed, double age, double tolerance) {
    using namespace detonation;
    if ((fuel != "he" && fuel != "co" && fuel != "mix") || tolerance > 0.01)
        throw std::invalid_argument("Invalid fuel or integration tolerance");
    Problem const p{fuel == "co" ? Fuel::carbonOxygen :
        (fuel == "he" ? Fuel::helium : Fuel::polluted), Start::slab, 1., 8};
    State a;
    a.x = p.mixture();
    Wave const wave(p.density(), speed, a.x);
    wave.recover(a);
    auto const slot = p.carbon() ? isotope(6, 12) : isotope(2, 4);
    nuclear::Network const net;
    auto parcel = a.x;
    auto const zone = net.burn(wave.rho0 / a.y, a.temperature, age, parcel);
    std::cout << "zone network=" << nuclear::name << " fuel=" << fuel
              << " D_input=" << speed << " age=" << age << " rho=" << wave.rho0 / a.y
              << " T=" << a.temperature << " X=" << parcel[slot]
              << " q=" << zone.specificHeatRelease << '\n';
    double time = 0, dt = p.carbon() ? 1.e-11 : 1.e-8;
    for (int step = 0; step < 20000 && time < age; ++step) {
        dt = std::min(dt, age - time);
        if (!(time + dt > time))
            throw std::runtime_error("Reaction clock stalled");
        State next;
        double error;
        try {
            if (!advance(wave, net, a, next, tolerance, dt, error))
                continue;
        } catch (LostBranch const &) {
            // This is a truncated conditional trajectory, never a match at
            // the requested age or evidence that the free wave quenched.
            std::cout << "truncated network=" << nuclear::name << " fuel=" << fuel
                      << " D_input=" << speed << " age=" << time << " max_change=" << tolerance
                      << " x_cm=" << a.distance << " X=" << a.x[slot] << " q=" << a.q << '\n';
            return;
        }
        time += dt;
        if (error < 0.4 * tolerance)
            dt *= 1.5;
        a = next;
    }
    if (time < age)
        throw std::runtime_error("Requested reaction age not reached");
    std::cout << "profile network=" << nuclear::name << " fuel=" << fuel
              << " D_input=" << speed << " age=" << time << " max_change=" << tolerance
              << " x_cm=" << a.distance << " X=" << a.x[slot] << " q=" << a.q << '\n';
}

}    // namespace

int main(int argc, char **argv) try {
    std::cout << std::setprecision(12);
    if (argc == 5) {
        compare(argv[1], number(argv[2]), number(argv[3]), number(argv[4]));
        return 0;
    }
    if (argc != 1)
        throw std::invalid_argument("steady [co|he|mix D_cm_s age_s max_change]");
    converge(true, 1.e7, 1.157e9);     // Kushnir §5.1.1
    converge(false, 1.e7, 1.432e9);    // §5.2.1
    converge(false, 1.e6, 1.5342e9);   // slab density, published CJ speed (Table 8)
    return 0;
} catch (std::exception const &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
