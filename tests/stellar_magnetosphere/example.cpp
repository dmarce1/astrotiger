#include <algorithm>
#include <charconv>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <numbers>
#include <stdexcept>
#include <string_view>

#include "balance.hpp"
#include "stellar_magnetosphere.hpp"

namespace {

template <class T>
T number(std::string_view s) {
    T x{};
    auto const end = s.data() + s.size();
    auto const result = std::from_chars(s.data(), end, x);
    if (result.ec != std::errc{} || result.ptr != end || !std::isfinite(x)) {
        throw std::invalid_argument("Expected a finite number");
    }
    return x;
}

}    // namespace

int main(int argc, char **argv) try {
    using namespace stellar;
    if (argc < 3 || argc > 13) {
        throw std::invalid_argument(
            "stellar_magnetosphere wind|dipole|tilted|magnetic prescribed|live|live_inertia"
            " [end shells nr ntheta nphi cfl_fraction outer omega floor polar_ratio]");
    }
    std::string_view const problem = argv[1], mode = argv[2];
    Setup s;
    if (mode == "prescribed") {
        s.mode = Mode::prescribed;
    } else if (mode == "live_inertia") {
        s.surfaceInertia = true;
    } else if (mode != "live") {
        throw std::invalid_argument("Expected prescribed, live or live_inertia");
    }
    bool const magnetic = problem == "magnetic";
    double const end = argc > 3 ? number<double>(argv[3]) : (magnetic ? 0.5 : 0.1);
    s.shells = argc > 4 ? number<int>(argv[4]) : 12;
    s.grid.radial = argc > 5 ? number<int>(argv[5]) : 25;
    s.grid.polar = argc > 6 ? number<int>(argv[6]) : 12;
    s.grid.azimuth = argc > 7 ? number<int>(argv[7]) : 12;
    double const fraction = argc > 8 ? number<double>(argv[8]) : 1.;
    s.grid.outer = argc > 9 ? number<double>(argv[9]) : (magnetic ? 36 : 2);
    s.omega = argc > 10 ? number<double>(argv[10]) : (magnetic ? 0.01509 : 0.1);
    s.floor = argc > 11 ? number<double>(argv[11]) : 0;
    s.polarRatio = argc > 12 ? number<int>(argv[12]) : 1;
    if (!(end > 0 && fraction > 0 && fraction <= 1)) {
        throw std::invalid_argument("Expected end > 0 and 0 < cfl_fraction <= 1");
    }
    auto system = [&]() {
        if (problem == "wind") {
            return System::wind(s);
        }
        if (problem == "dipole" || problem == "tilted") {
            return System::dipole(s, {0.05, problem == "dipole" ? 0. : std::numbers::pi / 4});
        }
        if (magnetic) {
            return System::magnetic(s, 0.005);
        }
        throw std::invalid_argument("Unknown or unavailable stellar model");
    }();
    auto const before = system.diagnostics();
    Budget b;
    Balance balance;
    int steps = 0;
    auto const &shell = system.exterior();
    while (shell.time() < end) {
        b += system.auditStep(std::min(end - shell.time(), fraction * system.maxStep()), balance);
        ++steps;
    }
    auto const d = system.diagnostics();
    double const de = d.exterior.energy - before.exterior.energy;
    double const dj = d.exterior.angular - before.exterior.angular;
    auto const source = s.mode == Mode::live ? Exchange{-d.change.energy, -d.change.angular} : b.surface;
    std::cout << std::setprecision(15) << problem << ' ' << mode << " time=" << shell.time()
              << " steps=" << steps << " dt_max=" << system.maxStep()
              << " shells=" << s.shells << " nr=" << s.grid.radial << " nt=" << s.grid.polar
              << " np=" << s.grid.azimuth << " omega_mid=" << system.omega(s.grid.polar / 2)
              << " max_domega=" << d.maxSpinChange << " mean_torque=" << b.surface.angular / end
              << " work_error=" << b.workError << '\n';
    auto row = [](char name, double star, double field, double surface, double source,
                   double outer, double correction, double floor) {
        std::cout << name << " star_change=" << star << " field_change=" << field
                  << " surface=" << surface << " escaped=" << outer << " removed=" << correction
                  << " initial_floor=" << floor << " residual=" << field + outer + correction - source
                  << '\n';
    };
    row('E', d.change.energy, de, b.surface.energy, source.energy, b.escaped.energy,
        b.removed.energy, d.initialFloor.energy);
    row('J', d.change.angular, dj, b.surface.angular, source.angular, b.escaped.angular,
        b.removed.angular, d.initialFloor.angular);
    auto account = [&](char name, double Exchange::*q, double change) {
        double const raw = change + b.escaped.*q + b.removed.*q - source.*q;
        double const numerical = change + b.outgoing.*q + b.removed.*q - source.*q;
        double const defect = raw + b.reaction.*q - balance.conductor.*q - balance.penalty.*q
            - balance.poles.*q - balance.time.*q;
        std::cout << "balance " << name << " conductor=" << balance.conductor.*q
                  << " reaction=" << b.reaction.*q << " traction=" << b.surface.*q - b.reaction.*q
                  << " outgoing=" << b.outgoing.*q << " numerical_residual=" << numerical
                  << " penalty=" << balance.penalty.*q << " poles=" << balance.poles.*q
                  << " time_defect=" << balance.time.*q << " unexplained=" << defect << '\n';
    };
    account('K', &Exchange::energy, de);
    account('J', &Exchange::angular, dj);
    std::cout << "thermal_excess=" << d.thermalExcess - before.thermalExcess
              << " winding=" << d.windingEnergy << " parallel=" << b.local.parallel
              << " dominance=" << b.local.dominance << " null_field=" << b.local.nullField
              << " normal_jump=" << d.maxNormalJump << " electric_jump=" << d.maxTangentialJump
              << " flux_defect=" << d.maxFluxDefect << " divB=" << d.field.maxDivB
              << " EB=" << d.field.maxEB << " drift2=" << d.field.maxDrift2 << '\n';
    return 0;
} catch (std::exception const &ex) {
    std::cerr << ex.what() << '\n';
    return 1;
}
