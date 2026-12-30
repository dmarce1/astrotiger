#include <algorithm>
#include <array>
#include <charconv>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>

#include "front.hpp"

namespace {

using namespace detonation;

void require(bool condition, char const *message) {
    if (!condition)
        throw std::runtime_error(message);
}

template <typename T>
T number(std::string_view text) {
    T value;
    auto const end = text.data() + text.size();
    auto const [ptr, error] = std::from_chars(text.data(), end, value);
    if (ptr != end || error != std::errc{})
        throw std::invalid_argument("Invalid numeric input");
    return value;
}

void checks() {
    std::array<Probe, 4> synthetic{};
    for (int i = 0; i < 4; ++i)
        synthetic[i] = {double(i), 4. + 2 * i, 4.e17 * i, 0.1, 2.e17, 0., true, {}};
    auto const front = assess(synthetic, true, 1, 1, 1);
    require(front.sustained && front.speed == 2 && front.q == 2.e17, "Propagation metric");
    synthetic.back().ash[isotope(8, 16)] = 0.4;
    require(!assess(synthetic, true, 1, 1, 1).sustained, "Oxygen criterion");
    synthetic.back().lag = 1;
    require(!assess(synthetic, false, 1, 1, 1).sustained, "Separated reaction zone");
    Policy const policy{};
    require(policy.hot(4.e8, 0.98, 0.02) && !policy.hot(4.e8, 0, 0.5) &&
        policy.hot(2.e9, 0, 0.5) && !policy.hot(2.e9, 0, 0), "Fuel tagging");
    require(shock(1, 2, 1, 0) && shock(2, 1, 1, 0) && !shock(1, 2, 0, 1) &&
        !shock(2, 1, 0, 0) && !shock(1, 1.1, 1, 0), "Shock identification");
    std::array<double, 2> x{2., 0.}, scratch;
    int calls = 0;
    auto solve = [&](double dt, auto values) {
        require(values[0] == 2 && values[1] == 0, "Trial leaked into retry");
        ++calls;
        values[0] -= dt;
        values[1] += dt;
        return 4 * dt;
    };
    auto const blocked = burn(1, 0.25, policy.fraction, true, 2, 4, x, scratch, solve);
    require(!calls && !blocked.elapsed && !blocked.heat && !x[1], "Shock burning");
    auto const hot = burn(1, 0.25, policy.fraction, false, 2, 4, x, scratch, solve);
    require(calls > 1 && hot.heat > 0 && hot.heat <= 0.1 && hot.heat == 4 * x[1] &&
        x[0] + x[1] == 2, "Heat and composition limit");
    x = {2, 0};
    auto const slow = burn(0.001, 0.25, policy.fraction, false, 2, 4, x, scratch, solve);
    require(slow.elapsed == 0.001 && slow.heat == 0.004, "Unrestricted burn");
    x = {2, 0};
    auto const conversion = burn(1, 0.25, policy.fraction, false, 2, 1.e6, x, scratch, solve);
    require(x[1] <= 0.05 && x[1] == conversion.elapsed, "Mass conversion limit");
    for (auto const fuel : {Fuel::carbonOxygen, Fuel::helium, Fuel::polluted}) {
        Problem p{fuel, Start::gradient, fuel == Fuel::carbonOxygen ? 1.e5 : 7.e6, 8};
        p.adaptive = true;
        Planar run(p);
        for (int i = 0; i < 4; ++i)
            run.step();
        auto const e = run.errors();
        require(run.splits && run.nuclearHeat() > 0 && std::abs(e.mass) < 1.e-12 &&
            std::abs(e.marker) < 1.e-12 && std::abs(e.energy) < 1.e-12, "Reactive AMR balance");
    }
}

// Interpolate the outermost P=2 P0 crossing. A compressive shock must
// independently be present near this location to qualify a passage.
double position(Planar const &run) {
    auto const cells = run.profile();
    double const p = 2 * run.ambient.pressure;
    for (std::size_t i = cells.size() - 1; i > 0; --i) {
        auto const &a = cells[i - 1];
        auto const &b = cells[i];
        if (a.gas.pressure > p && b.gas.pressure <= p)
            return run.spacing() * std::lerp(a.center(), b.center(),
                (a.gas.pressure - p) / (a.gas.pressure - b.gas.pressure));
    }
    return 0;
}

Probe measure(Problem const &p, Planar const &run, double front) {
    Probe s{run.time, front, run.nuclearHeat(), front, 0., 0., false, {}};
    double mass = 0;
    auto const he = isotope(2, 4), c = isotope(6, 12), o = isotope(8, 16);
    for (auto const &a : run.profile()) {
        double const behind = front - a.center() * run.spacing();
        if (a.veto && std::abs(behind) < 4 * run.spacing())
            s.compressed = true;
        if (behind < 0 || behind > 1.5 * p.radius)
            continue;
        if (a.original < 0.01 && a.released > 1.e17 &&
            (p.carbon() ? a.x[c] < 0.25 : a.x[he] < 0.75))
            s.lag = std::min(s.lag, behind);
        if (behind < 0.5 * p.radius)
            continue;
        double const m = a.rho() * a.width;
        mass += m;
        s.specific += m * a.released;
        s.original += m * a.original;
        for (std::size_t j = 0; j < a.x.size(); ++j)
            s.ash[j] += m * a.x[j];
    }
    require(mass > 0, "Empty post-shock sample");
    for (double &value : s.ash)
        value /= mass;
    s.specific /= mass;
    s.original /= mass;
    std::cout << "probe x=" << s.front << " t=" << s.time << " heat=" << s.heat
              << " shock=" << s.compressed
              << " lag_R=" << s.lag / p.radius << " seed=" << s.original
              << " q=" << s.specific << " Abar=" << plasma(s.ash).abar
              << " He=" << s.ash[he] << " C=" << s.ash[c] << " O=" << s.ash[o]
              << " Si=" << s.ash[isotope(14,28)] << " Ni=" << s.ash[isotope(28,56)] << std::endl;
    return s;
}

// With no mass flux through the wall, the enclosed column labels a
// material surface. Integrate the partial cell at the pressure crossing
// too, since on a finite mesh even the leading edge can be compressed.
struct Marker {
    double front = 0, time = 0, column = 0, fuel = 0, heat = 0;
};

Marker mark(Planar const &sim, double front, std::size_t slot) {
    double column = 0;
    for (auto const &a : sim.profile()) {
        double const end = (a.index + a.width) * sim.spacing();
        column += a.rho() * (std::min(front, end) - a.index * sim.spacing());
        if (front <= end)
            return {front, sim.time, column, a.x[slot], a.released};
    }
    throw std::runtime_error("Pressure crossing outside the mesh");
}

void parcel(Planar const &sim, Problem const &p, Marker const &start, double front) {
    double column = start.column;
    auto const cells = sim.profile();
    for (std::size_t j = 0; j < cells.size(); ++j) {
        auto const &a = cells[j];
        double const mass = a.rho() * a.width * sim.spacing();
        if (column <= mass) {
            double const lag = front - (a.index * sim.spacing() + column / a.rho());
            auto const slot = p.carbon() ? isotope(6, 12) : isotope(2, 4);
            double const age = sim.time - start.time;
            auto const &left = cells[j ? j - 1 : j];
            auto const &right = cells[std::min(j + 1, cells.size() - 1)];
            std::cout << "parcel age=" << age << " x_cm=" << lag
                      << " D_local=" << (front - start.front) / age
                      << " offset_dx=" << (start.column / p.density() - start.front) / sim.spacing()
                      << " X0=" << start.fuel << " q0=" << start.heat << " X=" << a.x[slot]
                      << " q=" << a.released << " X_left=" << left.x[slot]
                      << " X_right=" << right.x[slot] << " veto=" << a.veto
                      << " seed=" << a.original << '\n';
            return;
        }
        column -= mass;
    }
    throw std::runtime_error("Missing shocked parcel");
}

void run(Problem const &p, bool coast) {
    Planar sim(p);
    std::array<Probe, 4> passage{};
    std::size_t n = 0;
    Marker marker;
    bool const track = p.start == Start::slab && p.reactions && !coast;
    double const stop = p.extent * p.radius / sim.ambient.sound;
    double furthest = 0;
    while (n < passage.size() && sim.time < stop) {
        // The coast control and live front have exactly the same history
        // through the first probe, including seed burning and compression.
        sim.step(!coast || n == 0);
        double const front = position(sim);
        furthest = std::max(furthest, front);
        if (track && !marker.front && front >= (p.extent - 2.5) * p.radius)
            marker = mark(sim, front, p.carbon() ? isotope(6, 12) : isotope(2, 4));
        if (front >= (p.extent - 8 + 2 * n) * p.radius)
            passage[n++] = measure(p, sim, front);
    }
    auto const err = sim.errors();
    double const balance = std::max({std::abs(err.mass), std::abs(err.momentum),
        std::abs(err.energy), std::abs(err.marker), std::abs(err.heat)});
    require(balance < 1.e-9, "Lost mass, momentum, energy, marker or heat");
    auto const [sustained, speed, lo, hi, q] = assess(std::span(passage).first(n),
        p.carbon(), p.radius, p.density(), sim.ambient.sound);
    if (n == passage.size() && track && marker.time < sim.time)
        parcel(sim, p, marker, passage.back().front);
    std::cout << "result sustained=" << sustained << " probes=" << n
              << " sound=" << sim.ambient.sound
              << " reach_R=" << furthest / p.radius << " steps=" << sim.steps
              << " D=" << speed << " Dmin=" << lo << " Dmax=" << hi << " q=" << q
              << " heat=" << sim.nuclearHeat() << " mass_err=" << err.mass
              << " momentum_err=" << err.momentum << " energy_err=" << err.energy
              << " heat_err=" << err.heat << " seed_err=" << err.marker
              << " splits=" << sim.splits << " joins=" << sim.joins
              << " shock_veto=" << sim.suppressed << " limited=" << sim.limited
              << " min_ratio=" << sim.minRatio << std::endl;
}

}    // namespace

int main(int argc, char **argv) try {
    using namespace std::literals;
    if (argc == 2 && argv[1] == "check"sv) {
        checks();
        return 0;
    }
    require(argc >= 9 && argc <= 11, "planar co|he|mix gradient|slab R_cm zones CFL fraction "
        "amr|uniform|edge6|edge8 live|inert|coast [mask|unmask [extent_R]]");
    require(argv[1] == "co"sv || argv[1] == "he"sv || argv[1] == "mix"sv, "Unknown fuel");
    require(argv[2] == "gradient"sv || argv[2] == "slab"sv, "Unknown start");
    require(argv[7] == "amr"sv || argv[7] == "uniform"sv ||
        argv[7] == "edge6"sv || argv[7] == "edge8"sv, "Unknown mesh");
    require(argv[8] == "live"sv || argv[8] == "inert"sv || argv[8] == "coast"sv, "Unknown burn mode");
    require(argc < 10 || argv[9] == "mask"sv || argv[9] == "unmask"sv, "Unknown shock mask");
    require(argc < 11 || argv[8] != "coast"sv, "Coast requires the original probe window");
    Problem const p{argv[1] == "co"sv ? Fuel::carbonOxygen :
        (argv[1] == "he"sv ? Fuel::helium : Fuel::polluted),
        argv[2] == "slab"sv ? Start::slab : Start::gradient,
        number<double>(argv[3]), number<int>(argv[4]), number<double>(argv[5]),
        {number<double>(argv[6])}, argv[7] == "amr"sv, argv[8] != "inert"sv,
        argc < 10 || argv[9] == "mask"sv, argv[7] == "edge6"sv ? 6 : argv[7] == "edge8"sv ? 8 : 0,
        argc == 11 ? number<int>(argv[10]) : 12};
    p.validate();
    std::cout << std::setprecision(12) << "case network=" << nuclear::name
              << " fuel=" << argv[1] << " start=" << argv[2] << " rho=" << p.density()
              << " T0=" << p.ambient() << " Tmax=" << p.temperature(0) << " R=" << p.radius
              << " dx=" << p.radius / p.zones << " CFL=" << p.cfl << " f=" << p.policy.fraction
              << " mesh=" << argv[7] << " burn=" << argv[8] << " mask=" << p.mask
              << " extent=" << p.extent << std::endl;
    run(p, argv[8] == "coast"sv);
    return 0;
} catch (std::exception const &error) {
    std::cerr << error.what() << '\n';
    return EXIT_FAILURE;
}
