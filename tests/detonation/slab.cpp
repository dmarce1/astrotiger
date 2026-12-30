// A periodic 3D box contains two symmetric fronts. Its transverse dimensions
// must also span the unit interval for the production AMR exchange plan.
#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <vector>

#include <helmholtz/eos.hpp>
#include <hpx/hpx_init.hpp>

#include "amr_hydro.hpp"
#include "detonation_amr.hpp"
#include "nuclear_hydro.hpp"
#include "options.hpp"
#include "planar_detonation.hpp"

namespace {

using Mesh = amr::HydroImpl<amr::Hydro::RK, 3, HelmholtzState>;
constexpr double velocity = 1.e8;
constexpr double density = 1.e6;
constexpr double pulse = 0.02;

struct Snapshot {
    double front = 0, depleted = 0, consumed = 0;
    int masked = 0;
};

// All transverse planes are initially constant. Use area means of pressure
// and fuel density, never summing a fine cell and its parent. Coordinates
// are relative to the periodic seam. Report only the right-moving wave.
Snapshot measure(Mesh const &mesh, detonation::Problem const &problem, double length,
    double p0, int zoom, bool mask = false) {
    struct Plane {
        double pressure = 0, mass = 0, fuel = 0;
        int width = 0;
    };
    int const n = 2 * mesh.baseWidth();
    std::vector<Plane> plane(n / 2);
    auto const k = problem.carbon() ? detonation::isotope(6, 12) : detonation::isotope(2, 4);
    auto const slot = getOptions().burn.slot[k];
    Snapshot result;
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const &[level, box] = mesh.region(p);
        int const w = level ? 1 : 2;
        double const h = double(w) / n;
        auto const &u = mesh.state(p);
        auto const x = mesh.species(p);
        for (int i = 0; i < box.volume(); ++i) {
            int const j = w * (box.lowerBound(0) + int(i / box.strides()[0]) % box.span(0));
            double const partial = x[slot * box.volume() + i];
            double const rho = u[3][0][i];
            result.consumed += h * h * h * (rho * getOptions().burn.initial[slot] - partial);
            if (j >= n / 2)
                continue;
            double internal = u[4][0][i];
            for (int d = 0; d < 3; ++d)
                internal -= 0.5 * u[d][0][i] * (u[d][0][i] / rho);
            auto const thermal = stellar_eos::fromEnergy(rho, internal / rho,
                getOptions().hydro.composition.plasma(x, i));
            auto &a = plane[j];
            a.pressure += h * h * thermal.pressure;
            a.mass += h * h * rho;
            a.fuel += h * h * partial;
            a.width = w;
        }
    }
    result.consumed *= 0.5 * length * density;
    double const dx = length / n;
    for (int j = 0; j < n / 2;) {
        auto const &a = plane[j];
        if (!a.width || !(a.mass > 0 && a.pressure > 0))
            throw std::runtime_error("Invalid slab plane");
        double const center = j + 0.5 * a.width;
        if (center > zoom && a.fuel / a.mass < (problem.carbon() ? .25 : .75))
            result.depleted = center * dx;
        j += a.width;
        if (j < n / 2 && a.pressure > 2 * p0 && plane[j].pressure <= 2 * p0) {
            auto const &b = plane[j];
            result.front = dx * std::lerp(center, j + 0.5 * b.width,
                (a.pressure - 2 * p0) / (a.pressure - b.pressure));
        }
    }
    if (mask && mesh.reacting())
        for (auto const &patch : detonation::crossingRates(mesh))
            result.masked += std::ranges::count(patch, 0.);
    return result;
}

void trial(bool carbon, std::string_view source, bool uniform, int zoom, double duration) {
    bool const live = source != "inert";
    using namespace detonation;
    Problem const p{carbon ? Fuel::carbonOxygen : Fuel::helium, Start::slab,
        carbon ? 2.e5 : 2.e7, 8};
    double const length = 8 * p.radius;
    globalOptions = {};
    auto &h = globalOptions.hydro;
    h.eos = "helmholtz";
    h.densityUnit = density;
    h.velocityUnit = velocity;
    auto &b = globalOptions.burn;
    b.timeUnit = length / velocity;
    b.hydro = true;
    b.fuel = carbon ? "{{0.5,C-12},{0.5,O-16}}" : "He-4";
    nuclear::prepareHydro(globalOptions);
    auto const mix = plasma(p.mixture());
    helmholtz::Eos const eos;
    auto const state = [&](double temperature) {
        auto const gas = eos.evaluate({temperature, p.density(), mix.abar, mix.zbar});
        double const rho = p.density() / density;
        return Mesh::State{{0., 0., 0., rho, rho * gas.total.energy.value / (velocity * velocity)}};
    };
    auto const hot = state(p.temperature(0)), cold = state(p.ambient());
    double const p0 = eos.evaluate({p.ambient(), p.density(), mix.abar, mix.zbar})
        .total.pressure.value / (density * velocity * velocity);
    int const n = 4 * zoom, m = 2 * n;
    Mesh mesh(n, 1);
    if (uniform)
        mesh.reset({{1, {{0, 0, 0}, {m, m, m}}}});
    else
        mesh.reset({{1, {{0, 0, 0}, {2 * zoom, m, m}}},
            {0, {{zoom, 0, 0}, {3 * zoom, n, n}}},
            {1, {{6 * zoom, 0, 0}, {m, m, m}}}});
    mesh.initialize([&](auto const &x) {
        return std::min(x[0], 1 - x[0]) < 0.125 ? hot : cold;
    });
    // Initialize identical isotope fields before disabling the source.
    b.hydro = live;
    if (live)
        mesh.enableDetonation();
    auto const initial = mesh.totals();
    double const unit = p.radius / 1.e9 / b.timeUnit;
    double const stop = duration * unit, cutoff = pulse * unit;
    auto s = measure(mesh, p, length, p0, zoom);
    double const initialFront = s.front;
    double time = 0, heat = 0, atEdge = 0, beyond = 0;
    int steps = 0, fine = 0;
    do {
        // End the first segment at the same physical time on both meshes.
        // A coasting control passively transports the resulting abundances.
        if (source == "coast" && time >= cutoff)
            b.hydro = false;
        double const end = time < cutoff ? std::min(stop, cutoff) : stop;
        double const dt = mesh.advance(time, end, amr::TimeStepping::subcycle);
        if (!(time + dt > time) || ++steps > 10000)
            throw std::runtime_error("Slab timestep stalled");
        auto const previous = s;
        s = measure(mesh, p, length, p0, zoom, time + dt >= stop);
        if (!b.hydro && std::abs(s.consumed - previous.consumed) > p.density() * length * 1.e-10)
            throw std::runtime_error("Fuel changed with reactions disabled");
        // Interpolate only bracketed crossings. A missing outer pressure
        // crossing (zero) is not a return to the origin.
        auto transit = [&](double target, double &at) {
            if (!at && previous.front > 0 && previous.front < target && s.front >= target)
                at = time + dt * (target - previous.front) / (s.front - previous.front);
        };
        transit(2 * p.radius, atEdge);
        transit(2.5 * p.radius, beyond);
        time += dt;
        fine += mesh.lastFineSteps();
        if (b.hydro)
            heat += mesh.lastNuclearHeat();
    } while (time < stop);
    auto const final = mesh.totals();
    double const speed = atEdge && beyond > atEdge ? 0.5 * p.radius / ((beyond - atEdge) * b.timeUnit) : 0;
    double const error = (final[4] - initial[4] - heat) / initial[4];
    if (!(std::abs(error) < 1.e-9 && std::abs(final[3] / initial[3] - 1) < 1.e-10 &&
            (live ? heat > 0 && s.consumed > 0 : std::abs(s.consumed) < p.density() * length * 1.e-10)
            && (uniform || fine >= 2 * steps)))
        throw std::runtime_error("Unexpected slab budget or subcycle count");
    std::cout << std::setprecision(12) << "slab fuel=" << (carbon ? "co" : "he")
              << " source=" << source << " uniform=" << uniform << " cells=" << mesh.cells()
              << " dx=" << length / m << " t=" << time * b.timeUnit << " steps=" << steps
              << " fine=" << fine << " initial_R=" << initialFront / p.radius
              << " front_R=" << s.front / p.radius << " t2=" << atEdge * b.timeUnit
              << " t2_5=" << beyond * b.timeUnit << " D=" << speed
              << " depleted_R=" << s.depleted / p.radius << " masked=" << s.masked
              << " consumed=" << s.consumed << " energy_err=" << error
              << " heat=" << 0.5 * heat * density * velocity * velocity * length << std::endl;
}

}    // namespace

int main(int argc, char **argv) try {
    int zoom = 1;
    double duration = pulse;
    std::string_view const fuel = argc >= 4 ? argv[3] : "both";
    std::string_view const mode = argc >= 5 ? argv[4] : "both";
    std::string_view const layout = argc == 6 ? argv[5] : "both";
    if (argc >= 3 && argc <= 6) {
        auto const parse = [](std::string_view s, auto &value) {
            auto const end = s.data() + s.size();
            auto const [ptr, ec] = std::from_chars(s.data(), end, value);
            if (ptr != end || ec != std::errc{})
                throw std::invalid_argument("Invalid slab parameter");
        };
        parse(argv[1], zoom);
        parse(argv[2], duration);
    }
    if ((argc != 1 && (argc < 3 || argc > 6)) ||
        (fuel != "he" && fuel != "co" && fuel != "both") ||
        (mode != "both" && mode != "inert" && mode != "live" && mode != "coast") ||
        (layout != "both" && layout != "mixed" && layout != "uniform") ||
        (mode == "coast" && duration <= pulse) || zoom < 1 || zoom > 4 || !(duration > 0 && duration <= 2))
        throw std::invalid_argument(
            "detonation_slab [cells_per_R=1..4 stop_in_R_over_1e9 [he|co|both [inert|live|coast|both "
            "[mixed|uniform|both]]]]");
    char name[] = "detonation_slab", mask[] = "--hpx:use-process-mask";
    char *args[] = {name, mask, nullptr};
    hpx::init_params params;
    params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
    return hpx::init([=](int, char **) {
        for (bool carbon : {false, true}) {
            if (fuel != "both" && (fuel == "co") != carbon)
                continue;
            for (std::string_view source : {"inert", "live", "coast"}) {
                if (mode == "both" ? source == "coast" : mode != source)
                    continue;
                for (bool uniform : {false, true})
                    if (layout == "both" || uniform == (layout == "uniform"))
                        trial(carbon, source, uniform, zoom, duration);
            }
        }
        return hpx::local::finalize();
    }, 2, args, params);
} catch (std::exception const &error) {
    std::cerr << error.what() << '\n';
    return EXIT_FAILURE;
}
