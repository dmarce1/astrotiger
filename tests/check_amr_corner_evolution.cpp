// Read the pilot files in canonical patch order without a running HPX job.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <numbers>
#include <stdexcept>
#include <string>

#include "amr_corner_mesh.hpp"
#include "amr_partition.hpp"

namespace {

using namespace amr::corner;

void check(bool ok, char const* message) {
    if (!ok) throw std::runtime_error(message);
}

bool identical(double a, double b) {
    return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

void compare(Mesh const& a, History const& h, Mesh const& b, History const& g) {
    check(a.layout.size() == b.layout.size(), "different patch count");
    for (std::size_t p = 0; p < a.layout.size(); ++p) {
        check(a.layout[p].level == b.layout[p].level && a.layout[p].box == b.layout[p].box,
            "different quadrant geometry");
        for (std::size_t i = 0; i < a.cells[p].size(); ++i)
            check(std::ranges::equal(a.cells[p][i], b.cells[p][i], identical), "different FV means");
    }
    // Same-level migration is partition dependent. Its carryover is tested separately.
    check(h.cycle == g.cycle && identical(h.time, g.time) && h.samples == g.samples &&
        h.tauUses == g.tauUses && h.updates == g.updates && h.retries == g.retries &&
        h.regrids == g.regrids && h.refined == g.refined && h.coarsened == g.coarsened &&
        std::ranges::equal(h.initial, g.initial, identical) &&
        std::ranges::equal(h.wall, g.wall, identical) && std::ranges::equal(h.inlet, g.inlet, identical),
        "different accepted-step history");
}

// Reconstruct the two-owner cut through a live checkpoint. Stage traffic
// alone could otherwise be entirely between patches of the same level.
int remoteSubfaces(Mesh const& mesh) {
    auto const owner = amr::distributed::partition(mesh.layout, getOptions().amr.levels, 2, false);
    int count = 0;
    for (auto const& [a, b, axis, half] : mesh.plan.interfaces)
        if (owner[a.patch] != owner[b.patch] &&
            mesh.layout[a.patch].level != mesh.layout[b.patch].level) ++count;
    return count;
}

void budgets(Mesh const& mesh, History const& h, int order) {
    auto const total = totals(mesh);
    auto const expected = totals(initial(mesh.width));
    check(std::ranges::equal(h.initial, expected, identical), "wrong initial quadrature");
    double residual = 0;
    for (int f = 0; f < 4; ++f)
        residual = std::max(residual, std::abs(total[f] - h.initial[f] - h.wall[f] + h.inlet[f]));
    check(residual < 5e-12 && h.wall[0] > 0 && h.wall[1] > 0 &&
        h.wall[2] == 0 && h.wall[3] == 0, "conservation or wall failure");

    // On either outer edge rho = 1 + t/r. Integrating over both edges gives
    // mass rate 2 asinh(1) + pi t/2 and each momentum rate pi/4 + ln(2)/2 + p + t.
    // Euler samples the left end of each step. Eliminate its sum(t_n dt)
    // with the mass integral and bound its deficit using the CFL limit.
    using std::numbers::pi;
    double const t = h.time, p = problems::kNohPressure;
    double const advection = 2 * std::asinh(1.) * t;
    double const moment = (-h.inlet[2] - advection) * (2 / pi);
    double const deficit = 0.5 * t * t - moment;
    double const momentum = (pi / 4 + std::log(2.) / 2 + p) * t + moment;
    double const enthalpy = 0.5 * h.inlet[2] - 2.5 * p * advection;
    std::printf("conservation=%.3g inlet_time_deficit=%.3g ", residual, deficit);
    check((order == 2 ? std::abs(deficit) < 5e-12 :
            deficit > 0 && deficit <= 0.5 * t * 0.4 / mesh.width) &&
        std::abs(h.inlet[0] - momentum) < 5e-12 && std::abs(h.inlet[1] - momentum) < 5e-12 &&
        std::abs(h.inlet[3] - enthalpy) < 5e-12, "incorrect time-dependent inflow");
}

void shock(Mesh const& mesh, History const& h) {
    double const radius = h.time / 3;
    double area = 0, weight = 0, rho = 0, speed = 0, pressure = 0, error = 0;
    int cells = 0, coarse = 0, fine = 0;
    for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
        auto const& [l, box] = mesh.layout[p];
        auto const& d = mesh.domains[l];
        double const dv = d.dx * d.dx;
        coarse += l == 0;
        fine += l == getOptions().amr.levels;
        for (int i = 0; i < box.volume(); ++i) {
            auto const x = mesh.point({int(p), i});
            double const r = std::hypot(d.x(x[0]), d.y(x[1]));
            auto const& u = mesh.cells[p][i];
            check(u.sanityCheck() && u.getPressure() > 0, "invalid corner state");
            auto const exact = problems::literature_hydro::profile<State>(d, x[0], x[1], h.time);
            error += dv * std::abs(u[2] - exact[2]);
            // Halfway between the limiting densities 16 and 4 at the front.
            if (u[2] > 10) area += dv;
            if (r > 0.25 * radius && r < 0.65 * radius) {
                weight += dv;
                rho += dv * u[2];
                speed += dv * std::hypot(u[0], u[1]) / u[2];
                pressure += dv * u.getPressure();
            }
            ++cells;
        }
    }
    check(coarse && fine && weight > 0, "missing mixed levels or interior");
    rho /= weight;
    speed /= weight;
    pressure /= weight;
    double const front = std::sqrt(4 * area / std::numbers::pi);
    std::printf("cycles=%d cells=%d radius=%.8g exact=%.8g rho_L1=%.8g plateau=(%.8g,%.8g,%.8g) "
        "regrids=%llu refined=%llu coarsened=%llu migrated=%llu\n", h.cycle, cells, front, radius,
        error, rho, speed, pressure, (unsigned long long)h.regrids, (unsigned long long)h.refined,
        (unsigned long long)h.coarsened, (unsigned long long)h.migrated);
    check(std::abs(front - radius) < 3 * mesh.domains.back().dx && error < 0.22,
        "incorrect corner shock");
    check(std::abs(rho - 16) < 3 && speed < 0.12 && std::abs(pressure - 16. / 3) < 1.,
        "incorrect postshock plateau");
}

}    // namespace

int main(int argc, char** argv) {
    try {
        check(argc == 10 || argc == 11, "expected order layout width levels cycle serial full saved resumed...");
        int const order = std::stoi(argv[1]), width = std::stoi(argv[3]), cycle = std::stoi(argv[5]);
        auto& a = globalOptions.amr;
        a.layout = argv[2];
        a.levels = std::stoi(argv[4]);
        a.subcycle = false;
        auto const read = [&](char const* file, History& h) {
            return readCheckpoint(width, order, file, 0.6, h);
        };
        History serial, full, saved;
        auto const reference = read(argv[6], serial);
        {
            auto const two = read(argv[7], full);
            compare(reference, serial, two, full);
        }
        check(full.time == 0.6 && full.updates && full.samples == order * full.updates &&
            full.refined && full.coarsened && !serial.migrated && full.migrated,
            "missing evolution, adaptation or migration");
        budgets(reference, full, order);
        shock(reference, full);
        int const remote = remoteSubfaces(read(argv[8], saved));
        check(saved.cycle == cycle && cycle % a.regridInterval && saved.time > 0 &&
            saved.time < full.time && saved.regrids && saved.regrids < full.regrids &&
            saved.migrated && saved.migrated <= full.migrated && remote,
            "checkpoint did not exercise adaptation, migration and remote subfaces");
        for (int i = 9; i < argc; ++i) {
            History resumed;
            auto const restored = read(argv[i], resumed);
            compare(reference, serial, restored, resumed);
            check(i == 9 ? resumed.migrated == saved.migrated : resumed.migrated >= saved.migrated,
                "lost migration history");
        }
        std::printf("PASS order=%d layout=%s bitwise=%d cycle=%d t=%.17g migrated=%llu remote_cf=%d\n",
            order, argv[2], argc - 8, cycle, saved.time, (unsigned long long)saved.migrated, remote);
        return 0;
    } catch (std::exception const& e) {
        std::fprintf(stderr, "%s\n", e.what());
        return 1;
    }
}
