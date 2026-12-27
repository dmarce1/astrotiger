// Compare actual pilot snapshots outside HPX, including all five FV means.
// Only the cumulative same-level migration count depends on partitioning.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <stdexcept>
#include <string>

#include "amr_noh_mesh.hpp"

namespace {

using namespace amr::noh;
namespace hydro = problems::literature_hydro;

void check(bool ok, char const* reason) {
    if (!ok) throw std::runtime_error(reason);
}

bool identical(double a, double b) {
    return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

void compare(Mesh const& a, History const& h, Mesh const& b, History const& g) {
    check(a.layout.size() == b.layout.size(), "different layout size");
    for (std::size_t p = 0; p < a.layout.size(); ++p) {
        check(a.layout[p].level == b.layout[p].level && a.layout[p].box == b.layout[p].box,
            "different patch geometry");
        for (std::size_t i = 0; i < a.cells[p].size(); ++i)
            check(std::ranges::equal(a.cells[p][i], b.cells[p][i], identical), "different FV bits");
    }
    check(h.cycle == g.cycle && identical(h.time, g.time) && h.samples == g.samples &&
        h.tauUses == g.tauUses && h.updates == g.updates && h.retries == g.retries &&
        h.regrids == g.regrids && h.refined == g.refined && h.coarsened == g.coarsened &&
        std::ranges::equal(h.wall, g.wall, identical) && std::ranges::equal(h.inlet, g.inlet, identical),
        "different accepted-step history");
}

void physics(Mesh const& mesh, History const& h) {
    auto const before = hydro::nohWallInflow<State>();
    auto const after = hydro::nohWallPost<State>();
    auto const inlet = before.flux(0);
    auto const total = totals(mesh);
    double residual = 0;
    for (int k = 0; k < 4; ++k) {
        residual = std::max(residual, std::abs(total[k] - before[k] - h.wall[k] + h.inlet[k]));
        check(std::abs(h.inlet[k] - h.time * inlet[k]) < 5e-12, "inlet changed");
    }
    check(residual < 5e-12, "conservation failure");
    double const shock = h.time * hydro::nohWallSpeed();
    double const dxMin = 1.0 / (mesh.width * amr::refinementPower(getOptions().amr.levels));
    double front = 0, error = 0, length = 0;
    double rho = 0, velocity = 0, pressure = 0;
    int cells = 0, minLevel = getOptions().amr.levels, maxLevel = 0;
    for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
        auto const& [level, box] = mesh.layout[p];
        minLevel = std::min(level, minLevel);
        maxLevel = std::max(level, maxLevel);
        double const dx = 1.0 / (mesh.width * amr::refinementPower(level));
        for (int i = 0; i < box.volume(); ++i) {
            auto const& u = mesh.cells[p][i];
            double const x = (box.lowerBound(0) + i) * dx;
            double const f = std::clamp((shock - x) / dx, 0., 1.);
            error += dx * std::abs(u[2] - (f * after[2] + (1 - f) * before[2]));
            check(u.sanityCheck() && u.getPressure() > 0 && u[1] == 0, "invalid planar state");
            if (u[2] > 0.5 * (after[2] + before[2])) front = std::max(front, x + dx);
            if (x >= 0.05 && x + dx <= 0.14) {
                length += dx;
                rho += dx * u[2];
                velocity += dx * u[0] / u[2];
                pressure += dx * u.getPressure();
            }
            ++cells;
        }
    }
    check(length > 0 && minLevel == 0 && maxLevel == getOptions().amr.levels, "missing mixed mesh");
    rho /= length;
    velocity /= length;
    pressure /= length;
    std::printf("cycles=%d cells=%d time=%.17g shock=%.9g reference=%.9g rho_L1=%.9g "
        "plateau=(%.9g,%.9g,%.9g) conservation=%.3g regrids=%llu refined=%llu coarsened=%llu "
        "migrated=%llu\n", h.cycle, cells, h.time, front, shock, error, rho, velocity, pressure,
        residual, (unsigned long long)h.regrids, (unsigned long long)h.refined,
        (unsigned long long)h.coarsened, (unsigned long long)h.migrated);
    check(std::abs(front - shock) <= 3 * dxMin && error < 0.05, "incorrect shock");
    check(std::abs(rho - after[2]) < 0.25 && std::abs(velocity) < 0.05 &&
        std::abs(pressure - after.getPressure()) < 0.06, "incorrect post-shock plateau");
}

}    // namespace

int main(int argc, char** argv) {
    try {
        check(argc >= 7, "expected order layout serial distributed checkpoint resumed...");
        int const order = std::stoi(argv[1]);
        auto& a = globalOptions.amr;
        a.layout = argv[2];
        a.levels = 2;
        a.subcycle = false;
        auto const read = [&](char const* file, History& h) {
            return readCheckpoint(64, order, file, 0.6, h);
        };
        History serial, full, saved;
        auto const reference = read(argv[3], serial);
        auto const distributed = read(argv[4], full);
        compare(reference, serial, distributed, full);
        check(full.time == 0.6 && full.samples && full.updates && full.refined && full.coarsened &&
            serial.migrated == 0 && full.migrated > 0, "missing adaptation or ownership transfer");
        physics(distributed, full);
        read(argv[5], saved);
        check(saved.cycle == 205 && saved.time > 0 && saved.time < full.time &&
            saved.regrids > 0 && saved.regrids < full.regrids, "checkpoint did not split adaptation");
        for (int i = 6; i < argc; ++i) {
            History resumed;
            auto const restored = read(argv[i], resumed);
            compare(reference, serial, restored, resumed);
            // The first resume has one owner and cannot add any migrations.
            check(i == 6 ? resumed.migrated == saved.migrated : resumed.migrated >= saved.migrated,
                "lost migration history");
        }
        std::printf("PASS order=%d layout=%s bitwise matches=%d checkpoint_time=%.17g\n",
            order, argv[2], argc - 5, saved.time);
        return 0;
    } catch (std::exception const& e) {
        std::fprintf(stderr, "%s\n", e.what());
        return 1;
    }
}
