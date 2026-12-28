// Validate the accepted FV state independently of the driver's diagnostics.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>

#include <H5Cpp.h>

#include "amr_noh_fv.hpp"

namespace {

using namespace amr::noh;

void require(bool valid, char const* reason) {
    if (!valid) throw std::runtime_error(reason);
}

bool same(double a, double b) {
    return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

void compare(AirMesh const& base, History const& a, AirMesh const& other, History const& b) {
    require(a.cycle == b.cycle && same(a.time, b.time) && a.samples == b.samples &&
        a.updates == b.updates && a.retries == b.retries && a.tauUses == b.tauUses &&
        a.regrids == b.regrids && a.refined == b.refined && a.coarsened == b.coarsened &&
        std::ranges::equal(a.wall, b.wall, same) && std::ranges::equal(a.inlet, b.inlet, same),
        "different accepted history");
    require(base.layout.size() == other.layout.size(), "different layout size");
    for (std::size_t p = 0; p < base.layout.size(); ++p) {
        auto const& x = base.layout[p];
        auto const& y = other.layout[p];
        require(x.level == y.level && x.box == y.box, "different leaves");
        for (int i = 0; i < x.box.volume(); ++i)
            require(std::ranges::equal(base.cells[p][i], other.cells[p][i], same), "FV bits differ");
    }
}

// Integrate the two end fluxes independently. The stationary Shu entropy
// state transmits pressure but neither mass nor energy.
double budget(AirMesh const& m, History const& h) {
    Integral start{};
    if (m.problem == Problem::rarefaction) {
        start = {0, 0, 1, 3};
        require(std::abs(h.wall[2] + 0.3) < 1.e-4 && std::abs(h.inlet[2] - 0.3) < 1.e-4 &&
            std::abs(h.wall[3] + 1.02) < 5.e-4 && std::abs(h.inlet[3] - 1.02) < 5.e-4 &&
            std::abs(h.wall[0] - 0.66) < 2.e-4 && std::abs(h.inlet[0] - 0.66) < 2.e-4,
            "incorrect expansion outflows");
    } else if (m.problem == Problem::blasts) {
        start = {0, 0, 1, 275.02};
        require(h.wall[2] == 0 && h.inlet[2] == 0 && h.wall[3] == 0 && h.inlet[3] == 0 &&
            h.wall[0] > h.inlet[0] && h.inlet[0] > 0, "incorrect reflecting walls");
    } else {
        double const u = 4 * std::sqrt(35.) / 9;
        double const rho = 27. / 7, p = 31. / 3, energy = 2.5 * p + 0.5 * rho * u * u;
        start = {rho * u, 0, rho + 9 + (std::cos(20.) - std::cos(25.)) / 25, energy + 22.5};
        require(std::abs(h.wall[2] - h.time * rho * u) < 1.e-11 &&
            std::abs(h.wall[0] - h.time * (rho * u * u + p)) < 1.e-11 &&
            std::abs(h.wall[3] - h.time * (energy + p) * u) < 1.e-10 &&
            std::abs(h.inlet[0] - h.time) < 1.e-12 && h.inlet[2] == 0 && h.inlet[3] == 0,
            "incorrect shock inflow or stationary entropy flux");
    }
    auto const final = totals(m);
    double error = 0;
    for (int k = 0; k < 4; ++k) {
        double const delta = final[k] - start[k] - h.wall[k] + h.inlet[k];
        require(std::abs(delta) < 5.e-12, "incorrect integrated boundary budget");
        error = std::max(error, std::abs(delta));
    }
    return error;
}

void physics(AirMesh const& m, double end, int order) {
    // FLASH User Guide §§35.1.3, 35.1.8. Restrict a uniform second-order
    // reference to each leaf before the L1 comparison for the two problems
    // without analytic final profiles. The expansion uses exact cell means.
    int const fine = 4 * m.width;
    reference::Domain const d(name(m.problem), fine);
    std::optional<reference::Grid<Air>> grid;
    std::optional<reference::Tube<Air>> fan;
    if (m.problem == Problem::rarefaction) {
        fan.emplace(true);
    } else {
        grid.emplace(d);
        double t = 0;
        while (t < end) t += grid->advance(t, end - t, 2);
    }
    int low = 2, high = 0;
    double rho = 0, speed = 0, p = 0, peak = 0, minP = 1.e300;
    double meanRho = 0, meanP = 0;
    for (std::size_t k = 0; k < m.layout.size(); ++k) {
        auto const& [level, box] = m.layout[k];
        low = std::min(low, level);
        high = std::max(high, level);
        int const stride = amr::refinementPower(2 - level);
        reference::Domain const local(name(m.problem), fine / stride);
        for (int i = 0; i < box.volume(); ++i) {
            auto const& u = m.cells[k][i];
            require(u.sanityCheck() && u[1] == 0 && u.getTau() > 0 && u.getPressure() > 0,
                "nonphysical gas");
            int const x = box.lowerBound(0) + i;
            Air ref{};
            if (fan) {
                ref = fan->cell(local, x, end);
            } else {
                for (int j = 0; j < stride; ++j) ref += grid->cells[stride * x + j];
                ref = (1. / stride) * ref;
            }
            double const w = 1. / local.nx;
            rho += w * std::abs(u[2] - ref[2]);
            speed += w * std::abs(u[0] / u[2] - ref[0] / ref[2]);
            p += w * std::abs(u.getPressure() - ref.getPressure());
            meanRho += w * ref[2];
            meanP += w * ref.getPressure();
            peak = std::max(peak, u[2]);
            minP = std::min(minP, u.getPressure());
        }
    }
    require(high == 2 && low < high, "missing mixed leaves");
    std::printf("reference=%s rho_l1=%.10g velocity_l1=%.10g relative_rho=%.10g relative_p=%.10g peak=%.8g min_p=%.8g\n",
        fan ? "exact" : "uniform_fv2", rho, speed, rho / meanRho, p / meanP, peak, minP);
    if (fan) {
        require(rho < (order == 2 ? .005 : .02) && speed < (order == 2 ? .02 : .05) &&
            minP > .001 && minP < .005, "wrong expansion fan");
    } else if (m.problem == Problem::blasts) {
        require(peak > 4 && minP > 10 && rho / meanRho < (order == 2 ? .2 : .4) &&
            p / meanP < .2, "incorrect blast collision");
    } else {
        require(peak > 4 && rho / meanRho < (order == 2 ? .05 : .1) && p / meanP < .06,
            "incorrect shock and entropy wave");
    }
}

}    // namespace

int main(int argc, char** argv) {
    try {
        require(argc == 12 || argc == 13,
            "expected problem order layout nx threshold end split serial distributed checkpoint resumes...");
        std::string_view const key = argv[1];
        Problem const problem = key == "double_rarefaction" ? Problem::rarefaction :
            key == "interacting_blasts" ? Problem::blasts : Problem::shu;
        require(key == name(problem), "wrong tube name");
        int const order = std::stoi(argv[2]), width = std::stoi(argv[4]), split = std::stoi(argv[7]);
        double const end = std::stod(argv[6]);
        auto& a = globalOptions.amr;
        a.layout = argv[3];
        a.threshold = std::stod(argv[5]);
        a.levels = 2;
        auto const read = [&](char const* path, History& h) {
            return readCheckpoint<Air>(width, order, path, end, h, problem);
        };
        History serial, full, saved;
        auto const base = read(argv[8], serial);
        {
            auto const result = read(argv[9], full);
            compare(base, serial, result, full);
        }
        require(full.time == end && full.samples && full.updates && full.refined &&
            full.coarsened && serial.migrated == 0, "missing evolution or adaptation");
        // A symmetric fan on an octree can keep a stationary two-way cut.
        // Require same-level migration for the patch run and for three owners.
        require(full.migrated > 0 || (problem == Problem::rarefaction && a.layout == "octree"),
            "no same-level migration");
        double const residual = budget(base, serial);
        physics(base, end, order);
        read(argv[10], saved);
        require(saved.cycle == split && saved.time > 0 && saved.time < end &&
            saved.regrids > 0 && saved.regrids < full.regrids && saved.migrated <= full.migrated,
            "checkpoint did not split adaptation");
        for (int i = 11; i < argc; ++i) {
            History h;
            auto const result = read(argv[i], h);
            compare(base, serial, result, h);
            require(i == 11 ? h.migrated == saved.migrated : h.migrated > saved.migrated,
                "incorrect migration history");
        }
        std::printf("PASS order=%d layout=%s bitwise=%d checkpoint_time=%.17g conservation=%.4g\n",
            order, argv[3], argc - 10, saved.time, residual);
        return 0;
    } catch (std::exception const& e) {
        std::fprintf(stderr, "%s\n", e.what());
    } catch (H5::Exception const& e) {
        std::fprintf(stderr, "%s\n", e.getDetailMsg().c_str());
    }
    return 1;
}
