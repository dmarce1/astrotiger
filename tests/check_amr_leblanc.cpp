// Compare every accepted field and the partition-independent checkpoint history.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>

#include <H5Cpp.h>

#include "amr_noh_mesh.hpp"

namespace {
using namespace amr::noh;
namespace ref = problems::literature_hydro;
constexpr int width = 240;
constexpr int split = 823;

void check(bool condition, char const* message) {
    if (!condition) throw std::runtime_error(message);
}

bool same(double a, double b) {
    return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

void compare(Mesh const& serial, History const& h, Mesh const& other, History const& g) {
    check(h.cycle == g.cycle && same(h.time, g.time) && h.updates == g.updates &&
        h.samples == g.samples && h.tauUses == g.tauUses && h.retries == g.retries &&
        h.regrids == g.regrids && h.refined == g.refined && h.coarsened == g.coarsened &&
        std::ranges::equal(h.wall, g.wall, same) && std::ranges::equal(h.inlet, g.inlet, same),
        "different accepted history");
    check(serial.layout.size() == other.layout.size(), "different patch counts");
    for (std::size_t p = 0; p < serial.layout.size(); ++p) {
        auto const& a = serial.layout[p];
        auto const& b = other.layout[p];
        check(a.level == b.level && a.box == b.box, "different leaf layout");
        for (int i = 0; i < a.box.volume(); ++i)
            check(std::ranges::equal(serial.cells[p][i], other.cells[p][i], same), "different FV bits");
    }
}

// Perturb a private copy only. This covers a failure after earlier HPX
// scatter batches have already been received by the new owners.
void corrupt(char const* source, char const* destination) {
    std::filesystem::copy_file(source, destination);
    H5::H5File file(destination, H5F_ACC_RDWR);
    auto data = file.openDataSet("cells");
    auto space = data.getSpace();
    hsize_t dims[2];
    check(space.getSimpleExtentNdims() == 2, "wrong rank");
    space.getSimpleExtentDims(dims);
    check(dims[0] > 256 && dims[1] == hsize_t(State::fieldCount()), "checkpoint needs two batches");
    hsize_t const last[] = {dims[0] - 1, 2}, one[] = {1, 1};
    space.selectHyperslab(H5S_SELECT_SET, one, last);
    double const bad = std::numeric_limits<double>::quiet_NaN();
    data.write(&bad, H5::PredType::NATIVE_DOUBLE, H5::DataSpace(2, one), space);
}

double physics(Mesh const& mesh, History const& h, int order) {
    auto const total = totals(mesh);
    Integral const initial{0., 0., 3.006, 0.3000000006};
    double residual = 0;
    for (std::size_t k = 0; k < total.size(); ++k) {
        double const delta = total[k] - initial[k] - h.wall[k] + h.inlet[k];
        check(std::abs(delta) < 5.e-12, "nonconservative boundary budget");
        residual = std::max(residual, std::abs(delta));
    }
    // The exact rarefaction head and shock remain inside [0,9] at t=6.
    // Allow some smearing into the outflow cells on the numerical mesh.
    check(std::abs(h.wall[0] - 0.4) < 1.e-5 && std::abs(h.inlet[0] - 4.e-10) < 1.e-11,
        "incorrect boundary impulse");
    check(std::abs(total[2] - initial[2]) < 1.e-5 && std::abs(total[3] - initial[3]) < 1.e-5,
        "excessive outflow");
    ref::Tube<State> const tube(false);
    int low = getOptions().amr.levels, high = 0;
    double rhoL1 = 0, velocityL1 = 0, post = 0, length = 0;
    for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
        auto const& [level, box] = mesh.layout[p];
        low = std::min(low, level);
        high = std::max(high, level);
        ref::Domain const d("leblanc", width * amr::refinementPower(level));
        for (int i = 0; i < box.volume(); ++i) {
            int const x = box.lowerBound(0) + i;
            auto const& u = mesh.cells[p][i];
            auto const exact = tube.cell(d, x, h.time);
            check(u.sanityCheck() && u[1] == 0 && u.getPressure() > 0, "nonphysical solution");
            rhoL1 += d.dx / 9 * std::abs(u[2] - exact[2]);
            velocityL1 += d.dx / 9 * std::abs(u[0] / u[2] - exact[0] / exact[2]);
            // Interior of the right star region, away from both fronts.
            if (d.x(x) > 7.15 && d.x(x) < 7.65) {
                post += d.dx * u.getPressure();
                length += d.dx;
            }
        }
    }
    check(low == 0 && high == getOptions().amr.levels, "missing coarse or fine leaves");
    check(length > 0 && std::abs(post / length / tube.pStar - 1) < 0.2, "wrong postshock pressure");
    check(rhoL1 < (order == 2 ? 0.002 : 0.01) && velocityL1 < (order == 2 ? 0.01 : 0.04),
        "Riemann reference error too large");
    std::printf("cycles=%d rho_l1=%.10g velocity_l1=%.10g postshock_pressure=%.10g\n",
        h.cycle, rhoL1, velocityL1, post / length);
    return residual;
}
}    // namespace

int main(int argc, char** argv) {
    try {
        if (argc == 4 && std::string_view(argv[1]) == "--corrupt-last") {
            corrupt(argv[2], argv[3]);
            return 0;
        }
        check(argc == 7 || argc == 8, "expected order layout serial distributed checkpoint resumes...");
        int const order = std::stoi(argv[1]);
        auto& a = globalOptions.amr;
        a.layout = argv[2];
        a.levels = 2;
        auto const read = [&](char const* path, History& h) {
            return readCheckpoint(width, order, path, 6., h, Problem::leblanc);
        };
        History serial, full, saved;
        auto const reference = read(argv[3], serial);
        auto const distributed = read(argv[4], full);
        compare(reference, serial, distributed, full);
        check(full.time == 6. && full.samples && full.updates && full.refined && full.coarsened &&
            serial.migrated == 0 && full.migrated > 0, "missing adaptation or migration");
        double const residual = physics(distributed, full, order);
        read(argv[5], saved);
        check(saved.cycle == split && saved.time > 0 && saved.time < full.time &&
            saved.regrids > 0 && saved.regrids < full.regrids && saved.migrated > 0,
            "checkpoint did not split adaptation");
        for (int i = 6; i < argc; ++i) {
            History h;
            auto const result = read(argv[i], h);
            compare(reference, serial, result, h);
            // Only the migration count depends on the partition.
            check(i == 6 ? h.migrated == saved.migrated : h.migrated > saved.migrated,
                "invalid migration history");
        }
        std::printf("PASS order=%d layout=%s bitwise=%d conservation=%.4g checkpoint_time=%.17g\n",
            order, argv[2], argc - 5, residual, saved.time);
        return 0;
    } catch (std::exception const& e) {
        std::fprintf(stderr, "%s\n", e.what());
    } catch (H5::Exception const& e) {
        std::fprintf(stderr, "%s\n", e.getDetailMsg().c_str());
    }
    return 1;
}
