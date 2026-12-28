// Independent physical and bitwise checks of the periodic FV checkpoint.
#include <algorithm>
#include <bit>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <numbers>
#include <stdexcept>
#include <string>
#include <string_view>

#include <H5Cpp.h>

#include "amr_noh_mesh.hpp"

namespace {
using namespace amr::noh;
using std::numbers::pi;
constexpr int width = 128;

void require(bool valid, char const* message) {
    if (!valid) throw std::runtime_error(message);
}

bool same(double a, double b) {
    return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

void compare(Mesh const& base, History const& a, Mesh const& other, History const& b) {
    require(a.cycle == b.cycle && same(a.time, b.time) && a.samples == b.samples &&
        a.updates == b.updates && a.retries == b.retries && a.tauUses == b.tauUses &&
        a.regrids == b.regrids && a.refined == b.refined && a.coarsened == b.coarsened &&
        std::ranges::equal(a.wall, b.wall, same) && std::ranges::equal(a.inlet, b.inlet, same),
        "different accepted history");
    require(base.layout.size() == other.layout.size(), "different layout size");
    for (std::size_t p = 0; p < base.layout.size(); ++p) {
        auto const& x = base.layout[p];
        auto const& y = other.layout[p];
        require(x.level == y.level && x.box == y.box, "different leaf boxes");
        for (int i = 0; i < x.box.volume(); ++i)
            require(std::ranges::equal(base.cells[p][i], other.cells[p][i], same), "different FV bits");
    }
}

// Stone et al., ApJS 178 (2008), §8.1. Construct the analytic *linear*
// perturbation means directly. Nonlinear corrections are O(A^2). Compare
// the fundamental to its projection on the same mixed mesh, independently
// of the weighted least-squares diagnostic in the driver.
double physics(Mesh const& mesh, History const& h, int order) {
    bool const fixed = mesh.problem == Problem::standing;
    int const sign = mesh.problem == Problem::left ? -1 : 1;
    double const drift = fixed ? -1. : 0.;
    constexpr double amplitude = 1.e-6;
    Integral const initial{drift + sign * 5.e-13, 0., 1.,
        0.9 + 0.5 * drift * drift + (0.5 + drift * sign) * 5.e-13};
    auto const total = totals(mesh);
    double budget = 0;
    for (int k = 0; k < 4; ++k) {
        double const delta = std::abs(total[k] - initial[k]);
        require(delta < 5.e-13 && h.wall[k] == 0 && h.inlet[k] == 0, "periodic budget");
        budget = std::max(budget, delta);
    }
    double rho = 0, velocity = 0, pressure = 0;
    std::complex<double> mode{}, target{};
    int low = 2, high = 0;
    for (std::size_t p = 0; p < mesh.layout.size(); ++p) {
        auto const& [level, box] = mesh.layout[p];
        low = std::min(low, level);
        high = std::max(high, level);
        double const dx = 1. / (width * amr::refinementPower(level));
        for (int i = 0; i < box.volume(); ++i) {
            auto const& u = mesh.cells[p][i];
            require(u.sanityCheck() && u[1] == 0 && u.getPressure() > 0 && u.getTau() > 0,
                "nonphysical wave");
            double const x = (box.lowerBound(0) + i + 0.5) * dx;
            double const wave = amplitude * std::sin(pi * dx) / (pi * dx) *
                std::sin(2 * pi * (x - (sign + drift) * h.time));
            rho += dx * std::abs((u[2] - 1.) - wave);
            velocity += dx * std::abs((u[0] / u[2] - drift) - sign * wave);
            pressure += dx * std::abs((u.getPressure() - 0.6) - wave);
            auto const basis = std::polar(dx, -2 * pi * x);
            mode += (u[2] - 1.) * basis;
            target += wave * basis;
        }
    }
    require(low == 0 && high == 2, "missing mixed levels");
    double const phase = std::arg(mode / target), loss = 1. - std::abs(mode / target);
    double const tolerance = fixed ? 2.e-9 : order == 2 ? 5.e-9 : 1.e-7;
    require(rho < tolerance && velocity < tolerance && pressure < tolerance, "wave profile error");
    require(std::abs(phase) < 0.002 && std::abs(loss) < (fixed || order == 2 ? 0.002 : 0.1),
        "wrong phase or amplitude");
    std::printf("time=%.12g rho_l1=%.10g velocity_l1=%.10g p_l1=%.10g phase=%.9g loss=%.9g\n",
        h.time, rho, velocity, pressure, phase, loss);
    return budget;
}

}    // namespace

int main(int argc, char** argv) {
    try {
        if (argc == 4 && std::string_view(argv[1]) == "--physical") {
            // A malformed periodic checkpoint must not silently become a
            // wall problem. Change only a new private copy.
            std::filesystem::copy_file(argv[2], argv[3]);
            H5::H5File file(argv[3], H5F_ACC_RDWR);
            int const physical = 1;
            file.openAttribute("physical_axes_mask").write(H5::PredType::NATIVE_INT, &physical);
            return 0;
        }
        require(argc == 8 || argc == 9, "expected problem order layout serial distributed checkpoint resumes...");
        std::string_view const key = argv[1];
        Problem const problem = key == "acoustic_left" ? Problem::left :
            key == "acoustic_right" ? Problem::right : Problem::standing;
        require(key == name(problem), "invalid acoustic profile");
        int const order = std::stoi(argv[2]);
        bool const fixed = problem == Problem::standing;
        auto& a = globalOptions.amr;
        a.layout = argv[3];
        a.threshold = fixed ? 0.96 : 0.5;
        a.levels = 2;
        auto const read = [&](char const* path, History& h) {
            return readCheckpoint(width, order, path, 1., h, problem);
        };
        History serial, full, saved;
        auto const base = read(argv[4], serial);
        {
            auto const result = read(argv[5], full);
            compare(base, serial, result, full);
        }
        require(full.time == 1. && full.samples && full.updates && full.refined &&
            full.regrids && serial.migrated == 0 && full.migrated > 0, "missing adaptation or migration");
        double residual = physics(base, serial, order);
        {
            auto const split = read(argv[6], saved);
            require(saved.cycle == (fixed ? 631 : 313) && std::abs(saved.time - 0.25) < 0.01 &&
                saved.regrids && saved.migrated <= full.migrated, "wrong quarter-period checkpoint");
            residual = std::max(residual, physics(split, saved, order));
        }
        if (!fixed)
            require(saved.regrids < full.regrids && full.coarsened, "crest did not move");
        for (int i = 7; i < argc; ++i) {
            History h;
            auto const result = read(argv[i], h);
            compare(base, serial, result, h);
            // The stationary crest may keep the same mesh after restart.
            require(i == 7 ? h.migrated == saved.migrated :
                h.migrated >= saved.migrated && (fixed || h.migrated > saved.migrated),
                "incorrect migration history");
        }
        std::printf("PASS order=%d layout=%s bitwise=%d checkpoint_time=%.17g conservation=%.4g\n",
            order, argv[3], argc - 6, saved.time, residual);
        return 0;
    } catch (std::exception const& e) {
        std::fprintf(stderr, "%s\n", e.what());
    } catch (H5::Exception const& e) {
        std::fprintf(stderr, "%s\n", e.getDetailMsg().c_str());
    }
    return 1;
}
