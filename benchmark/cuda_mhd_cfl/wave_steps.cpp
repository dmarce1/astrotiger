#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <stdexcept>

#include "amr_layout.hpp"
#include "amr_mhd.hpp"
#include "cuda_backend.hpp"
#include "cuda_mhd.hpp"
#include "mhd_problems.hpp"
#include "options.hpp"

namespace {
using Grid = amr::MHD<3, 3>;
using Region = amr::Region<3>;
using Clock = std::chrono::steady_clock;
constexpr int width = 8;

struct RestoreSettings {
    Options::Hydro hydro = globalOptions.hydro;
    bool distributed = globalOptions.amr.distributed;
    ~RestoreSettings() {
        globalOptions.hydro = hydro;
        globalOptions.amr.distributed = distributed;
    }
};

Grid::Layout nestedLayout() {
    Grid::Layout patches;
    Region parent(width);
    for (int level = 0; level < 2; ++level) {
        int const start = ((width << level) - width / 2) / 2;
        Region const cut(start, start + width / 2);
        for (auto const &box : amr::subtract(parent, cut))
            patches.push_back({level, box});
        parent = amr::refine(cut);
    }
    patches.push_back({2, parent});
    return patches;
}

Grid::Layout raggedLayout() {
    // Periodic corner with unequal fine patches split through a sibling family.
    Region const corner({0, 0, 0}, {3, 4, 5});
    auto const [thin, wide] = amr::refine(corner).split(2, 3);
    Grid::Layout patches{{1, thin}};
    for (auto const &box : amr::subtract(Region(width), corner))
        patches.push_back({0, box});
    patches.push_back({1, wide});
    return patches;
}

std::uint64_t fingerprint(Grid const &grid) {
    std::uint64_t hash = 14695981039346656037ULL;
    auto const mix = [&](std::uint64_t bits) {
        hash = (hash ^ bits) * 1099511628211ULL;
    };
    auto const value = [&](double x) {
        if (!std::isfinite(x))
            throw std::runtime_error("Nonfinite MHD state");
        mix(std::bit_cast<std::uint64_t>(x));
    };
    for (double x : grid.background())
        value(x);
    for (std::size_t p = 0; p < grid.size(); ++p) {
        auto const &[level, box] = grid.region(p);
        mix(level);
        for (int d = 0; d < 3; ++d) {
            mix(box.lowerBound(d));
            mix(box.upperBound(d));
        }
        auto const &state = grid.state(p);
        for (int f = 0; f < Grid::State::fieldCount(); ++f)
            for (auto const &mode : state[f])
                for (double x : mode)
                    value(x);
        for (auto const &cell : grid.potential(p))
            for (double x : cell)
                value(x);
    }
    return hash;
}

void measureSteps(char const *name, int depth, bool sub, int repeats) {
    Grid grid(width, depth, amr::LayoutMode::patch, 2);
    grid.initialize([](auto const &x) { return mhd::alfvenWave3D(x); },
        [](auto const &x) { return mhd::alfvenPotential(x); }, mhd::alfvenBackground<3>, false);
    if (depth && !grid.regrid(depth == 2 ? nestedLayout() : raggedLayout()))
        throw std::runtime_error("Missing initial refinement");
    if (!grid.useCT() || (depth && !grid.coarseFineFaces()))
        throw std::runtime_error("Unexpected CT layout");
    auto const mode = sub ? amr::TimeStepping::subcycle : amr::TimeStepping::synchronized;
    double time = 0.;
    double dt = 0.;
    double elapsed = 0.;
    auto const advance = [&](bool timed) {
        auto const steps = astro_cuda::mhd::completedSteps();
        auto const start = Clock::now();
        dt = grid.advance(time, time + 1., mode);
        auto const end = Clock::now();
        if (timed)
            elapsed += std::chrono::duration<double, std::micro>(end - start).count();
        if (astro_cuda::mhd::completedSteps() != steps + 1)
            throw std::runtime_error("GPU did not complete the full MHD step");
        if (!(dt > 0. && dt < 1.) || grid.lastFineSteps() != (sub ? 1 << depth : 1))
            throw std::runtime_error("Invalid CFL step or subcycle count");
        time += dt;
    };
    advance(false);
    auto const before = astro_cuda::transfers();
    for (int i = 0; i < repeats; ++i)
        advance(true);
    auto const after = astro_cuda::transfers();
    double const div = grid.maxMagneticDivergence();
    double const jump = grid.maxNormalJump();
    if (!(div < 3.e-12 && jump < 3.e-12))
        throw std::runtime_error("Lost CT divergence or normal continuity");
    std::printf("layout=%s depth=%d sub=%d cells=%zu patches=%zu mixed=%zu repeats=%d "
                "wall_us=%.6f dt=%.17g time=%.17g fine_steps=%d updates=%zu "
                "hash=%016llx div=%.17g jump=%.17g uploads=%.6g downloads=%.6g "
                "bytes_to_device=%.12g bytes_to_host=%.12g\n",
        name, depth, int(sub), grid.cells(), grid.size(), grid.coarseFineFaces(), repeats,
        elapsed / repeats, dt, time, grid.lastFineSteps(), grid.lastCellUpdates(),
        static_cast<unsigned long long>(fingerprint(grid)), div, jump,
        double(after.uploads - before.uploads) / repeats,
        double(after.downloads - before.downloads) / repeats,
        double(after.bytesToDevice - before.bytesToDevice) / repeats,
        double(after.bytesToHost - before.bytesToHost) / repeats);
    std::fflush(stdout);
}
}    // namespace

void runSteps(int repeats) {
    if (repeats < 1)
        throw std::invalid_argument("Expected positive step count");
    RestoreSettings const restore;
    globalOptions.hydro.integrator = "rk";
    globalOptions.hydro.gamma = 5. / 3.;
    globalOptions.hydro.mhdCleaning = MhdCleaning::ct;
    globalOptions.hydro.mhdSolver = RiemannSolver::hlld;
    globalOptions.amr.distributed = false;
    astro_cuda::ScopedMode const device(astro_cuda::Mode::gpu);
    measureSteps("uniform", 0, false, repeats);
    for (bool sub : {false, true})
        measureSteps("nested", 2, sub, repeats);
    for (bool sub : {false, true})
        measureSteps("ragged", 1, sub, repeats);
}
