// Audit the live curl on all leaves, including inactive donor rings.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <numbers>
#include <stdexcept>
#include <string>

#include "amr_mhd.hpp"
#include "mhd_problems.hpp"
#include "norms.hpp"
#include "options.hpp"

namespace {
using Grid = amr::MHD<3, 3>;
using Checks = Grid::CTChecks;
using Maxima = Checks::Maxima;

Grid::Layout centered(int n, int depth) {
    Grid::Layout layout;
    amr::Region<3> box(n);
    for (int l = 0; l < depth; ++l) {
        amr::PointD<3> lo, hi;
        lo.fill(((n << l) - n / 2) / 2);
        hi.fill(lo[0] + n / 2);
        amr::Region<3> const inner(lo, hi);
        for (auto const &slab : amr::subtract(box, inner))
            layout.push_back({l, slab});
        box = amr::refine(inner);
    }
    layout.push_back({depth, box});
    return layout;
}

void merge(Maxima &dest, Maxima const &src, int count) {
    if (src.count != size_t(count))
        throw std::runtime_error("Missing CT samples");
    dest.count += src.count;
    dest.divergence = std::max(dest.divergence, src.divergence);
    dest.jump = std::max(dest.jump, src.jump);
    dest.coarseFineJump = std::max(dest.coarseFineJump, src.coarseFineJump);
}

bool report(char const *label, Maxima const &m) {
    std::printf("%s samples=%zu div=%.13g coarse_fine=%.13g all_faces=%.13g\n",
        label, m.count, m.divergence, m.coarseFineJump, m.jump);
    return m.count && m.divergence < 2.e-12 && m.coarseFineJump < 2.e-12 && m.jump < 2.e-12;
}
}    // namespace

int main(int argc, char **argv) {
    if (argc != 5)
        return 1;
    int const n = std::stoi(argv[1]), depth = std::stoi(argv[2]), limit = std::stoi(argv[3]);
    std::string const method = argv[4];
    if (n < 4 || n % 4 || depth < 1 || depth > 3 || limit < 0 ||
        (method != "rk" && method != "ader"))
        return 1;
    globalOptions.hydro.integrator = method;
    globalOptions.hydro.mhdCleaning = MhdCleaning::ct;
    globalOptions.hydro.mhdSolver = RiemannSolver::hlld;
    Grid grid(n, depth, amr::LayoutMode::patch, 2);
    grid.initialize([](auto const &x) { return mhd::alfvenWave3D(x); },
        [](auto const &x) { return mhd::alfvenPotential(x); }, mhd::alfvenBackground<3>);
    if (!grid.regrid(centered(n, depth)) || grid.coarseFineFaces() != size_t(6 * n * n * depth))
        throw std::runtime_error("Unexpected periodic hierarchy");
    double const period = 1. / std::numbers::sqrt3;
    int const ticks = 1 << depth;
    int const parents = method == "rk" ? ticks - 1 : ticks / 2;
    int const evaluations = method == "rk" ? ticks + 2 * (2 * ticks - 1) : ticks;
    double t = 0;
    int cycles = 0;
    Checks all;
    while (t < period && (!limit || cycles < limit)) {
        double const target = t < period / 4 ? period / 4 : period;
        Checks checks;
        double const dt = grid.advance(t, target, amr::TimeStepping::subcycle, &checks);
        if (!(t + dt > t && dt <= target - t) || grid.lastFineSteps() != ticks)
            throw std::runtime_error("Invalid Alfvén substep");
        t = dt == target - t ? target : t + dt;
        ++cycles;
        merge(all.stages, checks.stages, evaluations);
        merge(all.intermediate, checks.intermediate, parents);
        merge(all.closing, checks.closing, parents);
    }
    std::printf("n=%d depth=%d method=%s cycles=%d periods=%.13g\n",
        n, depth, method.c_str(), cycles, t / period);
    bool ok = report("stages", all.stages);
    ok &= report("intermediate", all.intermediate);
    ok &= report("closing", all.closing);
    convergence::report(grid, t);
    std::printf("final_div=%.13g final_jump=%.13g\n",
        grid.maxMagneticDivergence(), grid.maxNormalJump());
    return ok ? 0 : 2;
}
