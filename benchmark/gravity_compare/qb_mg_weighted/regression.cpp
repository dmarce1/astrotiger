// Additional collective checks for the production weighted preset. Run on
// uneven and empty layouts. Rank zero alone supplies all algorithm settings.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <limits>
#include <stdexcept>

#include <hpx/hpx_init.hpp>

#include "amr_collectives.hpp"
#include "amr_launch.hpp"
#include "amr_poisson.hpp"
#include "sources.hpp"

namespace {
namespace dist = amr::distributed;

void check(bool local) {
    if (dist::maximum({double(!local), 0., 0., 0.})[0])
        throw std::runtime_error("Weighted multigrid collective check failed");
}

void set(char const *name, char const *value) {
    if (dist::rank())
        return;
    if (value)
        setenv(name, value, 1);
    else
        unsetenv(name);
}

template <typename Solver>
void verify(int n, bool periodic) {
    using namespace gravity_benchmark;
    Solver preset(n, length, G), explicitMode(n, length, G), wider(n, length, G);
    for (auto const *key : {"OCTOII_POISSON_SMOOTH", "OCTOII_POISSON_PACK",
             "OCTOII_POISSON_CHECK", "OCTOII_POISSON_SLAB", "OCTOII_POISSON_HALO"})
        set(key, nullptr);
    // At width four this forces a real two-owner to one-owner change.
    set("OCTOII_POISSON_COARSE", "2");
    set("OCTOII_POISSON_START", "weighted");
    for (auto const *key : {"OCTOII_POISSON_PACK", "OCTOII_POISSON_CHECK",
             "OCTOII_POISSON_SLAB", "OCTOII_POISSON_START"}) {
        set(key, "invalid");
        bool caught = false;
        try {
            dist::Result result{};
            preset.solve(result);
        } catch (std::invalid_argument const &) {
            caught = true;
        }
        check(caught);
        set(key, nullptr);
    }
    set("OCTOII_POISSON_START", "weighted");
    auto const zero = [&](Solver &solver) {
        auto source = solver.scalarSource();
        std::fill(source.begin(), source.end(), periodic ? 1. : 0.);
        dist::Result report{};
        check(solver.solve(report) == 0. && !report.poissonCycles);
    };
    zero(preset);
    set("OCTOII_POISSON_PACK", "parallel");
    set("OCTOII_POISSON_CHECK", "defer");
    set("OCTOII_POISSON_SMOOTH", "fine");
    set("OCTOII_POISSON_SLAB", "paired");
    zero(explicitMode);
    set("OCTOII_POISSON_SLAB", "wide");
    zero(wider);

    // Invalid data on one owner must still fail everywhere before smoothing.
    if (!dist::rank())
        preset.scalarSource().front() = std::numeric_limits<double>::infinity();
    bool rejected = false;
    try {
        dist::Result report{};
        preset.solve(report);
    } catch (std::invalid_argument const &) {
        rejected = true;
    }
    check(rejected);
    for (int pass : {0, 1, 0}) {
        auto const fill = [&](Solver &solver) {
            auto p = solver.scalarSource().begin();
            for (int i = solver.firstPlane(); i < solver.firstPlane() + solver.planeCount(); ++i)
                for (int j = 0; j < n; ++j)
                    for (int k = 0; k < n; ++k) {
                        double const h = length / n;
                        *p++ = analytic(periodic, pass && n >= 64 ? 3 : 0,
                            {(i + .5 - n / 2) * h, (j + .5 - n / 2) * h,
                             (k + .5 - n / 2) * h}).density * (pass ? .5 : 1.);
                    }
        };
        fill(preset);
        fill(explicitMode);
        fill(wider);
        dist::Result a{}, b{}, c{};
        auto const ra = preset.solve(a), rb = explicitMode.solve(b);
        auto const rc = wider.solve(c);
        bool equal = rc == ra && c.poissonCycles == a.poissonCycles &&
            ra == rb && ra <= 1.e-11 && a.poissonCycles == b.poissonCycles &&
            a.poissonBytes == b.poissonBytes && a.poissonPackets == b.poissonPackets;
        for (int i = preset.firstPlane(); i < preset.firstPlane() + preset.planeCount(); ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < n; ++k)
                    equal &= preset.potential(i, j, k) == wider.potential(i, j, k) &&
                        preset.potential(i, j, k) == explicitMode.potential(i, j, k) &&
                        preset.acceleration(i, j, k) == explicitMode.acceleration(i, j, k);
        check(equal);
        zero(preset);
        zero(explicitMode);
        zero(wider);
    }
}
}    // namespace

int hpx_main() {
    int failed = 0;
    try {
        for (int n : {8, 64}) {
            verify<dist::PeriodicPoisson>(n, true);
            verify<dist::IsolatedPoisson>(n, false);
        }
        if (!dist::rank())
            std::puts("WEIGHTED_PRESET_OK");
    } catch (std::exception const &error) {
        std::fprintf(stderr, "%s\n", error.what());
        failed = 1;
    }
    if (!dist::rank())
        hpx::finalize();
    return failed;
}

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.run_hpx_main!=1", "hpx.stacks.small_size=1048576"};
    return hpx::init(argc, argv, params);
}
