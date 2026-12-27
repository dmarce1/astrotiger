// Single-threaded, CPU-only periodic gravity regrids outside an HPX runtime.
// Link a separate allocation-counting copy with the two --wrap flags in the notes.
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>

#include "amr_gravity.hpp"

namespace {

std::size_t calls, bytes;
bool counting;

void measure(char const *name, int n, int levels, amr::LayoutMode layout, bool jump,
    bool change, int repetitions) {
    using Mesh = amr::Hydro3D;
    using Clock = std::chrono::steady_clock;
    Mesh mesh(n, levels, layout);
    mesh.initialize([=](auto x) {
        double const rho = jump ? (x[0] < .5 ? 1.5 : 1.) : 1. + .01 * x[0];
        return Mesh::State({0, 0, 0, rho, 1.5, Mesh::State::entropyTracer(1.5)});
    });
    amr::PeriodicGravity gravity(mesh, 1., .25);
    auto const energy = [&] { return mesh.totals()[4] + gravity.potentialEnergy(); };
    double const initial = energy();
    if (jump && !change && !gravity.adapt(.1))
        throw std::runtime_error("Expected initial refinement");
    auto const cycle = [&] {
        if (gravity.adapt(.1) != change || (change && !gravity.adapt(10.)))
            throw std::runtime_error("Unexpected layout transition");
    };
    cycle();
    auto const cells = mesh.cells();
    calls = bytes = 0;
    auto const start = Clock::now();
    counting = true;
    for (int i = 0; i < repetitions; ++i) cycle();
    counting = false;
    double const seconds = std::chrono::duration<double>(Clock::now() - start).count();
    double const delta = energy() - initial;
    if (mesh.cells() != cells || !std::isfinite(delta) || std::abs(delta) > 1.e-11)
        throw std::runtime_error("Unexpected final mesh or energy");
    std::printf("%s,%zu,%zu,%d,%.10g,%zu,%zu,%.17g,%.17g,%.17g\n",
        name, cells, mesh.size(), repetitions, seconds / repetitions,
        calls, bytes,
        mesh.totals()[3], gravity.potentialEnergy(), delta);
}

}    // namespace

#ifdef REGRID_COUNT_ALLOCATIONS
// The counters cover ordinary C++ allocation requests by the executable
// and its static libraries. They exclude setup, warmup and result checks.
extern "C" void *__real__Znwm(std::size_t);
extern "C" void *__real__Znam(std::size_t);
extern "C" void *__wrap__Znwm(std::size_t size) {
    if (counting) {
        ++calls;
        bytes += size;
    }
    return __real__Znwm(size);
}
extern "C" void *__wrap__Znam(std::size_t size) {
    if (counting) {
        ++calls;
        bytes += size;
    }
    return __real__Znam(size);
}
#endif

int main(int argc, char **argv) {
    int const scale = argc == 2 ? std::atoi(argv[1]) : 1;
    if (scale < 1 || scale > 100) return 2;
    globalOptions.amr.parallel = false;
    using enum amr::LayoutMode;
    std::puts("case,cells,patches,cycles,seconds_per_cycle,"
              "new_calls,requested_bytes,mass,binding,energy_change");
    measure("fixed", 16, 0, patch, false, false, 200 * scale);
    measure("smooth", 16, 1, patch, false, false, 40 * scale);
    measure("octree", 16, 1, octree, false, false, 15 * scale);
    measure("refined", 8, 1, patch, true, false, 10 * scale);
    measure("cycle", 8, 1, patch, true, true, scale);
}
