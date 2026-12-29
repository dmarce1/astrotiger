// Compare actual CPU solves on the same cells and analytic sources.
// All communication, including the post-timing diagnostics, goes through HPX.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <fftw3-hpx-runtime.hpp>
#include <hpx/hpx_init.hpp>
#include <hpx/runtime_local/get_os_thread_count.hpp>
#include <sched.h>
#include <unistd.h>

#include "amr_collectives.hpp"
#include "amr_launch.hpp"
#include "amr_poisson.hpp"
#include "distributed_fft.hpp"
#include "../problem.hpp"

namespace gravity_benchmark {
namespace dist = amr::distributed;
using Clock = std::chrono::steady_clock;
cpu_set_t launchMask;

int setting(char const *name, int fallback = 0) {
    auto const *s = std::getenv(name);
    return s ? std::stoi(s) : fallback;
}

double elapsed(Clock::time_point start) {
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

struct Field {
    int nodes, n;
    bool periodic;

    problems::GravitySample exact(int i, int j, int k) const {
        double const h = length / n;
        std::array<double, 3> const x{
            (i + .5 - n / 2) * h, (j + .5 - n / 2) * h, (k + .5 - n / 2) * h};
        return periodic ? problems::gravityWave(x, length, mass, G) :
                          problems::gravitySphere(x, .375 * length, mass, G);
    }

    template <class Solver>
    void measure(char const *method, int cut, auto... args) const {
        constexpr bool fft = std::is_same_v<Solver, gravity::DistributedFft>;
        dist::maximum({});
        auto const begin = Clock::now();
        Solver solver(n, length, G, args...);
        double const setup = dist::maximum({elapsed(begin), 0, 0, 0})[0];
        int const first = solver.firstPlane(), end = first + solver.planeCount();
        auto const each = [&](auto const &visit) {
            for (int i = first; i < end; ++i)
                for (int j = 0; j < n; ++j)
                    for (int k = 0; k < n; ++k)
                        visit(i, j, k);
        };

        std::array<double, 4> solve{}, total{};
        std::size_t bytes = 0, packets = 0, cycles = 0;
        double residual = 0;
        for (int sample = 0; sample < 4; ++sample) {
            auto next = solver.scalarSource().begin();
            each([&](int i, int j, int k) { *next++ = exact(i, j, k).density; });
            dist::Result report{};
            dist::maximum({});
            auto const start = Clock::now();
            if constexpr (fft)
                solver.solve();
            else
                residual = solver.solve(report);
            double const ms = elapsed(start);
            double norm = 0;
            each([&](int i, int j, int k) {
                for (double x : solver.acceleration(i, j, k))
                    norm += x * x;
            });
            double const withForce = elapsed(start);
            bool valid = std::isfinite(norm);
            if constexpr (fft) {
                bytes = solver.bytes();
                packets = solver.packets();
            } else {
                valid &= std::isfinite(residual) && residual >= 0 && residual <= 1.e-11 &&
                    report.poissonCycles && (!sample || cycles == report.poissonCycles);
                if constexpr (std::is_same_v<Solver, dist::IsolatedPoisson>)
                    valid &= !solver.outsideExpansion();
                cycles = report.poissonCycles;
                bytes = report.poissonBytes;
                packets = report.poissonPackets;
            }
            auto const peak = dist::maximum({ms, withForce, double(!valid), 0});
            if (peak[2])
                throw std::runtime_error("Invalid gravity solution");
            solve[sample] = peak[0];
            total[sample] = peak[1];
        }

        // Sum in locality order on the console. Compare the complete final
        // field fingerprint only between identical slab partitions.
        Error phi, force;
        std::uint64_t digest = 0;
        auto const add = [&](Error &e, double x, double expected) {
            e.add(x, expected);
            digest = (std::rotl(digest, 17) ^ std::bit_cast<std::uint64_t>(x)) * 0x9e3779b97f4a7c15ULL;
        };
        each([&](int i, int j, int k) {
            auto const ref = exact(i, j, k);
            add(phi, solver.potential(i, j, k), ref.potential);
            auto const a = solver.acceleration(i, j, k);
            for (int d = 0; d < 3; ++d)
                add(force, a[d], ref.acceleration[d]);
        });
        std::vector<std::vector<double>> to(dist::sites());
        to[0] = {double(phi.difference), double(phi.reference),
            double(force.difference), double(force.reference), double(bytes), double(packets),
            double(digest >> 32), double(std::uint32_t(digest))};
        auto const rows = dist::exchange(std::move(to));
        phi = {};
        force = {};
        digest = bytes = packets = 0;
        if (!dist::rank()) {
            for (auto const &r : rows) {
                phi.difference += r[0];
                phi.reference += r[1];
                force.difference += r[2];
                force.reference += r[3];
                bytes += std::size_t(r[4]);
                packets += std::size_t(r[5]);
                auto const bits = (std::uint64_t(r[6]) << 32) | std::uint64_t(r[7]);
                digest = std::rotl(digest, 9) ^ bits;
            }
        }
        auto const invalid = !dist::rank() && (!(phi.reference > 0 && force.reference > 0) ||
            !std::isfinite(phi.difference) || !std::isfinite(force.difference));
        if (dist::maximum({double(invalid), 0, 0, 0})[0])
            throw std::runtime_error("Invalid analytic comparison");
        if (dist::rank())
            return;
        std::printf("QB,%d,%zu,%d,%s,%s,%d,%.9f", nodes, dist::sites(), n,
            periodic ? "periodic" : "isolated", method, cut, setup);
        for (auto const &times : {solve, total})
            for (double t : times)
                std::printf(",%.9f", t);
        std::printf(",%.16g,%.16g,%zu,%.16g,%zu,%zu,%016llx\n",
            phi.relative(), force.relative(), cycles, residual, bytes, packets,
            static_cast<unsigned long long>(digest));
        std::fflush(stdout);
    }

    void multigrid(int cut, char const *name = "mg", char const *sums = "ordered",
        char const *owners = "compact", char const *halo = "color",
        char const *smooth = "full") const {
        if (!dist::rank()) {
            setenv("OCTOII_POISSON_HALO", halo, 1);
            setenv("OCTOII_POISSON_SMOOTH", smooth, 1);
            setenv("OCTOII_POISSON_REDUCTION", sums, 1);
            setenv("OCTOII_POISSON_PLACEMENT", owners, 1);
            if (cut)
                setenv("OCTOII_POISSON_COARSE", std::to_string(cut).c_str(), 1);
            else
                unsetenv("OCTOII_POISSON_COARSE");
        }
#ifdef REFERENCE_MG
        name = "original";
#endif
        if (periodic)
            measure<dist::PeriodicPoisson>(name, cut);
        else
            measure<dist::IsolatedPoisson>(name, cut, 4);
    }

    void run([[maybe_unused]] int mode) const {
#ifdef REFERENCE_MG
        multigrid(4);
#else
        if (mode == 1) {
            for (int cut : {4, 16, 8, 32, 2, 64}) {
                if (cut <= n / 2)
                    multigrid(cut);
            }
            return;
        }
        if (mode == 3) {
            // Keep tree reductions, placement and the bottom solve identical.
            multigrid(16, "color", "tree", "spaced");
            multigrid(16, "paired", "tree", "spaced", "paired");
            multigrid(16, "selective", "tree", "spaced", "paired", periodic ? "fine" : "one");
        } else if (mode == 2) {
            // Compare the four production routes at the same cutoff.
            // Run the single-change controls where communication matters most.
            multigrid(16, "ordered", "ordered", "compact");
            if (dist::sites() >= 16) {
                multigrid(16, "placed", "ordered", "spaced");
                multigrid(16, "tree", "tree", "compact");
            }
            multigrid(16, "combined", "tree", "spaced");
        } else {
            multigrid(0);
        }
        auto const bc = periodic ? Boundary::periodic : Boundary::multipole;
        measure<gravity::DistributedFft>("fft2", 0, bc, 3, 2);
        measure<gravity::DistributedFft>("fft4", 0, bc, 3, 4);
#endif
    }
};

void benchmark() {
    std::array<double, 4> settings{};
    if (!dist::rank())
        settings = {double(setting("MG_NODES")), double(setting("MG_SITES")),
            double(setting("MG_TUNE")), double(setting("MG_WIDTH"))};
    settings = dist::maximum(settings);
    if (settings[0] < 1 || settings[1] != dist::sites())
        throw std::invalid_argument("Invalid placement");
    auto const workers = hpx::get_os_thread_count();
    if (dist::maximum({double(workers != size_t(setting("MG_WORKERS", 1))), 0, 0, 0})[0])
        throw std::runtime_error("Unexpected HPX worker count");
    char host[256]{};
    gethostname(host, sizeof(host) - 1);
    if (settings[2] == 3) {
        std::string mask;
        for (int cpu = 0; cpu < CPU_SETSIZE; ++cpu)
            if (CPU_ISSET(cpu, &launchMask))
                mask += " " + std::to_string(cpu);
        std::fprintf(stderr, "QB_POOL %zu %s %d %zu%s\n", dist::rank(), host, sched_getcpu(),
            workers, mask.c_str());
    } else {
        std::fprintf(stderr, "QB_SITE %zu %s %d\n", dist::rank(), host, sched_getcpu());
    }
    for (int width : {64, 128, 256}) {
        if (settings[3] ? width != settings[3] : width == 256)
            continue;
        for (bool periodic : {true, false})
            Field{int(settings[0]), width, periodic}.run(int(settings[2]));
    }
}
}    // namespace gravity_benchmark

int hpx_main() {
    namespace dist = amr::distributed;
    int failed = 0;
    try {
        gravity_benchmark::benchmark();
    } catch (std::exception const &e) {
        std::fprintf(stderr, "Site %zu failed: %s\n", dist::rank(), e.what());
        failed = 1;
    }
    failed = int(dist::maximum({double(failed), 0, 0, 0})[0]);
    if (!dist::rank()) {
        if (!failed)
            std::puts("QB_VERIFIED");
        hpx::finalize();
    }
    return failed;
}

int main(int argc, char **argv) {
    // Record the launcher's complete CPU set before HPX binds individual workers.
    if (sched_getaffinity(0, sizeof(gravity_benchmark::launchMask), &gravity_benchmark::launchMask))
        return 1;
    hpx::init_params params;
    params.cfg = {"hpx.run_hpx_main!=1", "hpx.stacks.small_size=1048576"};
    fftw_hpx::configure_runtime(params);
    return hpx::init(argc, argv, params);
}
