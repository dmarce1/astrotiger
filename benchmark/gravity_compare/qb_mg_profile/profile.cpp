// Single driver task on each HPX locality. No barriers inside a V-cycle.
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
#include <utility>
#include <vector>

#include <hpx/hpx_init.hpp>
#include <sched.h>
#include <unistd.h>

#include "amr_collectives.hpp"
#include "amr_launch.hpp"
#include "amr_poisson.hpp"
#include "gravity_problem.hpp"
#include "trace.hpp"
#include "../problem.hpp"

namespace {
namespace dist = amr::distributed;
using Packet = std::vector<double>;

void check(bool good) {
    if (dist::maximum({double(!good), 0, 0, 0})[0])
        throw std::runtime_error("Changed field, residual or communication counters");
}

struct Fingerprint {
    std::uint64_t bits = 0;
    bool finite = true;
    void add(double x) {
        bits = std::rotl(bits, 17) ^ std::bit_cast<std::uint64_t>(x);
        bits *= 0x9e3779b97f4a7c15ULL;
        finite &= std::isfinite(x);
    }
    bool operator==(Fingerprint const &) const = default;
};

char const *names[] = {"base", "stride", "fewer", "scalar", "moments", "both", "combined", "delayed"};

struct Case {
    int n, peers, nodes, reps;
    bool isolated;
    Fingerprint reference{};
    int cycles = 0;
    double residual = 0;

    void run(auto &field) {
        int const first = field.firstPlane(), end = first + field.planeCount();
        double const h = 2. / n;
        auto const each = [&](auto visit) {
            for (int i = first; i < end; ++i)
                for (int j = 0; j < n; ++j)
                    for (int k = 0; k < n; ++k)
                        visit(i, j, k);
        };
        auto const exact = [&](int i, int j, int k) {
            std::array<double, 3> const x{
                (i + .5) * h - 1, (j + .5) * h - 1, (k + .5) * h - 1};
            return isolated ? problems::gravitySphere(x, .75, .75, 1.) :
                              problems::gravityWave(x, 2., .75, 1., 3);
        };
        Fingerprint previous{};
        for (int r = -1; r < 2 * reps; ++r) {
            auto next = field.scalarSource().begin();
            each([&](int i, int j, int k) { *next++ = exact(i, j, k).density; });
            dist::Result report{};
            mg::sample = {};
            mg::enabled = r >= 0 && r % 2 == 1;
            dist::maximum({});
            auto const start = mg::Clock::now();
            double const error = field.solve(report);
            double const elapsed = mg::elapsed(start);
            mg::enabled = false;
            auto const peak = dist::maximum({elapsed, 0, 0, 0});

            Fingerprint hash;
            gravity_benchmark::Error phi, force;
            each([&](int i, int j, int k) {
                auto const ref = exact(i, j, k);
                auto const value = field.potential(i, j, k);
                hash.add(value);
                phi.add(value, ref.potential);
                auto const a = field.acceleration(i, j, k);
                for (int d = 0; d < 3; ++d) {
                    hash.add(a[d]);
                    force.add(a[d], ref.acceleration[d]);
                }
            });
            if (!cycles) {
                reference = hash;
                cycles = int(report.poissonCycles);
                residual = error;
            }
            bool const reordered = mg::sums() || mg::expansion();
            check(hash.finite && (r < 0 || hash == previous) &&
                (reordered || (hash == reference && residual == error)) &&
                error >= 0 && error <= 1.e-11 && int(report.poissonCycles) == cycles && cycles > 0);
            previous = hash;
            if (r < 0)
                continue;

            auto const &s = mg::sample;
            Packet data{elapsed, double(report.poissonPackets), double(report.poissonBytes),
                double(hash.bits >> 32), double(std::uint32_t(hash.bits)),
                double(phi.difference), double(phi.reference), double(force.difference),
                double(force.reference), double(s.maxima), double(s.sums)};
            if (r % 2) {
                data.insert(data.end(), s.ms.begin(), s.ms.end());
                data.insert(data.end(), s.haloMs.begin(), s.haloMs.end());
                data.insert(data.end(), s.remapMs.begin(), s.remapMs.end());
                for (auto phase : {mg::halo, mg::remap, mg::scalarLink, mg::momentLink, mg::broadcast}) {
                    auto const &v = s.traffic[phase];
                    for (auto x : {v.sends, v.bytes, v.cross, v.crossBytes})
                        data.push_back(double(x));
                }
            }
            std::vector<Packet> to(peers);
            to[0] = std::move(data);
            auto const rows = dist::exchange(std::move(to));
            if (!dist::rank()) {
                for (int id = 0; id < peers; ++id) {
                    std::printf("MG,%d,%d,%d,%s,%s,%d,%d,%d,%.17g,%.9f",
                        nodes, peers, n, isolated ? "isolated" : "periodic",
                        names[mg::mode], r, id, cycles, error, peak[0]);
                    for (double x : rows[id])
                        std::printf(",%.16g", x);
                    std::putchar('\n');
                }
                std::fflush(stdout);
            }
        }
    }

    void measure(mg::Mode mode) {
        mg::mode = mode;
        if (isolated) {
            dist::IsolatedPoisson field(n, 2., 1., 4);
            run(field);
            check(!field.outsideExpansion());
        } else {
            dist::PeriodicPoisson field(n, 2., 1.);
            run(field);
        }
    }
};

int setting(char const *key) {
    auto const *s = std::getenv(key);
    return s ? std::stoi(s) : 0;
}
}    // namespace

int hpx_main() {
    int fail = 0;
    try {
        int const peers = int(dist::sites()), nodes = setting("MG_NODES");
        int const reps = setting("MG_REPS");
        if (peers != setting("MG_SITES") || nodes < 1 || reps < 1 || peers % nodes || !std::has_single_bit(unsigned(peers)))
            throw std::invalid_argument("Require MG_SITES, MG_NODES and MG_REPS");
        char host[256]{};
        gethostname(host, sizeof(host) - 1);
        std::fprintf(stderr, "MG_SITE %zu %s %d\n", dist::rank(), host, sched_getcpu());
        mg::perNode = peers / nodes;
        unsetenv("OCTOII_POISSON_COARSE");
        int const width = setting("MG_WIDTH");
        if (width != 64 && width != 128 && width != 256)
            throw std::invalid_argument("MG_WIDTH must be 64, 128 or 256");
        for (bool isolated : {false, true}) {
            Case test{width, peers, nodes, reps, isolated};
            test.measure(mg::base);
            if (peers == 1 || setting("MG_BASE"))
                continue;
            for (auto mode : {mg::stride, mg::scalar, mg::moments, mg::both,
                     mg::fewer, mg::combined, mg::delayed}) {
                if (!isolated && (mode == mg::moments || mode == mg::both))
                    continue;
                test.measure(mode);
            }
        }
    } catch (std::exception const &e) {
        std::fprintf(stderr, "MG profile failed on %zu: %s\n", dist::rank(), e.what());
        fail = 1;
    }
    fail = int(dist::maximum({double(fail), 0, 0, 0})[0]);
    if (!dist::rank()) {
        if (!fail)
            std::puts("MG_VERIFIED");
        hpx::finalize();
    }
    return fail;
}

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.run_hpx_main!=1", "hpx.stacks.small_size=1048576"};
    return hpx::init(argc, argv, params);
}
