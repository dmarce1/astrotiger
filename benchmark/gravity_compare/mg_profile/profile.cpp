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

struct Case {
    int n, peers, nodes, reps;
    bool isolated;
    Fingerprint reference;
    int cycles = 0;
    double residual = 0;

    void run(auto &field, int cut) {
        int const first = field.firstPlane(), end = first + field.planeCount();
        double const h = 2. / n;
        auto const each = [&](auto visit) {
            for (int i = first; i < end; ++i)
                for (int j = 0; j < n; ++j)
                    for (int k = 0; k < n; ++k)
                        visit(i, j, k);
        };
        for (int r = -1; r <= reps; ++r) {
            auto out = field.scalarSource().begin();
            each([&](int i, int j, int k) {
                std::array<double, 3> const x{
                    (i + .5) * h - 1, (j + .5) * h - 1, (k + .5) * h - 1};
                *out++ = isolated ? problems::gravitySphere(x, .75, .75, 1.).density :
                                    problems::gravityWave(x, 2., .75, 1., 3).density;
            });
            dist::Result report{};
            mg::sample = {};
            mg::enabled = r == reps;
            dist::maximum({});
            auto const start = mg::Clock::now();
            double const error = field.solve(report);
            double const elapsed = mg::elapsed(start);
            mg::enabled = false;
            auto const peak = dist::maximum({elapsed, 0, 0, 0});

            Fingerprint hash;
            each([&](int i, int j, int k) {
                hash.add(field.potential(i, j, k));
                for (double value : field.acceleration(i, j, k))
                    hash.add(value);
            });
            if (!cycles) {
                reference = hash;
                cycles = int(report.poissonCycles);
                residual = error;
            }
            check(hash.finite && hash == reference && error == residual && error <= 1.e-11 &&
                int(report.poissonCycles) == cycles && cycles > 0);
            if (r < 0)
                continue;

            auto const &s = mg::sample;
            Packet data{elapsed, double(report.poissonPackets), double(report.poissonBytes),
                s.reductions, s.transfers};
            data.insert(data.end(), s.ms.begin(), s.ms.end());
            for (auto const *column : {&s.faceMs, &s.calls, &s.packets, &s.bytes})
                for (int b = 2; b <= 8; ++b)
                    data.push_back((*column)[b]);
            std::vector<Packet> to(peers);
            to[0] = std::move(data);
            // This gather and the field check are outside every timed interval.
            auto const rows = dist::exchange(std::move(to));
            if (!dist::rank()) {
                for (int id = 0; id < peers; ++id) {
                    std::printf("MG,%d,%d,%d,%s,%d,%d,%d,%d,%d,%.16g,%.9f",
                        nodes, peers, n, isolated ? "isolated" : "periodic",
                        mg::direct, cut, r == reps ? -1 : r, id, cycles, error, peak[0]);
                    for (double x : rows[id])
                        std::printf(",%.12g", x);
                    std::putchar('\n');
                }
                std::fflush(stdout);
            }
        }
    }

    void measure(int mode, int cut) {
        mg::direct = mode;
        auto const threshold = std::to_string(cut);
        if (setenv("OCTOII_POISSON_COARSE", threshold.c_str(), 1))
            throw std::runtime_error("Cannot set coarse width");
        if (isolated) {
            dist::IsolatedPoisson field(n, 2., 1., 4);
            run(field, cut);
            check(!field.outsideExpansion());
        } else {
            dist::PeriodicPoisson field(n, 2., 1.);
            run(field, cut);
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
        if (peers != setting("MG_SITES") || nodes < 1 || reps < 1)
            throw std::invalid_argument("Require MG_SITES, MG_NODES and MG_REPS");
        char host[256]{};
        gethostname(host, sizeof(host) - 1);
        std::fprintf(stderr, "MG_SITE %zu %s %d\n", dist::rank(), host, sched_getcpu());
        for (int width : {64, 128}) {
            if (setting("MG_SMALL") && width > 64)
                break;
            for (bool isolated : {false, true}) {
                Case test{width, peers, nodes, reps, isolated, {}};
                test.measure(0, 4);
                if (peers == 1)
                    continue;
                if (!isolated) {
                    test.measure(1, 4);
                    test.measure(2, 4);
                }
                for (int threshold : {16, 32})
                    test.measure(isolated ? 0 : 2, threshold);
                if (!isolated)
                    test.measure(0, 32);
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
