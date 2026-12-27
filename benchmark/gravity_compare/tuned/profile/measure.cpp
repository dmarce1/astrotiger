// Linux x86-64 diagnostic. Sample only this process inside the public solve.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <string>
#include <vector>

#include <sys/time.h>
#include <ucontext.h>

#include "diagnostic.hpp"
#include "problem.hpp"

namespace {
using namespace gravity_benchmark;

static_assert(std::atomic<std::uintptr_t>::is_always_lock_free);
std::atomic<std::uintptr_t> samples[32768]{};
std::sig_atomic_t volatile used = 0;

void tick(int, siginfo_t*, void* frame) {
    int const i = used;
    if (i < 32768) {
        auto const& context = *static_cast<ucontext_t*>(frame);
        samples[i].store(context.uc_mcontext.gregs[REG_RIP], std::memory_order_relaxed);
        used = i + 1;
    }
}

void sampling(bool start) {
    itimerval timer{};
    if (start) {
        struct sigaction action{};
        action.sa_sigaction = tick;
        action.sa_flags = SA_SIGINFO | SA_RESTART;
        sigemptyset(&action.sa_mask);
        if (sigaction(SIGPROF, &action, nullptr))
            throw std::runtime_error("sigaction");
        used = 0;
        timer.it_interval.tv_usec = timer.it_value.tv_usec = 1000;
    }
    if (setitimer(ITIMER_PROF, &timer, nullptr))
        throw std::runtime_error("setitimer");
}

void phases(char const* name, int round, double total) {
    auto const& t = diagnostic::data;
    double m2l = 0;
    for (int i = 0; i < int(t.levels.size()); ++i) {
        auto const& v = t.levels[i];
        if (v.packets + v.scalar) {
            std::printf("level,%s,%d,%d,%lu,%lu,%lu,%.9f\n", name, round, 2 << i, v.packets,
                v.occupied, v.scalar, v.translations / total);
            m2l += v.translations;
        }
    }
    std::printf("share,%s,%d,%lu", name, round, t.directPairs);
    for (double value : {t.upward, t.root, t.shift, m2l, t.direct, t.evaluate, t.gauge})
        std::printf(",%.9f", value / total);
    std::puts("");
}

void run(char const* name, int n, bool wave, Boundary boundary, gravity::FmmOptions fmm,
    bool instrument, bool mg = false) {
    if (mg && instrument)
        return;
    Problem problem(n, wave);
    gravity::Solver solver(n, length,
        {.boundary = boundary,
            .order = 4,
            .gravitationalConstant = G,
            .degree = 4,
            .tolerance = 1.e-10,
            .method = mg ? Method::multigrid : Method::fmm,
            .fmm = fmm});
    auto const& rho = problem.rho;
    solver.solve(rho);
    gravity::Result stats;
    int const count = instrument ? 3 : mg ? 12 : n == 32 ? 4 : 2;
    if (!instrument)
        sampling(true);
    for (int round = 0; round < count; ++round) {
        diagnostic::data = {};
        auto const begin = diagnostic::cpu();
        stats = solver.solve(rho);
        if (instrument)
            phases(name, round, diagnostic::cpu() - begin);
    }
    if (!instrument) {
        sampling(false);
        if (used <= 0 || used >= 32768)
            throw std::runtime_error("Sample buffer");
        for (int i = 0; i < used; ++i)
            std::printf("pc,%s,%lx\n", name, static_cast<unsigned long>(samples[i].load()));
    }
    if (stats.outsideExpansion || stats.final.relativeResidual > 1.e-10 ||
        stats.screening.relativeResidual > 1.e-10)
        throw std::runtime_error("Invalid multigrid solve");

    bool const control = wave && boundary != Boundary::periodic;
    Error phi, g;
    if (!control)
        problem.each([&](int i, int j, int k) {
            auto const ref = problem.exact(i, j, k);
            phi.add(solver.potential(i, j, k), ref.potential);
            auto const a = solver.acceleration(i, j, k);
            for (int d = 0; d < 3; ++d)
                g.add(a[d], ref.acceleration[d]);
        });

    // Include the complete ghost volume. The isolated wave is a work
    // control only. Its free-space field has no periodic analytic reference.
    double delta = 0;
    if (!mg) {
        auto* file = std::fopen((std::string(name) + ".bin").c_str(), instrument ? "rb" : "wb");
        if (!file)
            throw std::runtime_error("Field snapshot");
        std::vector<double> row(n + 6), reference(n + 6);
        for (int i = -3; i < n + 3; ++i)
            for (int j = -3; j < n + 3; ++j) {
                for (int k = -3; k < n + 3; ++k) {
                    row[k + 3] = solver.potential(i, j, k);
                    if (!std::isfinite(row[k + 3]))
                        throw std::runtime_error("Nonfinite potential");
                }
                if (instrument) {
                    if (std::fread(reference.data(), sizeof(double), row.size(), file) !=
                        row.size())
                        throw std::runtime_error("Truncated field");
                    for (std::size_t k = 0; k < row.size(); ++k)
                        delta = std::max(delta, std::abs(row[k] - reference[k]));
                } else if (std::fwrite(row.data(), sizeof(double), row.size(), file) != row.size())
                    throw std::runtime_error("Snapshot write");
            }
        if (std::fclose(file) || delta > 1.e-11)
            throw std::runtime_error("Changed potential");
    }
    std::printf("check,%s,%d,%d,%d,%d,%d,%d,%.15g,%.15g,%.9g\n", name, n, fmm.degree,
        fmm.separation2, fmm.leaf, stats.final.cycles, stats.screening.cycles,
        control ? 0 : phi.relative(), control ? 0 : g.relative(), delta);
    std::fflush(stdout);
}
}    // namespace

int main(int argc, char**) {
    using gravity::Boundary;
    using gravity::FmmOptions;
    bool const instrument = argc == 2;
    run("periodic32", 32, true, Boundary::periodic, {8, 8, 4, true}, instrument);
    run("isolated32", 32, false, Boundary::multipole, {10, 4, 8, true}, instrument);
    FmmOptions const common{12, 9, 4, true};
    run("periodic64", 64, true, Boundary::periodic, common, instrument);
    run("dense64", 64, true, Boundary::multipole, common, instrument);
    run("sphere64", 64, false, Boundary::multipole, common, instrument);
    run("isolated64", 64, false, Boundary::multipole, {14, 5, 8, true}, instrument);
    run("mgWave", 64, true, Boundary::periodic, {}, instrument, true);
    run("mgSphere", 64, false, Boundary::multipole, {}, instrument, true);
    run("jamesSphere", 64, false, Boundary::james, {}, instrument, true);
}
