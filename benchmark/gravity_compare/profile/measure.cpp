// Linux x86-64. Profile only this process while inside the public solve().
#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <csignal>
#include <cstdint>
#include <cstdio>
#include <stdexcept>
#include <vector>

#include <sys/time.h>
#include <ucontext.h>

#include "gravity.hpp"
#include "gravity_problem.hpp"
#include "profile.hpp"

namespace {

volatile std::sig_atomic_t used = 0;
static_assert(std::atomic<std::uintptr_t>::is_always_lock_free);
std::atomic<std::uintptr_t> samples[32768]{};

void tick(int, siginfo_t *, void *frame) {
    int const index = used;
    if (index < 32768) {
        auto const &context = *static_cast<ucontext_t *>(frame);
        samples[index].store(context.uc_mcontext.gregs[REG_RIP], std::memory_order_relaxed);
        used = index + 1;
    }
}

void sample(bool on) {
    itimerval timer{};
    if (on) {
        struct sigaction action{};
        action.sa_sigaction = tick;
        action.sa_flags = SA_SIGINFO | SA_RESTART;
        sigemptyset(&action.sa_mask);
        if (sigaction(SIGPROF, &action, nullptr))
            throw std::runtime_error("sigaction");
        used = 0;
        timer.it_interval.tv_usec = 1000;
        timer.it_value = timer.it_interval;
    }
    if (setitimer(ITIMER_PROF, &timer, nullptr))
        throw std::runtime_error("setitimer");
}

void run(int n, bool periodic, bool baseline) {
    char const *name = periodic ? "periodic" : "isolated";
    auto const boundary = periodic ? gravity::Boundary::periodic : gravity::Boundary::multipole;
    gravity::Solver solver(n, 2., {.boundary = boundary, .order = 4, .method = gravity::Method::fmm});
    auto const exact = [&](int i, int j, int k) {
        double const h = 2. / n;
        std::array<double, 3> const x{
            (i + .5 - n / 2) * h, (j + .5 - n / 2) * h, (k + .5 - n / 2) * h};
        return periodic ? problems::gravityWave(x, 2., .75, 1.) :
                          problems::gravitySphere(x, .75, .75, 1.);
    };
    std::vector<double> rho(std::size_t(n) * n * n);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            for (int k = 0; k < n; ++k)
                rho[(i * n + j) * n + k] = exact(i, j, k).density;

    solver.solve(rho);    // One warm-up per grid and boundary.
    auto &t = profile::totals;
    t = {};
    if (baseline && n == 64)
        sample(true);
    auto const start = profile::now();
    solver.solve(rho);
    double const elapsed = profile::ms(start);
    if (baseline && n == 64) {
        sample(false);
        if (!used || used >= 32768)
            throw std::runtime_error("Invalid sample count");
        for (int i = 0; i < used; ++i)
            std::printf("pc,%s,%lx\n", name, static_cast<unsigned long>(samples[i].load()));
    }
    double far = 0;
    for (int d = 0; d < 16; ++d) {
        if (t.calls[d])
            std::printf("level,%s,%d,%d,%lu,%lu,%lu,%.6f\n", name, n, 2 << d,
                t.calls[d], t.packets[d], t.occupied[d], t.m2l[d]);
        far += t.m2l[d];
    }
    std::printf("phase,%s,%d,%.6f,%.6f,%.6f,%.6f,%.6f,%.6f\n",
        name, n, elapsed, t.upward, t.root, t.local, far, t.evaluate);

    // Store a row at a time. Compare every potential, including both ghost
    // layers, and compare interior forces with the continuum reference.
    char path[80];
    std::snprintf(path, sizeof(path), "%s-%d.bin", name, n);
    auto *file = std::fopen(path, baseline ? "wb" : "rb");
    if (!file)
        throw std::runtime_error("Missing baseline data");
    std::vector<double> row(n + 4), reference(n + 4);
    double delta = 0;
    long double p = 0, p0 = 0, g = 0, g0 = 0;
    auto square = [](long double x) { return x * x; };
    for (int i = -2; i < n + 2; ++i) {
        for (int j = -2; j < n + 2; ++j) {
            for (int k = -2; k < n + 2; ++k) {
                double const value = row[k + 2] = solver.potential(i, j, k);
                if (!std::isfinite(value))
                    throw std::runtime_error("Invalid field");
                if (i < 0 || j < 0 || k < 0 || i >= n || j >= n || k >= n)
                    continue;
                auto const ref = exact(i, j, k);
                auto const force = solver.acceleration(i, j, k);
                p += square(value - ref.potential);
                p0 += square(ref.potential);
                for (int d = 0; d < 3; ++d) {
                    g += square(force[d] - ref.acceleration[d]);
                    g0 += square(ref.acceleration[d]);
                }
            }
            if (baseline) {
                if (std::fwrite(row.data(), sizeof(double), row.size(), file) != row.size())
                    throw std::runtime_error("Baseline write");
            } else {
                if (std::fread(reference.data(), sizeof(double), row.size(), file) != row.size())
                    throw std::runtime_error("Baseline read");
                for (int k = 0; k < n + 4; ++k)
                    delta = std::max(delta, std::abs(row[k] - reference[k]));
            }
        }
    }
    if (std::fclose(file) || !std::isfinite(g) || delta > 1.e-11)
        throw std::runtime_error("Invalid solution or baseline file");
    std::printf("check,%s,%d,%.12Lg,%.12Lg,%.12g\n",
        name, n, std::sqrt(p / p0), std::sqrt(g / g0), delta);
    std::fflush(stdout);
}
}    // namespace

int main(int argc, char **) {
    for (int n : {16, 32, 64})
        for (bool wave : {true, false})
            run(n, wave, argc == 1);
}
