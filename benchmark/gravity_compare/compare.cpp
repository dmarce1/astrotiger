// Compare the production CPU potential solvers against the same continuum fields.
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <exception>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include "gravity.hpp"
#include "gravity_problem.hpp"

namespace {

using Clock = std::chrono::steady_clock;
using gravity::Boundary;
using gravity::Method;
constexpr double length = 2, mass = .75, G = 1;

struct Problem {
    int n;
    bool periodic;
    std::vector<double> rho;

    Problem(int width, bool wave)
      : n(width)
      , periodic(wave)
      , rho(std::size_t(n) * n * n) {
        std::size_t p = 0;
        each([&](int i, int j, int k) { rho[p++] = exact(i, j, k).density; });
    }

    void each(auto const &visit) const {
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < n; ++k)
                    visit(i, j, k);
    }

    problems::GravitySample exact(int i, int j, int k) const {
        double const h = length / n;
        std::array<double, 3> const x{
            (i + .5 - n / 2) * h, (j + .5 - n / 2) * h, (k + .5 - n / 2) * h};
        return periodic ? problems::gravityWave(x, length, mass, G) :
                          problems::gravitySphere(x, .375 * length, mass, G);
    }
};

struct Error {
    long double difference = 0, reference = 0;

    void add(double actual, long double expected) {
        long double const delta = actual - expected;
        difference += delta * delta;
        reference += expected * expected;
    }

    double relative() const {
        double const value = std::sqrt(difference / reference);
        if (!std::isfinite(value))
            throw std::runtime_error("Invalid relative L2 error");
        return value;
    }
};

double milliseconds(Clock::time_point start, bool timed) {
    if (!timed)
        return 0;
    return std::chrono::duration<double, std::milli>(Clock::now() - start).count();
}

struct Trial {
    char const *name;
    std::unique_ptr<gravity::Solver> solver;
    double setup, first, phi, g;
    gravity::Result stats;

    Trial(Problem const &problem, int order, Method method, Boundary boundary,
        char const *label, bool timed)
      : name(label) {
        gravity::Options const options{.boundary = boundary, .order = order,
            .gravitationalConstant = G, .degree = 4, .tolerance = 1.e-10, .method = method};
        auto const start = timed ? Clock::now() : Clock::time_point{};
        solver = std::make_unique<gravity::Solver>(problem.n, length, options);
        setup = milliseconds(start, timed);
        // Warm up the tables and plans. Check the answer outside the timer.
        auto const ready = timed ? Clock::now() : Clock::time_point{};
        stats = solver->solve(problem.rho);
        first = milliseconds(ready, timed);
        if (stats.outsideExpansion)
            throw std::runtime_error("Mass outside the exterior expansion");
        Error potential, acceleration;
        problem.each([&](int i, int j, int k) {
            auto const ref = problem.exact(i, j, k);
            potential.add(solver->potential(i, j, k), ref.potential);
            auto const force = solver->acceleration(i, j, k);
            for (int d = 0; d < 3; ++d)
                acceleration.add(force[d], ref.acceleration[d]);
        });
        phi = potential.relative();
        g = acceleration.relative();
    }

    void sample(Problem const &problem, int order, int round, int position, int batch) {
        double elapsed = 0;
        if (batch) {
            auto const start = Clock::now();
            for (int i = 0; i < batch; ++i)
                solver->solve(problem.rho);
            elapsed = milliseconds(start, true) / batch;
        }
        std::printf("%s,%d,%d,%s,%d,%d,%d,%.9g,%.9g,%.9g,%.16g,%.16g,%d,%d,%.10g,%.10g\n",
            problem.periodic ? "periodic" : "isolated", problem.n, order, name, round,
            position, batch, elapsed, setup, first, phi, g, stats.screening.cycles,
            stats.final.cycles, stats.screening.relativeResidual, stats.final.relativeResidual);
        std::fflush(stdout);
    }
};

void compare(Problem const &problem, int order, int repeats) {
    bool const timed = repeats > 0;
    auto const boundary = problem.periodic ? Boundary::periodic : Boundary::multipole;
    std::vector<Trial> cases;
    cases.reserve(3);
    cases.emplace_back(problem, order, Method::fmm, boundary, "fmm", timed);
    cases.emplace_back(problem, order, Method::multigrid, boundary,
        problem.periodic ? "mg" : "mg_multipole", timed);
    if (!problem.periodic)
        cases.emplace_back(problem, order, Method::multigrid, Boundary::james, "mg_james", timed);
    int const count = int(cases.size());
    int const batch = timed ? (problem.n == 8 ? 16 : problem.n == 16 ? 2 : 1) : 0;
    // Rotate the first solver to balance order effects over six rounds.
    for (int round = 0; round < std::max(1, repeats); ++round)
        for (int i = 0; i < count; ++i)
            cases[(round + i) % count].sample(problem, order, round + 1, i + 1, batch);
}

}    // namespace

int main(int argc, char **argv) {
    try {
        if (argc < 4)
            throw std::invalid_argument("Usage: compare REPEATS ORDER WIDTH... (0 repeats checks only)");
        int const repeats = std::stoi(argv[1]), order = std::stoi(argv[2]);
        if (repeats < 0 || (order != 2 && order != 4))
            throw std::invalid_argument("Expected nonnegative repeats and order 2 or 4");
        std::puts("boundary,n,order,method,round,position,batch,solve_ms,setup_ms,first_ms,"
                  "phi_l2,g_l2,screen_cycles,cycles,screen_residual,residual");
        for (int i = 3; i < argc; ++i) {
            int const n = std::stoi(argv[i]);
            if (n < 4 || !std::has_single_bit(unsigned(n)) ||
                std::size_t(n) > std::vector<double>().max_size() / n / n)
                throw std::invalid_argument("Expected a power-of-two width of at least four");
            for (bool wave : {true, false})
                compare(Problem(n, wave), order, repeats);
        }
    } catch (std::exception const &e) {
        std::fprintf(stderr, "%s\n", e.what());
        return 1;
    }
}
