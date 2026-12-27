// Build this same driver against each checkout. See README.md.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "constants.hpp"
#include "dark_matter_detail.hpp"
#include "opacities.hpp"

namespace {

using dark_matter::Particle;
using dark_matter::Vector;
using Clock = std::chrono::steady_clock;

void emit(double x) {
    std::cout.write(reinterpret_cast<char const *>(&x), sizeof(x));
}

void emit(Vector const &x) {
    for (double v : x)
        emit(v);
}

void measure(std::string const &name, int calls, auto run) {
    auto const start = Clock::now();
    double const signature = run();
    auto const ns = std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - start);
    if (!std::isfinite(signature))
        throw std::runtime_error(name);
    std::cout << name << ',' << calls << ',' << ns.count() << ',' << std::hexfloat << signature
              << '\n';
}

std::vector<Particle> particles(int count) {
    std::mt19937 gen(513);
    auto uniform = [&] { return gen() * 0x1p-32; };
    std::vector<Particle> bodies(count);
    for (auto &p : bodies) {
        for (int d = 0; d < 3; ++d) {
            p.position[d] = uniform();
            p.momentum[d] = (uniform() - .5) * .1;
        }
        p.mass = (.5 + uniform()) / count;
    }
    bodies[0].position = {0., std::nextafter(1., 0.), .5};
    bodies[1].position = {0., 0., 0.};
    return bodies;
}

void gather(gravity::Options options, int n, bool check) {
    gravity::Solver field(n, 1., options);
    auto rho = options.hermiteDegree ? field.hermiteSources() : field.scalarSource();
    for (std::size_t i = 0; i < rho.size(); ++i)
        rho[i] = std::sin(.19 * i) + std::cos(.034 * i);
    field.solve(rho);
    dark_matter::detail::Cloud const cloud(n, 1., field);
    int const count = check ? 8192 : 131072;
    auto bodies = particles(count);
    auto const order = std::to_string(options.order);
    if (check) {
        for (auto const &p : bodies)
            emit(cloud.acceleration(field, p.position));
        return;
    }

    // Single-cell control for users of the same finite differences.
    measure("cell" + order, n * n * n * 8, [&] {
        double sum = 0;
        for (int r = 0; r < 8; ++r)
            for (int i = 0; i < n; ++i)
                for (int j = 0; j < n; ++j)
                    for (int k = 0; k < n; ++k) {
                        auto const g = field.acceleration(i, j, k);
                        sum += g[0] + g[1] + g[2];
                    }
        return sum;
    });
    auto const sample = [&] {
        double sum = 0;
        for (auto const &p : bodies) {
            auto const g = cloud.acceleration(field, p.position);
            sum += g[0] + g[1] + g[2];
        }
        return sum;
    };
    measure("cic" + order, count, sample);
    auto const cell = [n](Particle const &p) {
        auto const &x = p.position;
        return (int(n * x[0]) * n + int(n * x[1])) * n + int(n * x[2]);
    };
    std::ranges::sort(bodies, {}, cell);
    measure("ordered" + order, count, sample);
}

void leapfrog(int order, bool check) {
    auto bodies = particles(16384);
    dark_matter::Evolution run(bodies, 16, 1., 1., order);
    cosmology::ScaleFactor const model{.initial = .6, .hubbleConstant = .7};
    auto state = model.at(0.);
    constexpr int steps = 5;
    auto advance = [&] {
        double elapsed = 0;
        for (int step = 0; step < steps; ++step) {
            elapsed += run.advance(model, state, .003);
            if (check) {
                for (double x : {elapsed, state.a, state.adot, run.residual(), run.potentialEnergy()})
                    emit(x);
                for (auto const &p : bodies) {
                    emit(p.position);
                    emit(p.momentum);
                    emit(p.mass);
                }
            }
        }
        return elapsed + bodies.back().position[0] + bodies[0].momentum[2] + run.residual();
    };
    if (check)
        advance();
    else
        measure("leapfrog" + std::to_string(order), steps, advance);
}

// Reuse the native coordinates for coverage only. The old and new
// production libraries do all searching, hole checks and interpolation.
struct TopsRow {
    double logT;
    int first, last, offset;
};
constexpr auto missing = std::numeric_limits<std::int32_t>::min();
#include "tops/grid.inc"

void checkTables() {
    auto const check = [](double t, double r) {
        double const T = std::pow(10., t), rho = std::pow(10., r);
        for (double x : {0., .6, .7})
            for (auto lookup : {topsPlanck, topsScattering}) {
                try {
                    emit(lookup(rho, T, x, x == 0 ? 0. : x == .6 ? .015 : .02));
                } catch (std::out_of_range const &e) {
                    emit(-1.);
                    std::string_view const reason = e.what();
                    std::cout.write(reason.data(), reason.size() + 1);
                }
            }
    };
    for (auto row : temperatures)
        for (double r : logDensities) {
            check(row.logT, r);
            for (double delta : {-4.e-12, -2.e-12, 2.e-12, 4.e-12}) {
                check(row.logT, r + delta);
                check(row.logT + delta, r);
            }
            check(row.logT, std::floor(2 * r) * .5);
        }
    for (int i = 239; i <= 566; ++i)
        for (double delta : {-1.e-14, 0., 1.e-14})
            check(i / 64. + delta, -3.);
    for (double x : {-300., 300.}) {
        check(x, -3.);
        check(6., x);
    }
}

void tables(bool check) {
    struct Input {
        double rho, code, T;
    };
    setLengthScale(1.);
    std::mt19937 gen(701);
    auto uniform = [&] { return gen() * 0x1p-32; };
    constexpr int count = 131072;
    std::vector<Input> states(count);
    for (auto &s : states) {
        double const t = 5.5 + uniform() * 1.3;
        s.rho = std::pow(10., -5. + 3. * uniform() + 3. * (t - 6.));
        s.code = s.rho / getUnits().code2g();
        s.T = std::pow(10., t);
    }
    if (check) {
        for (auto s : states) {
            auto const o = opalOpacities(s.code, s.T, .7, .02);
            emit(Vector{o.kappa, o.chi, o.scattering});
        }
        checkTables();
        return;
    }
    auto const planck = [&] {
        double sum = 0;
        for (auto s : states)
            sum += topsPlanck(s.rho, s.T, .7, .02);
        return sum;
    };
    auto const both = [&] {
        double sum = 0;
        for (auto s : states) {
            auto const o = opalOpacities(s.code, s.T, .7, .02);
            sum += o.kappa + o.chi + o.scattering;
        }
        return sum;
    };
    measure("planck", count, planck);
    measure("combined", count, both);
    std::ranges::sort(states, {}, &Input::rho);
    measure("planck_sorted", count, planck);
    measure("combined_sorted", count, both);
}

}    // namespace

int main(int argc, char **argv) {
    if (argc != 2)
        return 2;
    if (std::string_view(argv[1]) == "--tables") {
        tables(false);
        return 0;
    }
    bool const check = std::string_view(argv[1]) == "--check";
    if (!check && std::string_view(argv[1]) != "--time")
        return 2;
    for (int order : {2, 4}) {
        gravity::Options const options{.boundary = gravity::Boundary::periodic, .order = order};
        if (check)
            gather(options, 8, true);
        gather(options, 32, check);
        leapfrog(order, check);
    }
    if (check) {
        gather({.boundary = gravity::Boundary::periodic, .order = 4, .hermiteDegree = 1}, 8, true);
        gather({.boundary = gravity::Boundary::periodic, .order = 4, .method = gravity::Method::fmm,
            .fmm = {.smooth = true}}, 8, true);
    }
    tables(check);
    return std::cout ? 0 : 1;
}
