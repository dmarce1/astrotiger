// Compile this driver unchanged against each revision. See README.md.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <iostream>
#include <limits>
#include <numeric>
#include <random>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

#include "physical_constants.hpp"
#include "abel_modern.hpp"
#include "dark_matter_detail.hpp"

namespace {

using dark_matter::Particle;
using Clock = std::chrono::steady_clock;

void emit(double x) {
    std::cout.write(reinterpret_cast<char const *>(&x), sizeof(x));
}

void emitRange(auto const &values) {
    for (double x : values)
        emit(x);
}

void exercise(bool check, std::string const &name, int count, auto run) {
    if (check) {
        emit(run());
        return;
    }
    auto const start = Clock::now();
    double const signature = run();
    auto const ns = std::chrono::duration_cast<std::chrono::nanoseconds>(Clock::now() - start);
    if (!std::isfinite(signature))
        throw std::runtime_error(name);
    std::cout << name << ',' << count << ',' << ns.count() << ',' << std::hexfloat << signature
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

void deposit(bool check, int planes) {
    constexpr int n = 32;
    int const count = check ? 4096 : 524288;
    auto bodies = particles(count);
    if (planes != n) {
        // Simulate routed particles, including straddlers on both slab faces.
        dark_matter::detail::Cloud const cloud(n, 1.);
        std::erase_if(bodies, [&](Particle const &p) {
            auto const c = cloud.stencil(p.position);
            return c.index[0][0] >= planes && c.index[0][1] >= planes;
        });
    }
    std::vector<double> rho(planes * n * n, .125);
    exercise(check, "slab" + std::to_string(planes), int(bodies.size()), [&] {
        double const peak =
            dark_matter::detail::depositPlanes(bodies, rho, n, 1., 0, planes);
        if (check)
            emitRange(rho);
        return peak + std::accumulate(rho.begin(), rho.end(), 0.);
    });
}

void forces(bool check, int order, bool axes) {
    constexpr int n = 32;
    gravity::Solver field(n, 1., {.boundary = gravity::Boundary::periodic,
        .order = order, .method = gravity::Method::fft});
    auto rho = field.scalarSource();
    for (std::size_t i = 0; i < rho.size(); ++i)
        rho[i] = std::sin(.19 * i) + std::cos(.034 * i);
    field.solve(rho);
    dark_matter::detail::Cloud const cloud(n, 1., field);
    int const count = check ? 8192 : 131072;
    // Keep the original case names. The extended run adds the other
    // planes, all three edges and an interleaved mix of all supports.
    constexpr char const *suffix[]{"0", "1", "y", "xy", "z", "xz", "yz", "3", "mix"};
    for (int mask : {0, 1, 7, 2, 4, 3, 5, 6, 8}) {
        if (!axes && mask == 2)
            break;
        auto bodies = particles(count);
        for (int i = 0; i < count; ++i) {
            int const aligned = mask == 8 ? i % 8 : mask;
            auto &x = bodies[i].position;
            for (int d = 0; d < 3; ++d)
                if (aligned & (1 << d))
                    x[d] = (std::floor(n * x[d]) + .5) / n;
        }
        auto const name = "force" + std::to_string(order) + "_" + suffix[mask];
        exercise(check, name, count, [&] {
            double sum = 0.;
            for (auto const &p : bodies) {
                auto const g = cloud.acceleration(field, p.position);
                if (check)
                    emitRange(g);
                sum += g[0] + g[1] + g[2];
            }
            return sum;
        });
    }
}

void leapfrog(bool check, int count) {
    constexpr int steps = 6, n = 32;
    auto bodies = particles(count);
    dark_matter::Evolution run(bodies, n, 1., 1., 4, gravity::Method::fft);
    cosmology::ScaleFactor const model{.initial = .6, .hubbleConstant = .7};
    auto state = model.at(0.);
    exercise(check, "step" + std::to_string(count), steps, [&] {
        double elapsed = 0;
        for (int step = 0; step < steps; ++step) {
            elapsed += run.advance(model, state, .003);
            if (check) {
                for (double x : {elapsed, state.a, state.adot, run.residual(), run.potentialEnergy()})
                    emit(x);
                for (auto const &p : bodies) {
                    emitRange(p.position);
                    emitRange(p.momentum);
                    emit(p.mass);
                }
            }
        }
        return elapsed + bodies.back().position[0] + bodies[0].momentum[2] + run.residual();
    });
}

using Gas = abel::modern::Densities;

Gas gas() {
    Gas n{};
    n[abel::H] = 99.78;
    n[abel::Hp] = n[abel::electron] = .02;
    n[abel::H2] = .1;
    n[abel::He] = 7.9;
    n[abel::modern::D] = .0025;
    n[abel::modern::HD] = 1.e-8;
    return n;
}

void checkRates() {
    auto const test = [](double t) {
        for (double density : {0., 1.e-10, 1., 1.e9, 1.e12}) {
            Gas n = gas();
            n[abel::H] = density;
            abel::Environment uv{};
            uv.photo[7] = 2.e-12;
            uv.heating[3] = 1.6e-24;
            uv.shieldingLength = 1.e20;
            emitRange(abel::rates(t).collision);
            auto const k = abel::modern::shieldedRates(t, n, uv);
            emitRange(k.base.collision);
            emitRange(k.base.photo);
            emitRange(k.deuterium);
            for (double x : {k.hdDissociation, k.threeH, k.threeH2, k.ionizeH, k.ionizeHe})
                emit(x);
            auto const q = abel::modern::thermalRates(n, t, uv);
            auto const &b = q.base;
            for (double x : {b.excitation, b.ionization, b.recombination, b.bremsstrahlung,
                     b.compton, b.lines, b.formation, b.dissociation, b.detachment, b.photoheating,
                     q.hdLines, q.exchange, q.formationHeating, q.collisionInduced, q.net()})
                emit(x);
        }
    };
    for (int i = 0; i <= 4096; ++i)
        test(std::pow(10., i / 512.));
    for (double t : {5., 10., 15., 20., 30., 40., 50., 100., 250., 500., 617., 1500., 1800.,
             2000., 3000., 3300., 4000., 6000., 8000., 10000., 15000., 20000., 30000., 32000.,
             45000., 60000., 64000., 90000., 1.e5, 2.e5, 9.e5, 1.e6, 1.1e6}) {
        test(t);
        test(std::nextafter(t, 0.));
        test(std::nextafter(t, 1.e8));
        test(t * .99);
        test(t * 1.01);
    }
}

void chemistryCases(bool check) {
    if (check)
        checkRates();
    auto const n = gas();
    for (int scale : {10, 3000, 1000000}) {
        int const samples = check ? 128 : 16384;
        exercise(check, "rates" + std::to_string(scale), samples, [&] {
            double sum = 0.;
            for (int i = 0; i < samples; ++i) {
                double const t = scale * (1. + 3. * i / samples);
                auto const k = abel::modern::rates(t, n);
                sum += k.base.collision[6] + k.base.collision[12] + k.deuterium[1];
            }
            return sum;
        });
    }
    int const cells = check ? 48 : 1024;
    exercise(check, "thermal", cells, [&] {
        double sum = 0.;
        for (int i = 0; i < cells; ++i) {
            auto work = n;
            double const t = 200. + (i % 24) * 250.;
            double u = 1.5 * PhysicalConstants::boltzmann<double>() * t * std::accumulate(n.begin(), n.end(), 0.);
            abel::modern::advanceThermal(work, u, 5. / 3., 1.e6);
            if (check) {
                emitRange(work);
                emit(u);
            }
            sum += u;
        }
        return sum;
    });
}

}    // namespace

int main(int argc, char **argv) {
    bool const axes = argc == 3 && std::string_view(argv[2]) == "--axes";
    if (argc != 2 && !axes)
        return 2;
    bool const check = std::string_view(argv[1]) == "--check";
    if (!check && std::string_view(argv[1]) != "--time")
        return 2;
    for (int planes : {32, 7, 1})
        deposit(check, planes);
    for (int order : {2, 4, 6})
        forces(check, order, axes);
    for (int count : {8192, 32768})
        leapfrog(check, count);
    chemistryCases(check);
    return std::cout ? 0 : 1;
}
