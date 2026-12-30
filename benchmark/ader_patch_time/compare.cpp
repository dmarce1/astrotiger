// Fixed periodic meshes. Time only the production synchronized-to-synchronized
// advances. Each pair starts with identical projections and alternates order.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <numbers>
#include <stdexcept>
#include <string>
#include <tuple>

#include "amr_hydro.hpp"
#include "hydro_problems.hpp"
#include "options.hpp"
#include "sod_shock_tube.hpp"

namespace {

using Mesh = amr::AderHydro;
using Step = amr::TimeStepping;
using Clock = std::chrono::steady_clock;

enum class Case { single, mixed, moving, sod, uniform };

struct Result {
    std::size_t cycles = 0, ticks = 0, updates = 0;
    double seconds = 0, drift = 0, error = 0;
};

double conservation(auto const &mesh, auto const &start) {
    auto const end = mesh.totals();
    double drift = 0;
    for (std::size_t i = 0; i < end.size(); ++i) {
        double const change = std::abs(end[i] - start[i]);
        if (!(change < 2.e-11))
            throw std::runtime_error("Conservation error in field " + std::to_string(i));
        drift = std::max(drift, change);
    }
    return drift;
}

// In the stationary mixed case the fastest coarse patch touches a
// slower, spatially finer patch at the periodic seam.
Result measure(Case test, Step step, int width, double end) {
    Mesh mesh(width, test != Case::single);
    Mesh::Layout layout;
    for (int i = 0; i < 8; ++i) {
        int const level = test != Case::single && i >= 4;
        int const n = width << level;
        layout.push_back({level, {{i * n / 8, 0}, {(i + 1) * n / 8, n}}});
    }
    mesh.reset(layout);
    constexpr double k = 2 * std::numbers::pi;
    bool const moving = test == Case::moving;
    bool const jump = test == Case::single || test == Case::mixed;
    mesh.initialize([&](auto const &x) {
        if (test == Case::sod)
            return initSodShockTube<double, 2>(x);
        if (moving)
            return problems::hydroState(1 - .94 * std::cos(k * (x[0] - .125)), .5, .25, 1.);
        return problems::hydroState(jump && x[0] < .125 ? 1. / 64 : 1., 0., 0., 1.);
    });
    auto const totals = mesh.totals();
    Result result;
    auto const begin = Clock::now();
    for (double t = 0; t < end; ++result.cycles) {
        double const dt = mesh.advance(t, end, step);
        t = Mesh::Grid::stepEndTime(t, dt, end);
        result.updates += mesh.lastCellUpdates();
        result.ticks += mesh.lastFineSteps();
    }
    result.seconds = std::chrono::duration<double>(Clock::now() - begin).count();
    result.drift = conservation(mesh, totals);
    SodSolver const sod(1, 0, 1, .125, 0, .1, Mesh::State::kGamma);
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        auto const &[level, box] = mesh.region(p);
        double const h = 1. / (width << level);
        double const sinc = std::sin(k * h / 2) / (k * h / 2);
        auto const &rho = mesh.state(p).getDensity()[0];
        for (int i = box.lowerBound(0); i < box.upperBound(0); ++i) {
            double exact = moving ?
                1 - .94 * sinc * std::cos(k * ((i + .5) * h - .125 - .5 * end)) :
                jump && p == 0 ? 1. / 64 : 1.;
            if (test == Case::sod) {
                // Average the two mirrored Riemann solutions before wave interaction.
                constexpr int samples = 512;
                exact = 0;
                for (int j = 0; j < samples; ++j) {
                    double const x = (i + (j + .5) / samples) * h;
                    exact += std::get<0>(sod(.25 - std::abs(.5 - x), end));
                }
                exact /= samples;
            }
            for (int j = box.lowerBound(1); j < box.upperBound(1); ++j)
                result.error += h * h * std::abs(rho[box.flatten({i, j})] - exact);
        }
    }
    if (!(result.error < (moving ? .01 : test == Case::sod ? .08 : 1.e-11)))
        throw std::runtime_error("Density L1 error " + std::to_string(result.error));
    return result;
}

void smoke3D() {
    amr::AderHydro3D mesh(8, 1);
    mesh.reset({{0, {{0, 0, 0}, {2, 8, 8}}}, {0, {{2, 0, 0}, {4, 8, 8}}},
        {1, {{8, 0, 0}, {16, 16, 16}}}});
    mesh.initialize([](auto const &x) {
        amr::AderHydro3D::State state;
        state.setDensity(x[0] < .25 ? 1. / 64 : 1.);
        state.setMomentum({0., 0., 0.});
        state.setEnergy(1.5);
        state.setTau(state.entropyTracer(1.5));
        return state;
    });
    auto const initial = mesh.totals();
    mesh.advance(0., 1., Step::patch);
    conservation(mesh, initial);
    if (mesh.lastFineSteps() < 2 || mesh.lastCellUpdates() <= mesh.cells() ||
        mesh.lastCellUpdates() >= mesh.cells() * mesh.lastFineSteps())
        throw std::runtime_error("Expected unequal 3D time bins");
}

}    // namespace

int main(int argc, char **argv) try {
    int const width = argc > 1 ? std::stoi(argv[1]) : 32;
    int const repeats = argc > 2 ? std::stoi(argv[2]) : 4;
    double const end = argc > 3 ? std::stod(argv[3]) : .012;
    if (argc > 4 || width < 16 || width > 16384 || width % 16 || repeats < 1 || !(end > 0 && end <= .08))
        throw std::invalid_argument("Expected [width multiple of 16] [positive repeats] [0 < end <= .08]");
    globalOptions.amr.parallel = false;
    globalOptions.hydro.integrator = "ader";
    smoke3D();
    std::puts("case,width,end,pair,position,method,cycles,ticks,updates,seconds,max_drift,density_l1");
    constexpr std::array names{"single", "mixed", "moving", "sod", "uniform"};
    for (auto test : {Case::single, Case::mixed, Case::moving, Case::sod, Case::uniform}) {
        std::array<Result, 2> warm;
        for (int pair = 0; pair <= repeats; ++pair) {
            for (int position = 0; position < 2; ++position) {
                int const i = position ^ (pair & 1);
                auto const r = measure(test, i ? Step::patch : Step::subcycle, width, end);
                if (!pair) {
                    warm[i] = r;
                    continue;
                }
                auto const &w = warm[i];
                if (r.updates != w.updates || r.ticks != w.ticks || r.cycles != w.cycles ||
                    r.error != w.error || r.drift != w.drift)
                    throw std::runtime_error("Non-reproducible work or result");
                std::printf("%s,%d,%.17g,%d,%d,%s,%zu,%zu,%zu,%.9g,%.12g,%.12g\n",
                    names[int(test)], width, end, pair, position, i ? "patch" : "level",
                    r.cycles, r.ticks, r.updates, r.seconds, r.drift, r.error);
            }
            if (test == Case::single && end >= .012 && (warm[1].ticks <= warm[1].cycles ||
                warm[1].updates >= warm[0].updates))
                throw std::runtime_error("Expected same-level subcycling and fewer cell updates");
        }
    }
    return 0;
} catch (std::exception const &e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
}
