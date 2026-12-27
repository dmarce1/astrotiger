// Compile this same client against both versions of the resident CUDA backend.
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "amr_gravity.hpp"
#include "cuda_backend.hpp"
#include "cuda_hydro.hpp"

namespace {

namespace h = astro_cuda::hydro;
using Mode = amr::TimeStepping;
using State = h::Modes<3, false>;
using Device = h::Device<3, false>;
using Clock = std::chrono::steady_clock;

void require(bool ok, char const *name) {
    if (!ok) throw std::runtime_error(name);
}

// In check mode compare the output files directly, including every clock and
// solution coefficient. No file I/O or timer calls in a measured rate loop.
void save(double x) {
    require(std::isfinite(x), "Nonfinite result");
    require(std::fwrite(&x, sizeof(x), 1, stdout) == 1, "Writing output");
}

void checkBytes(astro_cuda::Transfers before, int calls) {
    auto const after = astro_cuda::transfers();
    require(after.uploads == before.uploads && after.bytesToDevice == before.bytesToDevice &&
        after.downloads - before.downloads == std::size_t(calls) &&
        after.bytesToHost - before.bytesToHost == calls * sizeof(double), "Transfer count");
}

void direct(int n) {
    std::vector<h::Cell<3>> cells(n);
    std::vector<State> u(n);
    for (int i = 0; i < n; ++i) {
        cells[i].rotationSlot = 1;
        cells[i].h = 1. / 8;
        u[i].value[3][0] = u[i].value[5][0] = 1;
        u[i].value[4][0] = .5;
    }
    if (n >= 3) {
        // Unit sound speed, with a different winner at each of three levels.
        for (int d = 0; d < 3; ++d) {
            int const i = d == 0 ? 0 : d == 1 ? n / 2 : n - 1;
            cells[i].rotationSlot = d + 1;
            cells[i].h = 1. / (8 << d);
            double const p = 4 + 2 * d;
            u[i].value[d][0] = p;
            u[i].value[4][0] += .5 * p * p;
        }
    }
    auto dev = Device::create(h::basis<3>(), cells.data(), n, {2., .001, {}, false, true});
    auto const upload = [&] { dev->sync(u.data(), nullptr, 0, 0, -1); };
    auto const verify = [&] {
        auto const before = astro_cuda::transfers();
        for (int s : {-1, 1}) {
            double const value = dev->eulerRate(n, s);
            require(value == (n < 3 ? 24 : s == 1 ? 168 : 440), "Directional or level maximum");
            save(value);
        }
        checkBytes(before, 2);
    };
    upload();
    verify();
    if (n != 2051 && n != 3) return;
    double const nan = std::numeric_limits<double>::quiet_NaN();
    double const inf = std::numeric_limits<double>::infinity();
    for (int f : {0, 3, 4, 5}) {
        auto &mean = u.back().value[f][0];
        double const old = mean;
        for (double x : {nan, -inf, inf, 0., -1.}) {
            if (!f && std::isfinite(x)) continue;
            mean = x;
            upload();
            for (int s : {-1, 1}) {
                save(dev->eulerRate(n - 1, s));
                bool rejected = false;
                double value = 0;
                auto const before = astro_cuda::transfers();
                try {
                    value = dev->eulerRate(n, s);
                } catch (std::domain_error const &) {
                    rejected = true;
                }
                checkBytes(before, 1);
                // The original >0 predicate accepts +inf in a mean when
                // the recovered speeds stay finite. Record that decision too.
                require(rejected || (f && x == inf), "Invalid mean or speed accepted");
                save(rejected ? -1. : value);
                if (n == 3 && x == inf && s < 0)
                    std::fprintf(stderr, "+inf field %d rejected %d\n", f, int(rejected));
            }
        }
        mean = old;
    }
    upload();
    verify();
}

void rates(int n, bool timing) {
    std::vector<h::Cell<3>> cells(n);
    std::vector<State> u(n);
    for (int i = 0; i < n; ++i) {
        auto &a = u[i].value;
        int const level = (i / 41) % 3;
        cells[i].rotationSlot = level;
        cells[i].h = 1. / (17 << level);
        a[3][0] = .85 + (i % 37) * .012;
        a[4][0] = i % 31 ? 1.75 : .001;
        a[5][0] = 1.07;
        for (int d = 0; d < 3; ++d) {
            a[d][0] = .031 * ((i * (19 + d)) % 27 - 13);
            a[d][1 + d] = i % 2 ? -.027 : .018;
        }
    }
    auto dev = Device::create(h::basis<3>(), cells.data(), n, {1.4, .001, {}, false, true});
    dev->sync(u.data(), nullptr, 0, 0, -1);
    for (int s : {-1, 0}) {
        auto const before = astro_cuda::transfers();
        double const first = dev->eulerRate(n, s);
        int const reps = timing ? (n <= 1296 ? 48 : n <= 4096 ? 24 : 4) : 1;
        double last = 0;
        auto const start = timing ? Clock::now() : Clock::time_point{};
        for (int k = 0; k < reps; ++k) last = dev->eulerRate(n, s);
        if (timing) {
            double const us = std::chrono::duration<double, std::micro>(Clock::now() - start).count();
            std::printf("rate,%d,%d,%d,%.9f\n", n, s, reps, us / reps);
        } else {
            save(first);
        }
        checkBytes(before, reps + 1);
        require(first == last, "Unstable rate");
    }
}

template <typename Mesh>
void cycles(char const *clock, Mode mode, bool timing) {
    Mesh mesh(4, 2, amr::LayoutMode::patch, 2);
    mesh.reset({{1, {{2, 0, 0}, {4, 8, 8}}}, {2, {{8, 0, 0}, {12, 16, 16}}},
        {0, {{0, 0, 0}, {1, 4, 4}}}, {1, {{6, 0, 0}, {8, 8, 8}}}});
    mesh.initialize([](auto const &x) {
        using Gas = typename Mesh::State;
        double const rho = 1. + .1 * std::cos(6 * x[0] + 7 * x[1] + x[2]);
        return Gas({.01 * x[1], .02 * x[2], .03 * x[0], rho, 1.6, Gas::entropyTracer(1.5)});
    });
    amr::PeriodicGravity gravity(mesh, 3., .7);
    require(gravity.resident(), "Resident CUDA backend required");
    double time = 0;
    for (int i = 0; i < 2; ++i) {
        auto const start = timing ? Clock::now() : Clock::time_point{};
        auto const r = gravity.advanceBatch(time, 1., 2, mode);
        if (timing && i) {
            double const us = std::chrono::duration<double, std::micro>(Clock::now() - start).count();
            std::printf("%s,%zu,%d,2,%.9f\n", clock, std::size_t(mesh.cells()),
                mode == Mode::subcycle ? 0 : -1, us / 2);
        }
        require(r.cycles == 2 && r.time > time && r.time < 1. &&
            r.fineSteps == (mode == Mode::subcycle ? 8u : 2u), "Unexpected clock");
        time = r.time;
        if (!timing) {
            save(time);
            save(r.finalPotential);
            for (std::size_t p = 0; p < mesh.size(); ++p) {
                auto const &state = mesh.state(p);
                for (std::size_t f = 0; f < state.size(); ++f)
                    for (std::size_t m = 0; m < state[f].size(); ++m)
                        for (std::size_t i = 0; i < state[f][m].size(); ++i)
                            save(state[f][m][i]);
            }
        }
    }
}

}    // namespace

int main(int argc, char **argv) {
    bool const timing = argc == 2 && std::string_view(argv[1]) == "--time";
    require(timing || argc == 1, "Use --time or redirect check output to a binary file");
    astro_cuda::ScopedMode const gpu(astro_cuda::Mode::gpu);
    if (!timing)
        for (int n : {1, 2, 3, 31, 32, 33, 63, 64, 65, 127, 128, 129, 1023, 1024,
                1025, 2048, 2049, 2051, 4099, 8193}) direct(n);
    for (int n : {216, 1296, 4096, 32771, 65536}) rates(n, timing);
    for (auto mode : {Mode::synchronized, Mode::subcycle}) {
        cycles<amr::Hydro3D>("rk", mode, timing);
        cycles<amr::AderHydro3D>("ader", mode, timing);
    }
    return std::fflush(stdout) == 0 ? 0 : 1;
}
