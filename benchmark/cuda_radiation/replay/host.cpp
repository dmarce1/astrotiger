#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <numbers>
#include <stdexcept>
#include <string_view>

#include "cuda_backend.hpp"
#include "cuda_hydro.hpp"
#include "cuda_radiation.hpp"
#include "hyper_subgrid.hpp"
#include "radiation_state.hpp"
#include "scattering.hpp"

namespace {
using Clock = std::chrono::steady_clock;
using RK = ImexTransport<3>;

template <int D, int width>
void run(double depth, int steps, bool shorten, int repeats, std::ofstream &dump) {
    constexpr int count = width * width * (D == 2 ? 1 : width);
    constexpr bool diffusion = D == 3 && width == 16;
    double const dt = diffusion ? .8 / (std::numbers::sqrt3 * width * 5) : .02 / width;
    double last = shorten ? dt / 2 : dt;
    if (diffusion && shorten) {
        double t = 0.;
        for (int k = 1; k < steps; ++k)
            t += dt;
        last = .05 - t;
    }
    std::size_t const bytes = count * sizeof(astro_cuda::RadiationModes<D>);
    double us = 0.;
    for (int r = 0; r < repeats; ++r) {
        astro_cuda::ScopedMode const cpu(astro_cuda::Mode::cpu);
        HyperSubgrid<double, D, width, 3, RK, RadiationState> grid;
        if constexpr (diffusion) {
            problems::diffusion::initialize(grid, depth * width);
        } else {
            grid.initialize([](auto const &x) {
                std::array<double, D + 1> u{};
                u[D] = 1.;
                for (int d = 0; d < D; ++d) {
                    u[d] = .02 * std::sin(5 * x[d] + d);
                    u[D] += .02 * std::cos(6 * x[d] + d);
                }
                return RadiationState<double, D>(u);
            });
        }
        astro_cuda::ScopedMode const gpu(astro_cuda::Mode::gpu);
        auto const before = astro_cuda::transfers();
        auto const stages = astro_cuda::radiationSteps();
        auto const tic = Clock::now();
        bool const accepted = grid.tryCudaScattering(dt, depth * width, depth, steps, last);
        us += std::chrono::duration<double, std::micro>(Clock::now() - tic).count();
        auto const after = astro_cuda::transfers();
        if (!accepted || astro_cuda::radiationSteps() - stages != std::size_t(4 * steps) ||
            after.uploads - before.uploads != 2 || after.downloads - before.downloads != 2 ||
            after.bytesToDevice - before.bytesToDevice != bytes + sizeof(astro_cuda::hydro::Basis<D>) ||
            after.bytesToHost - before.bytesToHost != bytes + sizeof(int))
            throw std::runtime_error("unexpected fallback, transfer or stage count");
        if (dump.is_open()) {
            for (int f = 0; f <= D; ++f)
                for (int m = 0; m < astro_cuda::RadiationModes<D>::modes; ++m)
                    for (int i = 0; i < count; ++i) {
                        double const v = grid.state()[f][m][i];
                        if (!std::isfinite(v))
                            throw std::runtime_error("nonfinite output");
                        dump.write(reinterpret_cast<char const *>(&v), sizeof(v));
                    }
        }
    }
    std::printf("%d,%d,%.0f,%d,%d,%d,%.6f,%zu,%zu\n", D, width, depth, steps, shorten, repeats,
        us / repeats, bytes + sizeof(astro_cuda::hydro::Basis<D>), bytes + sizeof(int));
}

}    // namespace

int main(int argc, char **argv) {
    if (!astro_cuda::available())
        throw std::runtime_error("missing CUDA device");
    std::ofstream dump;
    if (argc > 1) {
        dump.exceptions(std::ios::failbit | std::ios::badbit);
        dump.open(argv[1], std::ios::binary);
    }
    std::puts("D,width,depth,steps,shortened,repeats,us,up_bytes,down_bytes");
    // The non-replayed call initializes the device for each process.
    run<2, 5>(0., 1, false, 1, dump);
    if (dump.is_open()) {
        for (int k : {2, 3, 4, 5})
            for (bool shortStep : {false, true})
                run<2, 5>(8., k, shortStep, 1, dump);
    }
    for (double depth : {0., 8.}) {
        run<2, 5>(depth, 9, true, 6, dump);
        run<2, 5>(depth, 64, false, 3, dump);
        run<2, 5>(depth, 512, true, 1, dump);
        run<2, 16>(depth, 64, false, 1, dump);
        run<3, 5>(depth, 64, true, 1, dump);
    }
    run<3, 16>(1.e4, 9, true, 1, dump);
    if (dump.is_open())
        dump.close();
}
