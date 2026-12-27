#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "cuda_backend.hpp"
#include "cuda_hydro.hpp"
#include "cuda_radiation.hpp"
#include "hyper_subgrid.hpp"
#include "radiation_state.hpp"

namespace astro_cuda {
constexpr int probeDim = ENDPOINT_DIM;
void endpointKernel(hydro::Basis<probeDim> const &, RadiationModes<probeDim> const *,
    RadiationModes<probeDim> *, int, double, int, int, double, double, double);
}

namespace {
using Clock = std::chrono::steady_clock;
using RK = ImexTransport<3>;

template <int D, int width>
void run(double depth, int repeats, std::ofstream &dump) {
    using Grid = HyperSubgrid<double, D, width, 3, RK, RadiationState>;
    using Cell = astro_cuda::RadiationModes<D>;
    constexpr int count = width * width * (D == 2 ? 1 : width);
    constexpr double dt = .02 / width;
    astro_cuda::ScopedMode const host(astro_cuda::Mode::cpu);
    Grid grid;
    grid.initialize([](auto const &x) {
        std::array<double, D + 1> u{};
        u[D] = 1.;
        for (int d = 0; d < D; ++d) {
            u[d] = .07 * std::sin(5 * x[d] + d) + .01 * x[(d + 1) % D];
            u[D] += .02 * std::cos(6 * x[d] + d);
        }
        return RadiationState<double, D>(u);
    });
    grid.beginStep();
    constexpr bool probe = D == ENDPOINT_DIM;
    std::vector<Cell> input(probe ? count : 0);
    std::vector<Cell> output(dump.is_open() ? (probe ? 2 : 1) * count : 0);
    auto const pack = [&](auto const &modes, auto &target) {
        for (int i = 0; i < count; ++i)
            for (int f = 0; f <= D; ++f)
                for (int j = 0; j < Cell::modes; ++j)
                    target[i].value[f][j] = modes[f][j][i];
    };
    auto const save = [&](int rows = 1) {
        if (dump.is_open())
            dump.write(reinterpret_cast<char const *>(output.data()), rows * count * sizeof(Cell));
    };
    astro_cuda::ScopedMode const device(astro_cuda::Mode::gpu);
    constexpr int launches = D == 3 ? (width == 5 ? 16 : 3) : (width == 16 ? 24 : 4);
    if constexpr (probe) {
        pack(grid.state(), input);
        double const weight = RK::a(1, 0);
        for (int resident = 0; resident < 2; ++resident) {
            astro_cuda::endpointKernel(astro_cuda::hydro::basis<D>(), input.data(), dump.is_open() ? output.data() : nullptr,
                width, depth, launches * repeats, resident, weight,
                RK::implicitA(1, 1), RK::implicitA(1, 0) - weight);
            save(resident ? 2 : 1);
        }
    }
    auto const step = [&](bool resident) -> auto const & {
        if (resident) {
            if (!grid.tryCudaScattering(dt, depth * width, depth, 3, dt / 2))
                throw std::runtime_error("resident fallback");
            return (grid.state());
        }
        grid.prepareStage(0);
        return (grid.stageDerivative(dt, 0, depth));
    };
    for (bool resident : {false, true}) {
        step(resident);
        double us = 0;
        constexpr int splitCalls = D == 3 && probe ? launches : (width == 16 ? 12 : 4);
        int const calls = (resident ? 1 : splitCalls) * repeats;
        auto const t = astro_cuda::transfers();
        auto const start = astro_cuda::radiationSteps();
        for (int i = 0; i < calls; ++i) {
            auto const tic = Clock::now();
            auto const &state = step(resident);
            us += std::chrono::duration<double, std::micro>(Clock::now() - tic).count();
            if (dump.is_open()) {
                pack(state, output);
                save();
            }
        }
        auto const u = astro_cuda::transfers();
        auto const stages = std::size_t(calls) * (resident ? 12 : 1);
        std::size_t const uploads = 1u + resident, downloads = 2;
        std::size_t const up = count * sizeof(Cell) + resident * sizeof(astro_cuda::hydro::Basis<D>);
        std::size_t const down = count * sizeof(Cell) + sizeof(int);
        if (astro_cuda::radiationSteps() - start != stages || u.uploads - t.uploads != uploads * calls ||
            u.downloads - t.downloads != downloads * calls || u.bytesToDevice - t.bytesToDevice != up * calls ||
            u.bytesToHost - t.bytesToHost != down * calls)
            throw std::runtime_error("stage count, limiter or transfer mismatch");
        std::printf("call,%s,%d,%d,%.0f,%d,%.6f,%zu,%zu,%zu,%zu\n", resident ? "resident" : "split",
            D, width, depth, calls, us / calls, uploads, up, downloads, down);
    }
}
}    // namespace

int main(int argc, char **argv) {
    if (!astro_cuda::available())
        throw std::runtime_error("CUDA unavailable");
    std::ofstream dump;
    if (argc > 1) {
        dump.exceptions(std::ios::failbit | std::ios::badbit);
        dump.open(argv[1], std::ios::binary);
    }
    std::puts("scope,mode,D,width,depth,calls,us,h2d,up_bytes,d2h,down_bytes");
    for (double depth : {0., 8.}) {
        if constexpr (ENDPOINT_DIM == 3) {
            run<3, 5>(depth, 1, dump);
            run<3, 16>(depth, 1, dump);
            if (dump.is_open())
                run<2, 5>(depth, 1, dump);
        } else {
            run<2, 16>(depth, 1, dump);
            run<2, 64>(depth, 1, dump);
            if (dump.is_open())
                run<3, 5>(depth, 1, dump);
        }
    }
    if (dump.is_open())
        dump.close();
}
