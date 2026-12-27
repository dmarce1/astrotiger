// Build this same driver against each source tree. GPU calls are synchronous.
// Grid initialization, output serialization and context warmup are untimed.
#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iterator>
#include <stdexcept>
#include <string>

#include "cuda_backend.hpp"
#include "cuda_radiation.hpp"
#include "hyper_subgrid.hpp"
#include "radiation_state.hpp"

namespace {
using Clock = std::chrono::steady_clock;

template <int D, int width>
void sample(int round, int repetitions, std::ofstream &dump) {
    using Grid = HyperSubgrid<double, D, width, 3, ImexTransport<3>, RadiationState>;
    constexpr int count = width * width * (D == 3 ? width : 1);
    astro_cuda::ScopedMode const host(astro_cuda::Mode::cpu);
    Grid grid;
    grid.initialize([](auto const &x) {
        std::array<double, D + 1> u{};
        u[D] = 1;
        for (int d = 0; d < D; ++d) {
            u[d] = .09 * std::sin(4 * x[d] + d);
            u[D] += .03 * std::cos(5 * x[d] + 2 * d);
        }
        return RadiationState<double, D>(u);
    });
    double const dt = .5 * grid.beginStep();
    astro_cuda::ScopedMode const device(astro_cuda::Mode::gpu);
    for (int warm = 0; warm < 2; ++warm) {
        int const calls = warm ? repetitions : 1;
        auto const before = astro_cuda::transfers();
        auto const completed = astro_cuda::radiationSteps();
        double wall = 0.;
        for (int i = 0; i < calls; ++i) {
            auto const start = Clock::now();
            auto &u = grid.prepareStage(0);
            u[0][0][0] += (i + warm) * 0x1p-16;
            auto const &k = grid.stageDerivative(dt, 0, i % 2 ? 8. : 0.);
            wall += std::chrono::duration<double, std::micro>(Clock::now() - start).count();
            if (round == 0 && dump.is_open())
                for (auto const &field : k)
                    for (auto const &mode : field)
                        dump.write(reinterpret_cast<char const *>(std::begin(mode)), count * sizeof(double));
        }
        auto const after = astro_cuda::transfers();
        if (astro_cuda::radiationSteps() != completed + calls ||
            after.downloads - before.downloads != 2u * calls)
            throw std::runtime_error("unexpected host fallback or limiter activity");
        if (round >= 0)
            std::printf("%d,%d,%d,%d,%d,%.6f,%zu,%zu,%zu,%zu\n", round, D, width, warm, calls,
                wall / calls, (after.uploads - before.uploads) / calls,
                (after.bytesToDevice - before.bytesToDevice) / calls,
                (after.downloads - before.downloads) / calls,
                (after.bytesToHost - before.bytesToHost) / calls);
    }
}
}    // namespace

int main(int argc, char **argv) {
    if (!astro_cuda::available())
        throw std::runtime_error("no CUDA device");
    int const rounds = argc > 1 ? std::stoi(argv[1]) : 5;
    std::ofstream dump;
    if (argc > 2) {
        dump.exceptions(std::ios::failbit | std::ios::badbit);
        dump.open(argv[2], std::ios::binary);
    }
    std::puts("round,D,width,warm,calls,us,h2d,h2d_bytes,d2h,d2h_bytes");
    sample<2, 8>(-1, 3, dump);
    sample<3, 4>(-1, 3, dump);
    for (int round = 0; round < rounds; ++round) {
        sample<2, 8>(round, 32, dump);
        sample<2, 64>(round, 12, dump);
        sample<3, 4>(round, 32, dump);
        sample<3, 16>(round, 8, dump);
    }
    if (dump.is_open())
        dump.close();
}
