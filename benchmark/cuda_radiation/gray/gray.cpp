#include <array>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "cuda_backend.hpp"
#include "cuda_radiation.hpp"
#include "m2_transport.hpp"
#include "m3_transport.hpp"

namespace {
using Clock = std::chrono::steady_clock;

template <class State>
void sample(int round, std::size_t width, bool anisotropic, int reps, std::ofstream &dump) {
    constexpr int rank = sizeof(State) == sizeof(radiation::M2) ? 2 : 3;
    std::size_t const size = width * width * width;
    std::array const shape{width, width, width};
    std::vector<State> input(size), output(size);
    for (std::size_t i = 0; i < size; ++i) {
        double const e = 1. + .01 * std::cos(i * .05);
        auto &u = input[i];
        u = {e, 0, 0, 0, e / 3, 0, 0, e / 3, 0};
        if (anisotropic)
            for (std::size_t f = 1; f < u.size(); ++f)
                u[f] += .0002 * std::sin(i + 1.2 * f);
    }
#ifdef REUSE
    astro_cuda::GrayWorkspace work;
#endif
    for (int warm = 0; warm <= 1; ++warm) {
        int const calls = warm ? reps : 1;
        auto const before = astro_cuda::transfers();
        auto const completed = astro_cuda::radiationSteps();
        double us = 0;
        for (int k = 0; k < calls; ++k) {
            // Reuse the same host storage but change the input every step.
            double const e = 1. + (k + warm) * 0x1p-16;
            input[0][0] = e;
            input[0][4] = input[0][7] = e / 3;
            double const chi = k % 2 ? 2. : 0.;
            auto const start = Clock::now();
#ifdef REUSE
            if constexpr (rank == 2)
                radiation::transportM2(input, output, shape, 1., .1, chi, 1., &work);
            else
                radiation::transportM3(input, output, shape, 1., .1, chi, 1., &work);
#else
            if constexpr (rank == 2)
                radiation::transportM2(input, output, shape, 1., .1, chi, 1.);
            else
                radiation::transportM3(input, output, shape, 1., .1, chi, 1.);
#endif
            us += std::chrono::duration<double, std::micro>(Clock::now() - start).count();
            if (round == 0 && dump.is_open())
                dump.write(reinterpret_cast<char const *>(output.data()), size * sizeof(State));
        }
        auto const after = astro_cuda::transfers();
        if (astro_cuda::radiationSteps() - completed != std::size_t(calls) ||
            after.downloads - before.downloads != 2u * calls)
            throw std::runtime_error("CPU fallback in gray comparison");
        if (round >= 0)
            std::printf("%d,%d,%zu,%d,%d,%d,%.6f,%zu,%zu,%zu,%zu\n", round, rank, width,
                anisotropic, warm, calls, us / calls, (after.uploads - before.uploads) / calls,
                (after.bytesToDevice - before.bytesToDevice) / calls,
                (after.downloads - before.downloads) / calls, (after.bytesToHost - before.bytesToHost) / calls);
    }
}

template <class State>
void series(int rounds, std::ofstream &dump) {
    sample<State>(-1, 2, true, 2, dump);
    for (int r = 0; r < rounds; ++r) {
        sample<State>(r, 4, false, 24, dump);
        sample<State>(r, 16, false, 16, dump);
        sample<State>(r, 4, true, 6, dump);
        sample<State>(r, 8, true, 2, dump);
    }
}
}    // namespace

int main(int argc, char **argv) {
    int const rounds = argc > 1 ? std::stoi(argv[1]) : 1;
    std::ofstream dump;
    if (argc > 2) {
        dump.exceptions(std::ios::failbit | std::ios::badbit);
        dump.open(argv[2], std::ios::binary);
    }
    astro_cuda::ScopedMode const device(astro_cuda::Mode::gpu);
    std::puts("round,rank,width,anisotropic,warm,calls,us,h2d,h2d_bytes,d2h,d2h_bytes");
    series<radiation::M2>(rounds, dump);
    series<radiation::M3>(rounds, dump);
    if (dump.is_open())
        dump.close();
}
