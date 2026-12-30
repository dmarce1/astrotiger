// Compile against the solver to access both the general kernel and the
// compact periodic specialization without exposing a testing API.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <vector>

#include <cuda_runtime.h>

#include "cuda_gravity.cu"

namespace astro_cuda {
namespace {

template <int order>
void measure(int n, bool timing) {
    auto const count = cube(n);
    int shift = 0;
    while ((1 << shift) < n)
        ++shift;
    Buffer<double> a(count), b(count), source(count);
    Grid const g{n, shift, 0, true, 0., a.data(), source.data()};
    Grid const other{n, shift, 0, true, 0., b.data(), source.data()};
    std::vector<double> x(count), y(count);
    for (std::size_t p = 0; p < count; ++p) {
        x[p] = std::ldexp((int((p * 31) % 277) - 138) / 83., int(p % 29) - 14);
        y[p] = (int((p * 97) % 547) - 279) / 101.;
    }
    source.upload(y.data(), count);
    a.upload(x.data(), count);
    b.upload(x.data(), count);
    unsigned const blocksPerColor = blocks(count / order);
    auto const reference = [&](int color) {
        smooth<order, false><<<blocksPerColor, threads>>>(g, color, 0, 1);
        check(cudaGetLastError(), "original color");
    };
    auto const candidate = [&](int color, int nt) {
        smoothPeriodic<order><<<count / (order * nt), nt>>>(other.phi, other.rhs, n, shift, color);
        check(cudaGetLastError(), "specialized color");
    };
    if (!timing) {
        auto const verify = [&] {
            a.download(x.data(), count);
            b.download(y.data(), count);
            if (std::memcmp(x.data(), y.data(), sizeof(double) * count))
                throw std::runtime_error("Color output differs");
        };
        for (bool reverse : {false, true}) {
            for (int nt : {256, 128, 64}) {
                for (int t = 0; t < order; ++t) {
                    int const color = reverse ? order - 1 - t : t;
                    reference(color);
                    candidate(color, nt);
                    verify();
                }
            }
            for (int pass = 0; pass < 2 * order; ++pass)
                reference(reverse ? order - 1 - pass % order : pass % order);
            sweep<order>(other, 2, reverse);
            verify();
        }
        cudaFuncAttributes f{}, h{};
        check(cudaFuncGetAttributes(&f, smooth<order, false>), "original attributes");
        check(cudaFuncGetAttributes(&h, smoothPeriodic<order>), "specialized attributes");
        std::printf("PASS %d %d %d %zu regs %d %d local %zu %zu\n", n, order, 6 * order + 2,
            count * (6 * order + 2), f.numRegs, h.numRegs, f.localSizeBytes, h.localSizeBytes);
        return;
    }
    cudaEvent_t start, stop;
    check(cudaEventCreate(&start), "start");
    check(cudaEventCreate(&stop), "stop");
    int const reps = n <= 16 ? 128 : n == 32 ? 64 : n == 64 ? 16 : 4;
    auto const batch = [&](int nt) {
        auto const run = [&] {
            if (!nt) {
                for (int t = 0; t < 2 * order; ++t)
                    reference(t % order);
            } else {
                for (int t = 0; t < 2 * order; ++t)
                    candidate(t % order, nt);
            }
        };
        run();
        run();
        check(cudaEventRecord(start), "start");
        for (int t = 0; t < reps; ++t)
            run();
        check(cudaEventRecord(stop), "stop");
        check(cudaEventSynchronize(stop), "wait");
        float ms;
        check(cudaEventElapsedTime(&ms, start, stop), "elapsed");
        return 1000. * ms / reps;
    };
    for (int pair = 0; pair < 8; ++pair) {
        for (int nt : {256, 128, 64}) {
            check(cudaMemcpy(b.data(), a.data(), count * sizeof(double), cudaMemcpyDeviceToDevice), "reset");
            double const left = batch(pair % 2 ? nt : 0);
            double const right = batch(pair % 2 ? 0 : nt);
            std::printf("%d,%d,%d,%d,%d,%.9g,%.9g\n", n, order, pair + 1, nt, reps,
                pair % 2 ? right : left, pair % 2 ? left : right);
        }
    }
    check(cudaEventDestroy(start), "start");
    check(cudaEventDestroy(stop), "stop");
}

}    // namespace
}    // namespace astro_cuda

int main(int argc, char **argv) try {
    bool const timing = argc == 2 && std::strcmp(argv[1], "--time") == 0;
    if (!timing && (argc != 2 || std::strcmp(argv[1], "--check") != 0))
        throw std::invalid_argument("Expected --check or --time");
    if (timing)
        std::puts("width,order,pair,threads,reps,original_us,candidate_us");
    for (int n : {16, 32, 64, 128}) {
        astro_cuda::measure<2>(n, timing);
        astro_cuda::measure<4>(n, timing);
    }
    return 0;
} catch (std::exception const &e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
}
