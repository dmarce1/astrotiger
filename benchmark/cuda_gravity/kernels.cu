// Compile exactly one solver per executable so that the benchmark can
// launch its internal kernels without exporting a device testing API.
#include <chrono>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <vector>

#include <cuda_runtime.h>

#include GRAVITY_SOURCE

namespace astro_cuda {
namespace {

void save(std::FILE *file, Buffer<double> const &partial, std::size_t n) {
    std::vector<double> values(n);
    partial.download(values.data(), n);
    if (std::fwrite(values.data(), sizeof(double), n, file) != n)
        throw std::runtime_error("Cannot write reduction results");
}

void finalPass(std::FILE *file) {
    // Also stress arbitrary partial counts around lane and block boundaries.
    Buffer<double> partial(1024);
    for (int n : {1, 2, 31, 32, 33, 63, 64, 65, 127, 128, 129, 255, 256, 257, 1024}) {
        std::vector<double> x(n);
        for (int i = 0; i < n; ++i)
            x[i] = std::ldexp((1 + (i * 31) % 73) / 79., i % 43 - 20);
        partial.upload(x.data(), n);
        sumSquares<0><<<1, threads>>>(Grid{}, n, partial.data());
        check(cudaGetLastError(), "partial norm");
        save(file, partial, 1);
    }
}

template <int order>
void residual(int n, bool periodic, std::FILE *file) {
    int const halo = periodic ? 0 : order / 2;
    std::size_t const count = cube(n), padded = cube(n + 2 * halo);
    unsigned const groups = std::min(blocks(count), 1024u);
    Buffer<double> phi(padded), rhs(count), partial(groups);
    std::vector<double> data(padded);
    for (std::size_t i = 0; i < padded; ++i)
        data[i] = (int(i * 37 % 257) - 131) / 67.;
    phi.upload(data.data(), padded);
    for (std::size_t i = 0; i < count; ++i)
        data[i] = std::ldexp((int(i * 119 % 103) - 50) / 29., int(i % 27) - 13);
    rhs.upload(data.data(), count);
    int shift = 0;
    while ((1 << shift) < n)
        ++shift;
    Grid const g{n, shift, halo, periodic, 0., phi.data(), rhs.data()};
    auto const run = [&](bool record) {
        sumSquares<order><<<groups, threads>>>(g, count, partial.data());
        check(cudaGetLastError(), "residual");
        if (record)
            save(file, partial, groups);
        sumSquares<0><<<1, threads>>>(g, groups, partial.data());
        check(cudaGetLastError(), "norm");
        if (record)
            save(file, partial, 1);
    };
    run(file != nullptr);
    if (file)
        return;
    cudaEvent_t start, finish;
    check(cudaEventCreate(&start), "start");
    check(cudaEventCreate(&finish), "finish");
    for (int i = 0; i < 5; ++i)
        run(false);
    int const reps = n == 128 ? 64 : n == 64 ? 256 : 1024;
    check(cudaEventRecord(start), "start");
    for (int i = 0; i < reps; ++i)
        run(false);
    check(cudaEventRecord(finish), "finish");
    check(cudaEventSynchronize(finish), "wait");
    float ms;
    check(cudaEventElapsedTime(&ms, start, finish), "elapsed");
    check(cudaEventDestroy(start), "destroy");
    check(cudaEventDestroy(finish), "destroy");
    std::printf("residual,%d,%d,%s,0,0,0,0,0,0,0,0,0,%d,%.9g\n", n, order,
        periodic ? "periodic" : "isolated", reps, 1000. * ms / reps);

    if (order != 4 || periodic || n > 64)
        return;
    // Generous overlap estimate. Include a fence after each upload and
    // clear, even though the actual solver has no such extra fence.
    auto const begin = std::chrono::steady_clock::now();
    for (int i = 0; i < 64; ++i) {
        rhs.upload(data.data(), count);
        check(cudaMemset(phi.data(), 0, sizeof(double) * padded), "clear");
        check(cudaDeviceSynchronize(), "clear complete");
    }
    auto const elapsed = std::chrono::steady_clock::now() - begin;
    std::printf("prepare,%d,4,multipole,0,0,0,0,0,1,0,%zu,0,64,%.9g\n", n, count * sizeof(double),
        std::chrono::duration<double, std::micro>(elapsed).count() / 64);
}

template <int order>
void resources() {
    cudaFuncAttributes a{};
    check(cudaFuncGetAttributes(&a, sumSquares<order>), "resources");
    std::fprintf(stderr, "order %d registers %d shared %zu local %zu\n", order, a.numRegs,
        a.sharedSizeBytes, a.localSizeBytes);
}

}    // namespace

void kernelAudit(std::FILE *file) {
    if (file) {
        resources<0>();
        resources<2>();
        resources<4>();
        finalPass(file);
    }
    for (bool periodic : {true, false})
        for (int n : {2, 4, 8, 16, 32, 64, 128}) {
            if (!file && n < 16)
                continue;
            residual<2>(n, periodic, file);
            if (n >= 4)
                residual<4>(n, periodic, file);
        }
}
}    // namespace astro_cuda
