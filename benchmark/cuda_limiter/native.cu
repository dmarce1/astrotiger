// Exercise the production kernel with immutable inputs. In check mode stdout
// is a binary stream of every mode, loss, pressure and status word for cmp.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <vector>

#include <cuda_runtime.h>

#include "cuda_common.cuh"
#include "cuda_hydro_limiter.cuh"

namespace hydro = astro_cuda::hydro;
hydro::Basis<2> const *basis2();
hydro::Basis<3> const *basis3();

namespace {

using astro_cuda::Buffer;
using astro_cuda::check;
using namespace astro_cuda::hydro;

template <class T>
void save(Buffer<T> const &buffer, int count) {
    std::vector<T> values(count);
    buffer.download(values.data(), count);
    if (std::fwrite(values.data(), sizeof(T), count, stdout) != std::size_t(count))
        throw std::runtime_error("Short write");
}

template <int D, bool sr>
void sample(Basis<D> const *table, int n, Limiter kind, bool timing) {
    using M = Modes<D, sr>;
    bool const patch = kind == Limiter::moments;
    bool const acoustic = kind == Limiter::characteristic;
    char const *label = sr ? "SR" : patch ? "moments" : "characteristic";
    constexpr int threads = D == 3 ? 64 : 32;
    std::vector<Cell<D>> cells(n);
    std::vector<M> state(n);
    for (int i = 0; i < n; ++i) {
        auto &u = state[i].value;
        for (int d = 0; d < D; ++d) {
            int const stride = 1 << (d * 3);
            cells[i].low[d] = (i + n - stride) % n;
            cells[i].high[d] = (i + stride) % n;
            u[d][0] = .1 * std::cos(i * .11 + d);
        }
        u[D][0] = 1. + .25 * std::sin(i * .1);
        u[D + 1][0] = 1.5 + .2 * std::cos(i * .2);
        if constexpr (!sr) {
            u[D + 2][0] = 1.2 + .1 * std::sin(i * .3);
            if (acoustic && i % 17 == 0)
                u[D + 1][0] = 1.e-6;   // use entropy fallback
        }
        for (int f = 0; f < M::fields; ++f)
            for (int m = 1; m < Basis<D>::modes; ++m)
                u[f][m] = (.2 / m) * std::cos(.15 * i + .3 * f + m);
    }
    if (patch) {
        cells[0].low[0] = -1;
        cells[n - 1].high[0] = -2;
        // Pure linear density. No degree-two correction, so this mode
        // reaches the positivity check unchanged. Straddle both cutoffs.
        for (int i = 0; i < 6; ++i) {
            state[i] = M{};
            auto &u = state[i].value;
            u[D][0] = i < 3 ? 1. : 10.;
            u[D + 1][0] = 1.;
            if constexpr (!sr)
                u[D + 2][0] = 1.;
            double const slope = i < 3 ? 1. - 0x1p-26 : 9.;
            u[D][table->target[0][0]] = i % 3 == 1 ? slope :
                std::nextafter(slope, i % 3 == 0 ? 0. : 10.);
        }
    }
    M const ghosts[] = {state.back(), state.front()};
    Buffer<Basis<D>> basis;
    Buffer<Cell<D>> topology;
    Buffer<M> input, ghost, output(n);
    Buffer<LimiterLoss<D>> losses(patch ? n : 0);
    Buffer<double> pressure(acoustic ? n : 0);
    Buffer<int> error(1);
    basis.upload(table, 1);
    topology.upload(cells.data(), n);
    input.upload(state.data(), n);
    if (patch)
        ghost.upload(ghosts, 2);
    check(cudaMemset(error.data(), 0, sizeof(int)), "reset status");
    Parameters const params{5. / 3., .001};
    auto const launch = [&] {
        limiter::limitModes<D, sr><<<n, threads>>>(basis.data(), topology.data(), params,
            input.data(), ghost.data(), output.data(), kind, patch, losses.data(),
            pressure.data(), error.data());
    };
    launch();
    check(cudaGetLastError(), "launch limiter");
    int result;
    error.download(&result, 1);
    if (result)
        throw std::runtime_error("Unexpected limiter failure");
    if (!timing) {
        cudaFuncAttributes attr{};
        check(cudaFuncGetAttributes(&attr, limiter::limitModes<D, sr>), "limiter attributes");
        std::fprintf(stderr, "%d,%s,%d,%d,%zu,%zu\n", D, label, n, attr.numRegs,
            attr.sharedSizeBytes, attr.localSizeBytes);
        save(output, n);
        if (patch)
            save(losses, n);
        if (acoustic)
            save(pressure, n);
        save(error, 1);
        return;
    }

    cudaEvent_t start, stop;
    check(cudaEventCreate(&start), "create start");
    check(cudaEventCreate(&stop), "create stop");
    int const repeat = 32768 / n;
    for (int trial = 0; trial < 11; ++trial) {
        check(cudaEventRecord(start), "start");
        for (int i = 0; i < repeat; ++i)
            launch();
        check(cudaGetLastError(), "repeat limiter");
        check(cudaEventRecord(stop), "stop");
        check(cudaEventSynchronize(stop), "wait");
        float ms;
        check(cudaEventElapsedTime(&ms, start, stop), "time limiter");
        std::printf("%d,%s,%d,%d,%d,%.9g\n", D, label, n, trial, repeat, 1000. * ms / repeat);
    }
    check(cudaEventDestroy(stop), "destroy stop");
    check(cudaEventDestroy(start), "destroy start");
    error.download(&result, 1);
    if (result)
        throw std::runtime_error("Limiter failure in timed repetition");
}

}    // namespace

int main(int argc, char **argv) {
    bool const timing = argc == 2 && std::strcmp(argv[1], "time") == 0;
    if (timing)
        std::puts("dimension,limiter,cells,round,repeat,gpu_us");
    else
        std::fprintf(stderr, "dimension,limiter,cells,registers,shared_bytes,local_bytes\n");
    for (int n : {64, 512, 4096}) {
        for (auto kind : {Limiter::characteristic, Limiter::moments}) {
            sample<2, false>(basis2(), n, kind, timing);
            sample<3, false>(basis3(), n, kind, timing);
        }
        sample<2, true>(basis2(), n, Limiter::component, timing);
    }
}
