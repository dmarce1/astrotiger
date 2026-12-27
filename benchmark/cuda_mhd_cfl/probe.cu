// Compile against the original and candidate checkSubfaces definitions.
#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <stdexcept>
#include <vector>

#include <cuda_runtime.h>

#include "probe_kernel.cuh"

void runSteps(int repeats);

namespace astro_cuda::mhd {

template <int D, int N>
void exercise(int count, bool ct, int iterations) {
    using Table = Basis<D, N>;
    constexpr int nodes = Table::plane;
    constexpr int threads = nodes * seamsPerBlock;
    int const blocks = (count + seamsPerBlock - 1) / seamsPerBlock;
    int const width = ct ? Device<D, N>::ctSize : Device<D, N>::glmSize;
    Parameters const p{5./3., 1., 0., {.12, .13, .14}, ct, true};
    Table table{};
    FaceOperators<D, N> op{};
    for (int q = 0; q < Table::nodes; ++q) {
        table.synthesis[0][q] = 1.;
        table.synthesis[1][q] = 1. * q / Table::nodes;
    }
    // Continuous interpolation weights with different limiting nodes.
    for (int h = 0; h < op.parts; ++h)
        for (int q = 0; q < nodes; ++q) {
            op.interpolate[h][q][q] = .75;
            op.interpolate[h][q][(q + 1 + h) % nodes] += .25;
        }
    std::vector<double> values(count * width);
    std::vector<Geometry<D>> layout(count);
    std::vector<Seam> faces(count);
    for (int i = 0; i < count; ++i) {
        layout[i].inverseH = 8;
        int const fine = (i + 1) % count;
        faces[i] = i % 2 == 0 ? Seam{i, fine, i % D, i % op.parts, true}
                              : Seam{fine, i, i % D, i % op.parts, false};
        double *u = values.data() + i * width;
        u[3 * Table::modes] = 1.;
        u[4 * Table::modes] = 2. + .1 * (i % 19);
        for (int d = 0; d < D; ++d) {
            u[d * Table::modes] = .01 * (i % (11 + d));
            u[d * Table::modes + 1] = -.03 * (d + 1);
        }
    }
    // The final subface forces a new maximum in a partially filled block.
    int const energy = (count - 1) * width + 4 * Table::modes;
    values[energy] = 10.;
    Buffer<Table> basis;
    Buffer<FaceOperators<D, N>> operators;
    Buffer<Seam> seams;
    Buffer<Geometry<D>> geometry;
    Buffer<double> state, speed;
    Buffer<int> failed;
    basis.upload(&table, 1);
    operators.upload(&op, 1);
    seams.upload(faces.data(), count);
    geometry.upload(layout.data(), count);
    state.upload(values.data(), values.size());
    Packed<D, N> cells{state.data(), geometry.data(), ct};
#ifdef GUARDED_CFL
    bool const warp = useWarpCfl();
    cudaDeviceProp prop{};
    check(cudaGetDeviceProperties(&prop, deviceIndex()), "probe GPU");
    auto const direct = &checkSubfaces<D, N, false>;
    auto const reduced = &checkSubfaces<D, N, true>;
    if (warp != (prop.major == 8 && (prop.minor == 0 || (SM86_PATH && prop.minor == 6))) ||
        subfaceKernel<D, N>(warp, false) != direct ||
        subfaceKernel<D, N>(warp, true) != (warp ? reduced : direct))
        throw std::runtime_error("Wrong mixed-face kernel");
    if (count == 2 && !ct)
        std::fprintf(stderr, "D=%d N=%d SM=%d.%d warp=%d\n", D, N, prop.major, prop.minor, warp);
    auto select = [&](bool cfl) { return subfaceKernel<D, N>(warp, cfl); };
#else
    auto select = [](bool) { return checkSubfaces<D, N>; };
#endif
    auto launch = [&](bool cfl, int end, int first = 0) {
        auto const kernel = select(cfl);
        kernel<<<blocks, threads>>>(basis.data(), cells, p, seams.data(), count,
            operators.data(), failed.data(), cfl ? speed.data() : nullptr, first, end);
    };
    if (iterations) {
        int flag = 0;
        double seed[D]{};
        failed.upload(&flag, 1);
        speed.upload(seed, D);
        cudaEvent_t start, stop;
        check(cudaEventCreate(&start), "create");
        check(cudaEventCreate(&stop), "create");
        for (bool cfl : {true, false}) {
            cudaFuncAttributes attr;
            check(cudaFuncGetAttributes(&attr, select(cfl)), "attributes");
            for (int i = 0; i < 5; ++i)
                launch(cfl, 0);
            check(cudaEventRecord(start), "start");
            for (int i = 0; i < iterations; ++i)
                launch(cfl, 0);
            check(cudaEventRecord(stop), "stop");
            check(cudaEventSynchronize(stop), "complete");
            float elapsed;
            check(cudaEventElapsedTime(&elapsed, start, stop), "elapsed");
            failed.download(&flag, 1);
            if (flag)
                throw std::runtime_error("Invalid timing fixture");
            std::printf("kernel=%d%d count=%d ct=%d cfl=%d calls=%d us=%.7f regs=%d shared=%zu local=%zu\n",
                D, N, count, ct, cfl, iterations, 1000.*elapsed/iterations, attr.numRegs,
                attr.sharedSizeBytes, attr.localSizeBytes);
        }
        check(cudaEventDestroy(start), "destroy");
        check(cudaEventDestroy(stop), "destroy");
        return;
    }
    for (int scenario = 0; scenario < 10; ++scenario) {
        int flag = scenario == 7;
        bool const cfl = scenario != 1 && scenario != 4 && scenario != 5 && scenario != 9;
        bool const bad = scenario == 3 || scenario == 4 || scenario == 5;
        bool const slice = scenario == 2 || scenario == 5;
        values[energy] = bad ? -1. : 10.;
        values[4 * Table::modes] = scenario >= 8 ? -1. : 2.;
        state.upload(values.data(), values.size());
        std::array<double, D> v{};
        if (scenario == 6)
            v[0] = 500.;
        failed.upload(&flag, 1);
        speed.upload(v.data(), D);
        launch(cfl, slice ? count - 1 : (scenario >= 8 ? count : 0), scenario >= 8 ? 1 : 0);
        check(cudaGetLastError(), "probe");
        failed.download(&flag, 1);
        speed.download(v.data(), D);
        if (flag != int((bad && !slice) || scenario == 7))
            throw std::runtime_error("Incorrect failure flag");
        std::printf("probe=%d%d count=%d ct=%d case=%d failed=%d", D, N, count, ct, scenario, flag);
        for (int d = 0; d < D; ++d) {
            if (!std::isfinite(v[d]) || (cfl ? v[d] <= 0 : v[d] != 0) ||
                (scenario == 6 && !d && v[d] != 500.))
                throw std::runtime_error("Incorrect speed");
            std::printf(" v%d=%a", d, v[d]);
        }
        std::puts("");
    }
}
}    // namespace astro_cuda::mhd

int main(int argc, char **argv) {
    using namespace astro_cuda::mhd;
    int const iterations = argc > 1 ? std::atoi(argv[1]) : 0;
    if (iterations > 0) {
        exercise<2, 2>(769, true, iterations);
        exercise<2, 3>(769, false, iterations);
        exercise<3, 3>(768, true, iterations);
        exercise<3, 3>(4097, true, iterations);
    } else {
        for (int n : {2, 3, 7, 8, 9, 11, 17, 257})
            for (bool ct : {false, true}) {
                exercise<2, 2>(n, ct, 0);
                exercise<2, 3>(n, ct, 0);
                exercise<3, 3>(n, ct, 0);
            }
    }
    if (iterations >= 0)
        runSteps(iterations ? 3 : 1);
}
