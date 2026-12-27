// Include immediately after cuda_mhd.cu to exercise the internal stage kernel.
#pragma once

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <vector>

#include <cuda_runtime.h>

namespace astro_cuda::mhd {
namespace {

template <int D, int N>
void stageVoteCases(bool ct) {
    using Table = Basis<D, N>;
    constexpr int m = Table::modes, last = Table::nodes - 1;
    int const fields = ct ? 8 - D : 9;
    int const width = ct ? Device<D, N>::ctSize : Device<D, N>::glmSize;
    int const potential = fields * m;
    // Artificial sampling isolates the first and last threads. In 3D these
    // are in different warps. The mean field is independent of both modes.
    Table table{};
    for (int q = 0; q <= last; ++q)
        table.synthesis[0][q] = 1.;
    table.synthesis[1][0] = table.synthesis[2][last] = 1.;
    table.curl[0][0][0][last] = 1.;
    if constexpr (D == 2 && N == 2)
        table.magnetic[0][0][0][2] = 1.;
    if constexpr (D == 3) {
        // Both projection rows must read the original pair of moments.
        auto &op = table.interior;
        op.count = 2;
        for (int i = 0; i < 2; ++i) {
            op.target[i] = 1 + i;
            op.length[i] = 1;
            op.source[0][i] = 2 - i;
            op.coefficient[0][i] = .5;
        }
    }
    Geometry<D> mesh{};
    mesh.inverseH = 1.;
    Parameters params{5. / 3., 0., 0., {}, ct, true};
    Buffer<Table> basis;
    Buffer<Geometry<D>> geometry;
    Buffer<double> state;
    Buffer<int> failure;
    basis.upload(&table, 1);
    geometry.upload(&mesh, 1);
    using Values = std::vector<double>;
    Values smooth(width);
    smooth[3 * m] = smooth[4 * m] = 1.;
    auto const run = [&](char const *name, Values const &input, Values const &expected,
                         int reject = 0, int seed = 0, bool limited = false) {
        state.upload(input.data(), width);
        failure.upload(&seed, 1);
        checkStage<D, N><<<1, Table::nodes>>>(basis.data(), geometry.data(), state.data(),
            params, limited, failure.data());
        check(cudaGetLastError(), "checkStage probe");
        Values output(width);
        state.download(output.data(), width);
        int flag = -1;
        failure.download(&flag, 1);
        std::uint64_t hash = 14695981039346656037ULL;
        for (int i = 0; i < width; ++i) {
            std::uint64_t bits;
            std::memcpy(&bits, &output[i], sizeof(bits));
            hash = (hash ^ bits) * 1099511628211ULL;
            if (std::memcmp(&output[i], &expected[i], sizeof(double))) {
                std::fprintf(stderr, "D%d N%d ct=%d %s slot=%d got=%a expected=%a\n",
                    D, N, int(ct), name, i, output[i], expected[i]);
                throw std::runtime_error("Unexpected stage state");
            }
        }
        std::printf("D%d N%d ct=%d %s failed=%d hash=%016llx\n", D, N, int(ct), name,
            flag, static_cast<unsigned long long>(hash));
        if (flag != reject)
            throw std::runtime_error("Unexpected stage rejection");
    };
    run("smooth", smooth, smooth);
    run("seed", smooth, smooth, 1, 1);
    auto bad = smooth;
    bad[3 * m] = -1.;
    run("invalid-mean", bad, bad, 1);
    if (ct) {
        bad = smooth;
        bad[potential] = 2.; // Mean valid, but Bx=2 makes the last CT anchor cold.
        run("invalid-anchor", bad, bad, 1);
    }
    // Retry from the original state with the rejection bit cleared.
    run("retry", smooth, smooth);

    // With zero momentum and positive internal energy, rho > 2^-26 rho_bar
    // decides every bisection. The last passing dyadic is one tick below
    // the zero-density root for slopes -2 and -4.
    constexpr double tick = 0x1p-24;
    auto const limit = [&](char const *name, double first, double final, double factor,
                           double scale = 1.) {
        auto input = smooth;
        input[3 * m] = input[4 * m] = scale;
        input[3 * m + 1] = first * scale;
        input[3 * m + 2] = final * scale;
        // Exercise the last strided write as well as the density modes.
        input[potential - 1] = .125 * scale;
        auto expected = input;
        for (int i = 0; i < potential; ++i)
            if (i % m)
                expected[i] *= factor;
        run(name, input, expected);
    };
    limit("first", -2., 0., .5 - tick);
    limit("last", 0., -2., .5 - tick);
    limit("both-last-wins", -2., -4., .25 - tick);
    limit("both-first-wins", -4., -2., .25 - tick);
    limit("near-vacuum", 0., -1. + 0x1p-28, 1. - tick, 0x1p-600);
    if constexpr (D == 3) {
        if (ct) {
            auto input = smooth;
            input[potential + 1] = .25;
            input[potential + 2] = .5;
            auto expected = input;
            expected[potential + 1] = .5;
            expected[potential + 2] = .625;
            run("smooth-projection", input, expected);
        }
    } else if constexpr (N == 2) {
        if (ct) {
            params.background[0] = .25;
            auto input = smooth;
            input[potential] = .5;
            input[3 * m + 2] = -2.;
            auto expected = input;
            expected[3 * m + 2] *= .5 - tick;
            expected[4 * m + 2] = (.5 + tick) * .25 * .5;
            run("limited-energy", input, expected, 0, 0, true);
        }
    }
}

}    // namespace
}    // namespace astro_cuda::mhd

void checkCases() {
    for (bool ct : {false, true}) {
        astro_cuda::mhd::stageVoteCases<2, 2>(ct);
        astro_cuda::mhd::stageVoteCases<2, 3>(ct);
        astro_cuda::mhd::stageVoteCases<3, 3>(ct);
    }
}
