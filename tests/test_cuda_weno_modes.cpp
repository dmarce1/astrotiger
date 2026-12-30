#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <future>
#include <limits>
#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "box.hpp"
#include "cuda_backend.hpp"
#include "cuda_weno.hpp"
#include "weno.hpp"

namespace {

template <int D, int N>
void compare(bool halo) {
    using Region = Box<D, int>;
    using Point = typename Region::Point;
    Point lo{}, hi{};
    for (int d = 0; d < D; ++d) {
        lo[d] = d - 3;
        hi[d] = lo[d] + 7 - 2 * d;
    }
    Region const box(lo, hi);
    auto const padded = halo ? box.pad(1) : box;
    double const h = .0625;
    auto const a = astro_cuda::weno::layout<D, N>(box, halo, 5, h);
    std::vector<double> input(a.inputs * a.fields), output(a.cells * a.fields * a.rows);
    for (int j = 0; j < a.inputs; ++j) {
        input[j] = 7.;
        input[a.inputs + j] = j % 4 == 1 ? -1. : 1.;
        input[2 * a.inputs + j] = std::cos(.24 * j) + std::sin(1.35 * j);
        input[3 * a.inputs + j] = (j % 8) * std::numeric_limits<double>::denorm_min();
        input[4 * a.inputs + j] = (.73 + .01 * (j % 7)) * std::numeric_limits<double>::max();
    }
    auto const before = astro_cuda::transfers();
    auto const count = astro_cuda::weno::completedBlocks();
    astro_cuda::weno::execute<D, N>(a, input.data(), output.data());
    auto const after = astro_cuda::transfers();
    ASSERT_EQ(astro_cuda::weno::completedBlocks(), count + 1);
    EXPECT_EQ(after.uploads - before.uploads, 1u);
    EXPECT_EQ(after.downloads - before.downloads, 1u);
    EXPECT_EQ(after.bytesToDevice - before.bytesToDevice, input.size() * sizeof(double));
    EXPECT_EQ(after.bytesToHost - before.bytesToHost, output.size() * sizeof(double));
    for (int f = 0; f < a.fields; ++f) {
        forEach(box, [&](Point x) {
            auto const expected = weno::reconstruct<double, D, N>([&](Point offset) {
                for (int d = 0; d < D; ++d) {
                    offset[d] += x[d];
                    if (!halo) {
                        if (offset[d] < lo[d])
                            offset[d] += box.span(d);
                        if (offset[d] >= hi[d])
                            offset[d] -= box.span(d);
                    }
                }
                return input[f * a.inputs + padded.flatten(offset)];
            }, h);
            for (int m = 1; m <= a.rows; ++m) {
                auto const j = (f * a.rows + m - 1) * a.cells + box.flatten(x);
                ASSERT_TRUE(std::isfinite(output[j]));
                ASSERT_EQ(output[j], expected[m]) << D << "D order " << N
                    << " field " << f << " mode " << m << " halo " << halo;
            }
        });
    }
}

TEST(CudaWeno, CompactPeriodicAndPaddedModes) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    for (bool halo : {false, true}) {
        compare<1, 2>(halo);
        compare<2, 2>(halo);
        compare<3, 2>(halo);
        compare<1, 3>(halo);
        compare<2, 3>(halo);
        compare<3, 3>(halo);
    }
}

TEST(CudaWeno, ConcurrentBlocksRecoverAfterCallbackFailures) {
    if (!astro_cuda::available())
        GTEST_SKIP();
    auto const worker = [](int id) {
        auto const a = astro_cuda::weno::layout<2, 3>(Box<2, int>(8 + id), true, 3, .125);
        std::vector<double> input(a.inputs * a.fields);
        for (std::size_t i = 0; i < input.size(); ++i)
            input[i] = double((i * (id + 3)) % 71);
        std::vector<double> expected(a.cells * a.rows * a.fields), output(expected.size());
        astro_cuda::weno::execute<2, 3>(a, input.data(), expected.data());
        for (int pass = 0; pass < 12; ++pass) {
            auto const pack = [&](double *data) {
                if (pass == 0)
                    throw std::logic_error("pack");
                std::copy(input.begin(), input.end(), data);
            };
            auto const row = [&](int f, int m) {
                if (pass == 1)
                    throw std::logic_error("scatter");
                return output.data() + (f * a.rows + m - 1) * a.cells;
            };
            try {
                astro_cuda::weno::block<2, 3>(a, pack, row);
            } catch (std::logic_error const &) {
                if (pass >= 2)
                    throw;
                continue;
            }
            if (pass < 2 || output != expected)
                return false;
        }
        return true;
    };
    std::array<std::future<bool>, 4> workers;
    for (int i = 0; i < int(workers.size()); ++i)
        workers[i] = std::async(std::launch::async, worker, i);
    for (auto &result : workers)
        EXPECT_TRUE(result.get());
}

}    // namespace
