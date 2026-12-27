#include <cstdio>
#include <cstring>
#include <memory>
#include <stdexcept>
#include <vector>

#include "cuda_backend.hpp"
#include "cuda_hydro.hpp"
#include "cuda_radiation.hpp"
#include "wrap.hpp"

namespace {
void require(bool condition, char const *message) {
    if (!condition)
        throw std::logic_error(message);
}

template <int D>
void check(int width) {
    using Cell = astro_cuda::RadiationModes<D>;
    auto const &basis = astro_cuda::hydro::basis<D>();
    int const n = width * width * (D == 3 ? width : 1);
    std::vector<Cell> cells(n), output(n), expected;
    for (int i = 0; i < n; ++i)
        cells[i].value[D][0] = 1. + i * .0001;
    std::unique_ptr<double[]> scales;
    constexpr auto fixedBytes = sizeof(basis) + sizeof(int);
    std::size_t const peak = fixedBytes + n * (2 * sizeof(Cell) + sizeof(double));
    audit = {};
#ifdef REUSE
    astro_cuda::M1Cache<D> cache;
    auto const run = [&] {
        return cache.run(basis, cells.data(), output.data(), scales, width, n, .01, 0.);
    };
    constexpr bool reuse = true;
#else
    auto const run = [&] {
        return astro_cuda::radiationDerivative(basis, cells.data(), output.data(), scales, width, n, .01, 0.);
    };
    constexpr bool reuse = false;
#endif
    for (int k = 0; k < 2; ++k) {
        auto const a = audit;
        auto const t = astro_cuda::transfers();
        require(run(), "unexpected rejection");
        auto const f = astro_cuda::transfers();
        bool const cold = !reuse || k == 0;
        require(audit.allocations - a.allocations == 5 * cold, "allocation count");
        require(audit.frees - a.frees == 5 * !reuse, "free count");
        require(audit.peak == peak && audit.bytes == peak * reuse, "peak/live bytes");
        require(f.uploads - t.uploads == 1u + cold && f.bytesToDevice - t.bytesToDevice ==
            n * sizeof(Cell) + sizeof(basis) * cold, "upload count or bytes");
        require(f.downloads - t.downloads == 2 && f.bytesToHost - t.bytesToHost ==
            n * sizeof(Cell) + sizeof(int), "download count or bytes");
        std::printf("D=%d w=%d warm=%d malloc=%d free=%d peak=%zu retained=%zu basis=%zu h2d=%zu/%zu d2h=%zu/%zu\n",
            D, width, k, audit.allocations - a.allocations, audit.frees - a.frees, audit.peak,
            audit.bytes, sizeof(basis), f.uploads - t.uploads, f.bytesToDevice - t.bytesToDevice,
            f.downloads - t.downloads, f.bytesToHost - t.bytesToHost);
    }
    expected = output;
#ifdef REUSE
    // Exercise the ordinal key with a single visible GPU. No pointer is used on a second device.
    audit.shift = 1;
    require(run() && audit.allocations == 10 && audit.frees == 5, "simulated ordinal change");
    audit.shift = 0;
    require(run() && audit.allocations == 15 && audit.frees == 10, "simulated ordinal restore");
    cache.reset();
#endif
    require(audit.bytes == 0 && audit.allocations == audit.frees, "unreleased after reset");
    for (int mode = 0; mode < 3; ++mode) {
        if (mode == 2 && !reuse)
            continue;
        for (int j = 1; j <= (mode == 0 ? 5 : mode == 1 ? 4 : 3); ++j) {
            if (mode == 2)
                require(run(), "prepare warm cache");
            output[0].value[0][0] = -77.;
            auto const completed = astro_cuda::radiationSteps();
            (mode == 0 ? audit.failedAllocation : audit.failedCopy) = j;
            bool threw = false;
            try {
                run();
            } catch (std::runtime_error const &) {
                threw = true;
            }
            require(threw && audit.bytes == 0 && output[0].value[0][0] == -77. &&
                astro_cuda::radiationSteps() == completed, "injected error handling");
            require(run() && std::memcmp(output.data(), expected.data(), n * sizeof(Cell)) == 0,
                "retry differs");
#ifdef REUSE
            cache.reset();
#endif
        }
    }
    require(audit.peak == peak && audit.bytes == 0 && audit.allocations == audit.frees,
        "leak or high-water mismatch");
}
}    // namespace

int main() {
    require(astro_cuda::available(), "no CUDA device");
    check<2>(8);
    check<2>(64);
    check<3>(4);
    check<3>(16);
    std::puts("audit passed");
}
