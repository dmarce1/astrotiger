#include <array>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <vector>

#include "cuda_backend.hpp"
#include "cuda_radiation.hpp"
#include "m2_transport.hpp"
#include "m3_transport.hpp"
#include "wrap.hpp"

namespace {
void require(bool status, char const *message) {
    if (!status)
        throw std::logic_error(message);
}

template <class State>
void check(std::size_t w) {
    constexpr int rank = sizeof(State) == sizeof(radiation::M2) ? 2 : 3;
    std::size_t const n = w * w * w;
    std::array const shape{w, w, w};
    std::vector<State> input(n), output(n), expected;
    for (std::size_t i = 0; i < n; ++i) {
        double const e = 1. + .0001 * i;
        input[i] = {e, 0, 0, 0, e / 3, 0, 0, e / 3, 0};
    }
    auto const latitudes = astro_cuda::angularRule(rank).n;
    std::size_t const table = sizeof(double) * (3 * (latitudes / 2) + 4 * latitudes);
    std::size_t const peak = n * (2 * sizeof(State) + (2 * rank + 3) * sizeof(double)) + table + sizeof(int);
    audit = {};
#ifdef REUSE
    constexpr bool reuse = true;
    astro_cuda::GrayWorkspace workspace;
    auto const run = [&] {
        if constexpr (rank == 2)
            radiation::transportM2(input, output, shape, 1., .1, 2., 1., &workspace);
        else
            radiation::transportM3(input, output, shape, 1., .1, 2., 1., &workspace);
    };
    auto const reset = [&] { workspace.reset(); };
#else
    constexpr bool reuse = false;
    auto const run = [&] {
        if constexpr (rank == 2)
            radiation::transportM2(input, output, shape, 1., .1, 2., 1.);
        else
            radiation::transportM3(input, output, shape, 1., .1, 2., 1.);
    };
    auto const reset = [] {};
#endif
    for (int k = 0; k < 2; ++k) {
        auto const a = audit;
        auto const t = astro_cuda::transfers();
        run();
        auto const f = astro_cuda::transfers();
        bool const cold = !reuse || k == 0;
        require(audit.allocations - a.allocations == 5 * cold && audit.frees - a.frees == 5 * !reuse,
            "unexpected malloc/free count");
        require(audit.peak == peak && audit.bytes == peak * reuse, "peak/live bytes");
        require(f.uploads - t.uploads == 1u + 2u * cold &&
            f.bytesToDevice - t.bytesToDevice == n * sizeof(State) + cold * (table + sizeof(int)),
            "upload count or bytes");
        require(f.downloads - t.downloads == 2 &&
            f.bytesToHost - t.bytesToHost == n * sizeof(State) + sizeof(int), "download count or bytes");
        std::printf("rank=%d width=%zu warm=%d malloc=%d free=%d peak=%zu retained=%zu h2d=%zu/%zu d2h=%zu/%zu\n",
            rank, w, k, audit.allocations - a.allocations, audit.frees - a.frees, audit.peak,
            audit.bytes, f.uploads - t.uploads, f.bytesToDevice - t.bytesToDevice,
            f.downloads - t.downloads, f.bytesToHost - t.bytesToHost);
    }
    expected = output;
#ifdef REUSE
    audit.shift = 1;
    run();
    require(audit.allocations == 10 && audit.frees == 5, "simulated device change");
    audit.shift = 0;
    run();
    require(audit.allocations == 15 && audit.frees == 10, "simulated device restore");
#endif
    reset();
    require(audit.bytes == 0 && audit.allocations == audit.frees, "unreleased buffers");
    if (w != 4)
        return;
    // Five allocations, two grid and three scalar/table copies on cold
    // calls. Two grid copies, one status download and one reset on warm calls.
    for (int mode = 0; mode < (reuse ? 4 : 2); ++mode) {
        int const failures[] = {5, 5, 3, 1};
        for (int j = 1; j <= failures[mode]; ++j) {
            if (mode >= 2)
                run();
            output[0][0] = -77.;
            auto const saved = output;
            auto const completed = astro_cuda::radiationSteps();
            (mode == 0 ? audit.failedAllocation : mode == 3 ? audit.failedReset : audit.failedCopy) = j;
            bool threw = false;
            try {
                run();
            } catch (std::runtime_error const &) {
                threw = true;
            }
            require(threw && audit.bytes == 0 && output == saved &&
                astro_cuda::radiationSteps() == completed, "injected error handling");
            run();
            require(std::memcmp(output.data(), expected.data(), n * sizeof(State)) == 0, "retry differs");
            reset();
        }
    }
    require(audit.peak == peak && audit.bytes == 0 && audit.allocations == audit.frees,
        "leak or high-water mismatch");
}
}    // namespace

int main() {
    astro_cuda::ScopedMode const device(astro_cuda::Mode::gpu);
    for (std::size_t width : {4, 8, 16}) {
        check<radiation::M2>(width);
        check<radiation::M3>(width);
    }
    std::puts("audit passed");
}
