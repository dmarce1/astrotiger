// Whole gravity::Solver solves include source preparation and physical boundaries.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "cuda_backend.hpp"
#include "gravity.hpp"

namespace astro_cuda {
void kernelAudit(std::FILE *file);
}

namespace {
using gravity::Boundary;

void solve(int n, int order, Boundary boundary, int fixed, std::FILE *file) {
    bool const periodic = boundary == Boundary::periodic, screen = boundary == Boundary::james;
    char const *name = periodic ? "periodic" : screen ? "james" : "multipole";
    gravity::Options const options{.boundary = boundary, .order = order,
        .tolerance = fixed ? .75 : 1.e-10, .symmetricCycles = fixed};
    gravity::Solver solver(n, 1., options);
    std::vector<double> rho(std::size_t(n) * n * n);
    rho[(n / 2 * n + n / 2) * n + n / 2] = 1.;
    rho[(n / 2 - 1) * n * n + n / 2] = .625;
    if (periodic || screen)
        rho.front() = .25;
    auto const once = [&](bool alias) {
        auto const before = astro_cuda::transfers();
        auto const r = [&]() {
            if (!alias)
                return solver.solve(rho);
            auto input = solver.scalarSource();
            std::copy(rho.begin(), rho.end(), input.begin());
            return solver.solve(input);
        }();
        auto const after = astro_cuda::transfers();
        auto const &a = r.final, &b = r.screening;
        std::size_t const p = periodic ? n : n + order;
        std::size_t const faces = screen ? 3 * order * n * n : 0;
        std::size_t const checks = fixed ? 1 + screen : a.cycles + b.cycles;
        auto const up = after.uploads - before.uploads, down = after.downloads - before.downloads;
        auto const in = after.bytesToDevice - before.bytesToDevice;
        auto const out = after.bytesToHost - before.bytesToHost;
        if (up != (periodic ? 1u : 2u) || down != 1 + screen + checks ||
            in != 8 * p * p * p || out != 8 * (p * p * p + faces + checks) ||
            !(a.relativeResidual <= options.tolerance && b.relativeResidual <= options.tolerance) ||
            a.cycles <= 0 || (b.cycles > 0) != screen ||
            (fixed && (a.cycles != fixed || (screen && b.cycles != fixed))))
            throw std::runtime_error("Unexpected convergence or transfer counts");
        if (file) {
            auto const h = order / 2;
            for (int i = -h; i < n + h; ++i)
                for (int j = -h; j < n + h; ++j)
                    for (int k = -h; k < n + h; ++k) {
                        double const v = solver.potential(i, j, k);
                        if (!std::isfinite(v) || std::fwrite(&v, sizeof(v), 1, file) != 1)
                            throw std::runtime_error("Invalid field or write failure");
                    }
        }
        std::printf("solve,%d,%d,%s,%d,%d,%d,%a,%a,%zu,%zu,%zu,%zu,", n, order, name,
            fixed, a.cycles, b.cycles, a.relativeResidual, b.relativeResidual, up, down, in, out);
    };
    once(false);
    if (file) {
        std::puts("1,0");
        std::reverse(rho.begin(), rho.end());
        once(true);
        std::puts("1,0");
        return;
    }
    solver.solve(rho);
    int const reps = n == 64 ? 3 : 8;
    auto const begin = std::chrono::steady_clock::now();
    for (int i = 0; i < reps; ++i)
        solver.solve(rho);
    auto const elapsed = std::chrono::steady_clock::now() - begin;
    std::printf("%d,%.9g\n", reps, std::chrono::duration<double, std::micro>(elapsed).count() / reps);
}
}    // namespace

int main(int argc, char **argv) try {
    if (argc != 2)
        throw std::invalid_argument("Expected audit output path or --time");
    if (!astro_cuda::available())
        throw std::runtime_error("No GPU available");
    astro_cuda::ScopedMode const mode(astro_cuda::Mode::gpu);
    bool const timing = std::string_view(argv[1]) == "--time";
    auto *file = timing ? nullptr : std::fopen(argv[1], "wb");
    if (!timing && !file)
        throw std::runtime_error("Cannot write binary comparison");
    std::puts("test,n,order,boundary,fixed,cycles,screen,residual,screen_residual,uploads,downloads,"
              "h2d_bytes,d2h_bytes,repeats,us");
    astro_cuda::kernelAudit(file);
    for (int n : {16, 32, 64})
        for (int order : {2, 4})
            for (auto boundary : {Boundary::periodic, Boundary::multipole, Boundary::james})
                for (int fixed : {0, 3}) {
                    if ((fixed && boundary == Boundary::multipole) ||
                        (timing && (n == 16 || (order == 2 && boundary != Boundary::periodic))))
                        continue;
                    solve(n, order, boundary, fixed, file);
                }
    if (file && std::fclose(file))
        throw std::runtime_error("Cannot close output");
} catch (std::exception const &e) {
    std::fprintf(stderr, "%s\n", e.what());
    return 1;
}
