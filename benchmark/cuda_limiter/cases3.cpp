#include <algorithm>
#include <cmath>
#include <cstdio>
#include <stdexcept>
#include <type_traits>

#include "amr_hydro.hpp"
#include "bench.hpp"
#include "cuda_backend.hpp"
#include "cuda_hydro.hpp"

void run2d();
void startProbe();
void endProbe(char const *, int);

namespace {

template <class Grid>
void patch(int n) {
    using astro_cuda::Mode;
    using astro_cuda::ScopedMode;
    namespace gpu = astro_cuda::hydro;
    constexpr bool ader = std::is_same_v<Grid, amr::AderHydro3D>;
    char const *op = ader ? "ADER 3D patches" : "SSPRK3 3D patches";
    Grid initial(n, 0, amr::LayoutMode::octree, n / 2, {.1, -.2, .3});
    initial.initialize([](auto const &x) {
        typename Grid::State gas;
        double const rho = 1. + .1 * std::sin(3. * x[0] - 2. * x[1] + 5. * x[2]);
        gas.setDensity(rho);
        gas.setMomentum({.1 * x[1], -.2 * x[2], .3 * x[0]});
        gas.setEnergy(1.5 + .05 * std::cos(8. * x[1] + x[2]));
        gas.setTau(gas.entropyTracer(gas.energyResidual(1. / rho)));
        return gas;
    });
    auto grid = initial;
    auto const sample = [&](Mode mode) {
        ScopedMode const dispatch(mode);
        grid = initial;
        double const dt = .001 / n;
        return bench::single_wall([&] {
            for (int j = 0; j < 4; ++j)
                if (grid.advance(0., dt) != dt)
                    throw std::runtime_error("Unexpected 3D retry");
        });
    };
    sample(Mode::cpu);
    auto const ref = grid;
    auto const limits = gpu::completedLimits();
    if (bench::verify_only)
        startProbe();
    sample(Mode::gpu);
    if (bench::verify_only)
        endProbe(op, n);
    if (gpu::completedLimits() - limits != (ader ? 4 : 16))
        throw std::runtime_error("3D limiter did not stay on GPU");
    double error = 0.;
    for (std::size_t p = 0; p < grid.size(); ++p) {
        auto const &a = ref.state(p);
        auto const &b = grid.state(p);
        for (std::size_t f = 0; f < a.size(); ++f)
            for (std::size_t m = 0; m < a[f].size(); ++m)
                for (std::size_t i = 0; i < a[f][m].size(); ++i) {
                    double const x = a[f][m][i], y = b[f][m][i];
                    if (bench::verify_only)
                        std::fwrite(&y, sizeof(y), 1, stdout);
                    if (!std::isfinite(x) || !std::isfinite(y))
                        throw std::runtime_error("Nonfinite 3D state");
                    error = std::max(error, std::abs(x - y) / std::max({1., std::abs(x), std::abs(y)}));
                }
    }
    bench::measure("Hydro", op, "3D octree", n, grid.cells(), "wall",
        [&] { return sample(Mode::cpu); }, [&] { return sample(Mode::gpu); }, error);
}

}    // namespace

void run_steps() {
    run2d();
    for (int n : {4, 8, 16}) {
        patch<amr::Hydro3D>(n);
        patch<amr::AderHydro3D>(n);
    }
}
