#!/bin/bash
# Build inside a fresh directory from the CT correction at 42144611.
# Usage: bash build_period.sh /path/to/extracted/revision [stages]
set -euo pipefail
root=$(realpath "$1")
bench=$root/benchmark/amr_mhd_nested
flags=(-std=c++23 -O3 -march=native -DNDEBUG -I"$root/include" -iquote "$root/src"
       -I"$bench" -I"$bench/diagnosis")

# Compile the existing advance with both endpoint checks. The short control
# also measures every RK stage, which costs eight additional sweeps per step.
mkdir amr_mhd
sed '/^template class MHD<2,/d' "$root/src/amr_mhd.cpp" > solver.cpp
steps=$root/src/amr_mhd/stepping.ipp
if [[ ${2:-} == stages ]]; then
    cp "$steps" amr_mhd/stepping.ipp
else
    sed '/^    if (work.checks)$/N; s/^    if (work.checks)\n        measureCT(work.checks->stages);$//' \
        "$steps" > amr_mhd/stepping.ipp
    test "$(grep -c 'measureCT(work.checks->stages)' amr_mhd/stepping.ipp)" = 1
fi

# Keep the time clipping, initial data, grid, output schedule and norms of
# the original cube driver. Write one row for each accepted pair of steps.
cat > audit.inc <<'CPP'
            if (!sub || depth != 1 || hll || !norms)
                throw std::invalid_argument("Expected a subcycled one-level HLLD wave");
            Grid::CTChecks checks;
            double const dt = g.advance(t, target, mode, &checks);
            auto const &a = checks.intermediate;
            auto const &b = checks.closing;
            if (g.lastFineSteps() != 2 || a.count != 1 || b.count != 1 ||
                !(t + dt > t && dt <= target - t))
                throw std::runtime_error("Missing CT endpoint");
            std::printf("pair=%d mid=%.17g end=%.17g div=%.17g mixed=%.17g jump=%.17g "
                        "end_div=%.17g end_mixed=%.17g end_jump=%.17g\n",
                cycles + 1, t + dt * 0.5, dt == target - t ? target : t + dt,
                a.divergence, a.coarseFineJump, a.jump, b.divergence, b.coarseFineJump, b.jump);
            std::fflush(stdout);
            for (auto const &check : {a, b})
                if (!(check.divergence < 2.e-12 && check.coarseFineJump <= check.jump &&
                      check.jump < 2.e-12))
                    throw std::runtime_error("CT residual exceeded tolerance");
CPP
sed '/^#include "norms.hpp"/a #include "spectrum.hpp"
     /convergence::report(g, t);/a\    convergence::spectrum(g, t);
     /globalOptions.hydro.mhdCleaning =/i\    globalOptions.hydro.integrator = "rk";
     /double const dt = g.advance(t,target,mode);/ {
         r audit.inc
         d
     }' \
     "$bench/wave.cpp" > period.cpp
test "$(grep -c 'Grid::CTChecks checks;' period.cpp)" = 1
g++ "${flags[@]}" solver.cpp "$bench/serial.cpp" period.cpp -o period
