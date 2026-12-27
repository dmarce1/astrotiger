# CUDA gravity residual reduction

On MrCharlie's Quadro P400 the synchronized shuffle tree sped up the two residual kernels by **1.144×** and the complete adaptive solver by **1.022×** on the reconciled host. Fixed-cycle solves showed no reliable overall speed change. All 240 paired residual measurements favored the shuffle tree. We kept that change and left host boundary preparation unchanged.

| Host revision | Completed pairs | Residual kernels | Adaptive solves | Three symmetric cycles |
|---|---:|---:|---:|---:|
| `de832a8` | 7 | 1.14375× | 1.01924× | 1.01272× |
| `67ba374` | 8 | 1.14425× | 1.02173× | 1.00291× |

[Raw timings](mrcharlie.csv) include all repetitions as batch averages. [Correctness records](controls.csv) include the first and reused solve at every size. Both use hexadecimal floating-point residuals. The benchmark fit 15 complete pairs into 177.58 s with a 192 s soft limit. The eighth pair on the older host did not start. CPU 0 was pinned with sibling 24 idle, both CPU idle checks exceeded 99.7%, and the GPU was idle at entry. The GPU warmed from 36 to 45 °C. Each process runs the same case order, so comparisons across widths also reflect warm-up.

## Where the savings appear

Median times below are on the reconciled host. The speed factor is the median of the paired ratios and can differ from the ratio of the two medians. Order 2 whole-solve timings cover periodic boundaries only. Order 4 also covers isolated boundaries. All boundaries ran at both orders in the correctness comparison.

| Case | Width | Original | Shuffle | Speed factor | Faster pairs |
|---|---:|---:|---:|---:|---:|
| Order 2 periodic residual | 32 | 77.85 µs | 63.08 µs | 1.234× | 8/8 |
| Order 4 periodic residual | 64 | 847.80 µs | 720.60 µs | 1.177× | 8/8 |
| Order 4 isolated residual | 64 | 812.51 µs | 702.59 µs | 1.156× | 8/8 |
| Order 4 periodic residual | 128 | 4.565 ms | 4.450 ms | 1.026× | 8/8 |
| Order 2 periodic adaptive | 64 | 36.034 ms | 35.048 ms | 1.029× | 8/8 |
| Order 4 periodic adaptive | 64 | 66.534 ms | 65.273 ms | 1.019× | 8/8 |
| Order 4 multipole adaptive | 64 | 74.501 ms | 73.443 ms | 1.014× | 8/8 |
| Order 4 James adaptive | 64 | 190.803 ms | 185.688 ms | 1.038× | 7/8 |
| Order 4 periodic fixed | 64 | 23.024 ms | 22.889 ms | 1.005× | 8/8 |
| Order 4 James fixed | 64 | 100.564 ms | 101.036 ms | 0.999× | 4/8 |

Every adaptive cycle checks convergence. Fixed mode checks once at the end of each solve, so less time is available to save. On the reconciled host, per-pair group factors ranged from 1.006 to 1.031 for adaptive and 0.981 to 1.022 for fixed solves. The James results varied most. Both fixed James widths had a median factor of 0.999 on that host. On `de832a8`, $32^3$ James regressed to 0.985 adaptive and 0.976 fixed. At $64^3$ the corresponding factors were 1.037 and 1.044. There is no uniform James speedup.

## Why host transfer overlap was deferred

[Octo-Tiger's HPX implementation](https://arxiv.org/abs/2101.08226) overlaps independent work, and its [accelerator completion work](https://arxiv.org/abs/2303.08058) integrates GPU completion into the task graph. In `623bf699f`, `src/monopole_interactions/legacy/cuda_monopole_interaction_interface.cpp`, lines 122–150, 179–203 and 475–480, the solver stages its input, queues copies and kernels, then waits for completion before consuming the output.

Only the nonzero scalar multipole path here has an independent CPU exterior fill after RHS scaling. The caller may alias the pageable RHS. James needs the grounded faces before screening and reuses the device RHS and potential. Periodic boundaries have no such fill. In the separate `prepare` probe on the original reconciled binary, the upload plus clear including an extra fence cost 103.4 µs and 623.4 µs at widths 32 and 64. These are 0.89% and 0.84% of the corresponding multipole solve medians. This estimates available work generously. We did not implement or time overlap. We avoided extra pinned storage, staging copies and in-flight buffer state for that small opportunity.

## What changed

The [Octo-Tiger GPU aggregation study](https://arxiv.org/abs/2210.06438) examines how to keep GPUs busy with many small tasks. One concrete pattern is the split between cross-warp and within-warp work in STEllAR-GROUP/octotiger `623bf699f`, `src/unitiger/hydro_impl/flux_cuda_kernel.cpp`, lines 179–222. That code reduces a maximum and breaks ties by index. Our sum of squares is sensitive to reassociation. Changing the order can change the cycle at which convergence is declared.

We keep each thread's grid-stride accumulation, then combine the same pairs at distances 128, 64 and 32 using shared memory. The first warp finishes strides 16 through 1 with [synchronized register shuffles](https://developer.nvidia.com/blog/using-cuda-warp-level-primitives/) like the radiation solver. Every lane in the first warp executes all five shuffles even if the input has fewer than 32 cells. Only lane zero commits a result. The upper half of the block first writes its partials to slots 0–127. Lanes 64–127 consume their own slots before reusing them. The next writers use 32–63 while readers consume 64–127. Each cross-warp exchange has a block barrier. The first barrier also protects the final pass's in-place read of the partials.

On the P400, both passes go from nine to three block barriers and 2,048 to 1,024 bytes of static shared memory per block. The second- and fourth-order residual kernels use 40 and 48 registers per thread respectively in both versions. The final reduction rises from 14 to 16. All six kernels report zero local bytes. There are still two launches per residual check, with at most 1,024 intermediate doubles. There are no new allocations, host transfers or inter-locality messages.

## Validation and scope

MrCharlie used a Quadro P400, driver 580.196.07, CUDA 12.0 with GCC 8 for nvcc, C++17 and `--fmad=false`. The C++23 host code used GCC 13.3, `-O3 -march=native -ffp-contract=off`, FFTW and James support. We built both reductions against each host source set, `de832a8` and `67ba374`. The latter includes the FMM integration. All tests select multigrid.

* The binary comparison includes every first-pass subtotal and final norm on 26 grids, covering periodic and isolated halos, widths 2 through 128, both stencil orders where valid and multiple grid-stride iterations. It also exercises the final in-place pass at 15 counts from 1 through 1,024, including 31/32/33 and 255/256/257.
* Each build solves 60 problems including all exterior cells, corners, an in-place caller source on reuse, adaptive periodic, multipole and James boundaries and three fixed symmetric cycles for periodic and James. Widths are 16, 32 and 64. The 56,208,184 binary bytes match exactly across the four executables. All 60 control rows agree exactly on convergence counts, hexadecimal residuals, screening, transfer counts and bytes.
* Both versions passed six focused tests including failed cycle limits, stale screening state, post-failure reuse, Hermite planes and CPU comparisons. Compute Sanitizer memcheck and synccheck passed the six candidate tests. Racecheck reported zero hazards in the new failed-grounded and reuse test.
* For width $n$ and order $o$, set $P=n^3$ for periodic and $(n+o)^3$ for isolated. There are one and two uploads respectively totaling $8P$ bytes. For $q$ residual checks the downloads total $8(P+q)$ bytes in $1+q$ calls, with another $8(3on^2)$ bytes and one call for James screening. An adaptive check occurs after each cycle, a fixed check only at the end of each pass. For example, the fourth-order $64^3$ James case took 8 final and 10 screening cycles. It sent 2,515,456 bytes in two calls and returned 2,908,816 bytes in 20. Fixed mode sent the same bytes and returned 2,908,688 bytes in four calls.

## Timing method

Each pair alternates launch order relative to the preceding pair on the same host revision. GPU events enclose warmed batches of both reduction kernels with resident input. This includes their launch spacing and excludes norm downloads. The host timer covers repeated warmed `gravity::Solver::solve` calls, including source scaling, physical boundaries, cycles, convergence checks and synchronized downloads. Context creation, allocation, construction, warm-up, correctness output and process startup are outside the intervals. Each timing row records the number of calls averaged. Timings compare a single CPU thread and GPU in one process at a time. Ratios above one favor the candidate. Group results are medians of per-pair geometric means across equally weighted cases, independent of the repetitions used for each average.

## Reproduction

The solver counters in timing rows come from an untimed matching call before each batch. The benchmark also compares the full binary output of independent correctness runs with `cmp` and checks the untimed control columns for every pair. The MR binary SHA-256 digest for both trees and both hosts was `046416e7386bb817ebff094f18380ad41250e7dda46d6d83bb20e53b4f7c0182`. The digest is specific to this build. The raw timing file has SHA-256 digest `1bf831450ba0d3462fc53ad80f45cdebb2d97a07351ba276f32f20980a7b48e1`.

To summarize the archived measurements from the repository root, run

```bash
python3 benchmark/cuda_gravity/measure.py benchmark/cuda_gravity/mrcharlie.csv --report-only
```

To rerun, use a fresh scratch directory on an allocated GPU node. Set `repo` to an absolute repository path and `GTEST_SOURCE` to the root of a GoogleTest source tree containing `googletest/src/gtest-all.cc`. We used GoogleTest 1.15.2. Make FFTW3 and the CUDA runtime visible to the host compiler and linker. Set the architecture and compiler paths for the machine. For the recorded run we used `SM=61` and `CUDAHOSTCXX=/usr/bin/g++-8`. For a newer compiler supported directly by nvcc, omit the CUDA host override.

```bash
set -euo pipefail
for pair in base:de832a8 main:67ba374 candidate:HEAD; do
    git -C "$repo" archive --prefix="${pair%:*}/" "${pair#*:}" include src tests |
        tar xf -
done
git -C "$repo" archive --prefix=candidate/ HEAD benchmark/cuda_gravity | tar xf -
SM=61 CUDAHOSTCXX=/usr/bin/g++-8 PAIRS=8 bash candidate/benchmark/cuda_gravity/run.sh
```

Use the revision containing this study for `candidate`. The two older trees only need `include`, `src` and `tests`. The build uses their respective host sources and compiles either the original CUDA file from `base` or the changed file from `candidate`. The kernel harness includes the selected CUDA source in its translation unit so it can launch the internal kernels. No application API or build-system changes are needed. The production device file can also be compiled separately through the existing CUDA test target.
