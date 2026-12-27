# Avoiding a gravity snapshot when the AMR layout stays fixed

For CPU gravity the old algorithm materialized the potential and saved binding energy on every adaptation request. Hydro now tags once and compares the proposed boxes with the current leaves first. Only a different layout reaches the snapshot. This avoids storing an extra copy of the potential or a second set of tags. It also lets a mesh with no available refinement return before any field work.

## Matched results

MrCharlie ran the two executables on CPU 10 with sibling 34 reserved, one thread, on 2026-12-27. The preflight measured 99.88% idle across the host and 100% on both reserved threads. The [timing pairs](timings.csv) contain 12 alternating rounds per case, after warm-up. Times below are the median microseconds per operation for each executable. Speedup is the median of the 12 paired old/new ratios. The [allocation totals](allocations.csv) come from separate instrumented executables and are normalized per operation below.

| Operation | Old µs | New µs | Speedup | Faster pairs | Old → new calls | Old → new bytes |
|---|---:|---:|---:|---:|---:|---:|
| No refinement allowed | 12.870 | 0.00529 | 2,421× | 12/12 | 4 → 0 | 32,844 → 0 |
| Smooth patch | 97.635 | 83.587 | 1.171× | 12/12 | 9 → 4 | 65,736 → 124 |
| Smooth octree | 104.327 | 85.886 | 1.214× | 12/12 | 133 → 2 | 72,216 → 1,816 |
| Already refined | 171.385 | 158.650 | 1.080× | 12/12 | 20 → 16 | 57,556 → 24,712 |
| Refine and coarsen | 7,255.905 | 7,340.701 | 0.988× | 1/12 | 695 → 695 | 11,468,830 → 11,468,830 |

The fixed-mesh case measures the cost of an early exit. None of these speedups apply to a full hydro timestep. The refine-and-coarsen case was **1.2% slower** and saved no allocations. On that same density step, median paired differences give 86.11 µs extra per complete cycle and 12.66 µs saved per unchanged check while refined. About seven such checks offset a cycle on these inputs. That estimate combines separate measurements. Frequent topology changes may cost more.

All matched pairs have exactly equal final cell and patch counts, mass, binding and change in gas plus gravitational energy. The unchanged smooth and fixed cases show zero energy change. The already-refined case includes the initial refinement in the budget. Its absolute change was below 1e−14. MrCharlie checks passed 93/93 before and 95/95 after. The added cases cover unchanged layouts, consumed endpoints, invalid thresholds, accepted and rejected coarsening and explicit regrid failure. The endpoint test calls the console helper with a local refresh callback. CUDA-specific remapping and HPX exchanges were left in place. The test gives no multi-locality or GPU performance result.

The updated integrated CPU code also passed 96/96 on Sagan, including checkpoint/restart checks. A later change to the FMM options increased the requested bytes in the actual cycle by 32 on that build. The matched table above keeps one set of inputs and excludes that unrelated change.

The frozen wall-time executables have SHA-256 digests `414a543532e6b79a4184a844a3ec2d3b26e10047cadf376d1a3a793191aa6b34` (old) and `85351a6fb5b8ad9a9256847395d3e506aff4aee22dd48e49d24fdcc16b609d35` (new). Both use GCC 13.3 and the Release flags below.

## Reproducing the regrid comparison

The CPU driver exercises the local periodic solver with hydro parallelism off. Each case starts with an unmeasured call to warm caches and confirm the expected transition. The timer covers tagging and any remap, field solve and energy settlement required in the measured calls. The checks on final cell count, binding, total energy and mass are outside it.

* **Fixed** uses one 16³ patch with no available refinement.
* **Smooth** enables one level for the same density gradient.
* **Octree** distributes the gradient over 64 leaves.
* **Refined** starts from an already refined density step and submits the same tags again.
* **Cycle** starts on an 8³ mesh and performs an actual refine and coarsen per repetition.

The change follows [AMReX efficient regridding](https://github.com/AMReX-Codes/amrex/blob/26.12/Src/Amr/AMReX_Amr.cpp#L2567-L2601) by computing the candidate layout once. An unchanged layout can leave the field intact. An actual change needs the old potential and binding before any mesh mutation, even if the candidate coarsening ultimately fails. The local explicit regrid path is unchanged. The endpoint helper consumes its old potential even when tags are unchanged or tagging throws. [Katz et al., Appendix B](https://arxiv.org/pdf/1512.06099#page=33) discuss reciprocal gravitational work on a fixed grid. Here conservation across mesh changes is checked separately.

The frozen comparison uses `836d837` with the tested HPX hydro file split `e0d7103`. The revised executable changes only `include/amr_gravity.hpp`, `include/amr_hydro.hpp` and `src/amr_hydro_mesh.ipp`. Later merged changes are outside this timing comparison. To reconstruct both trees, run from the repository containing this report and set `out` to an empty scratch directory.

```bash
probe="$PWD/benchmark/amr_gravity_regrid"
for version in before after; do
    mkdir -p "$out/$version"
    git archive 836d837 | tar -xf - -C "$out/$version"
    git archive e0d7103 include/amr_hydro_vote.hpp src/amr_hydro.cpp \
        src/amr_hydro_{mesh,step,limiter,flux}.ipp | tar -xf - -C "$out/$version"
done
patch_commit=$(git log -1 --format=%H --diff-filter=A -- benchmark/amr_gravity_regrid/regrid_probe.cpp)
git diff "$patch_commit^" "$patch_commit" -- include/amr_gravity.hpp \
    include/amr_hydro.hpp src/amr_hydro_mesh.ipp | (cd "$out/after" && patch -p1)
```

Use separate scratch directories and the same compiler and dependencies for each build. Set `probe` to the absolute path of this benchmark directory. CMake 3.19 or newer registers the opt-in targets from there. Build both CPU-only trees with

```bash
project=$(sed -nE 's/^project\(([[:alnum:]_]+).*/\1/p' ./CMakeLists.txt)
prefix=$(printf '%s' "$project" | tr '[:lower:]' '[:upper:]')
cmake -S . -B "$build" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF \
  "-DCMAKE_PROJECT_${project}_INCLUDE"="$probe/target.cmake" \
  -DCMAKE_CXX_FLAGS_RELEASE="-O2 -DNDEBUG -fno-fast-math -ffp-contract=off" \
  -DHPX_DIR="$HPX_DIR" "-D${prefix}_BUILD_MMS"=OFF "-D${prefix}_CUDA"=OFF \
  -DMATHLIB_INCLUDE_DIR="$MATHLIB_INCLUDE_DIR"
cmake --build "$build" --target regrid_probe regrid_bytes
taskset -c "$cpu" "$build/regrid_bytes" 1
taskset -c "$cpu" "$build/regrid_probe" 1
```

Run the last command once for each tree as a warm-up. For measured pairs run `regrid_probe 8` instead, alternating the order of the two executables after every pair. Use one pinned physical core with its sibling idle. Set `APEX_DISABLE`, `OMP_NUM_THREADS`, `OPENBLAS_NUM_THREADS` and `MKL_NUM_THREADS` to 1. No GPU or HPX locality is started by this driver.

The allocation probe wraps ordinary C++ scalar and array new in the executable and static libraries. It reports **totals** across the measured cycles. Divide by `cycles` to get per-cycle values. Counts omit other allocators, dynamic libraries and setup. Requested bytes do not measure peak resident memory. The timing binary has no allocation hooks. Its two allocation columns always contain zeros, even for a mesh change. The exclusive measurements did not collect hardware instruction counts. No inter-locality messages or GPU transfers are involved in these measurements. They cannot establish distributed or GPU speedups.
