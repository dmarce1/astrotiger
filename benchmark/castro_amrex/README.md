# Castro and AMReX comparisons

The reference is OctoII `3f2a305`. Source comparisons use the local 26.10
releases of [Castro](https://github.com/AMReX-Astro/Castro/tree/371ba40de0ef71963fa8f185d45c7d54e84ec041)
and [AMReX](https://github.com/AMReX-Codes/amrex/tree/015c14b65715b277fbc54706ebe7455b196d2254).
The measurements below compare OctoII builds with and without the changes.
They do not compare the three codes' run times.

## Reuse the Euler closure across axes

[Almgren et al., §5.1, step 5, Eqs. 23–24](https://arxiv.org/pdf/1005.0114#page=8)
use the same EOS sound speed in every direction.
[Castro_hydro.cpp, lines 226–253](https://github.com/AMReX-Astro/Castro/blob/371ba40de0ef71963fa8f185d45c7d54e84ec041/Source/hydro/Castro_hydro.cpp#L226-L253)
evaluates the EOS once for the zone. [Zhang et al., §7.2, listing 2](https://arxiv.org/pdf/2009.12009#page=8)
show how to reduce several values in one traversal. OctoII already
combines the directional maxima in `HyperSubgrid::maximumSpeeds`. Its
Euler branch evaluated the dual energy switch, pressure and square root
through `eigenvalues(dim)` for each direction.

The trial shares just the reciprocal density and sound speed of the current
node or SIMD pack. At density ρ, momentum **m** and total energy E the thermal
energy is E − |**m**|²/(2ρ), or τ^γ when the original pressure switch selects
the entropy tracer. The pressure is (γ−1) times this thermal energy. We keep
the exact operation order for (vᵢ ± c) − wᵢ on moving grids. Each axis retains
its own maximum, possibly at a different node. For a stationary uniform grid
the step is CFL × h divided by (2P−1) times the sum of those maxima, where
P is the mode count per direction. AMR still divides each patch speed by
the patch spacing and the number of substeps before the directional reduction.
No per-cell array, communication, or checkpoint field is added.

## Compact runs of refinement tags

[AMReX grid creation](https://amrex-codes.github.io/amrex/docs_html/GridCreation.html)
and [Castro regridding](https://amrex-astro.github.io/Castro/docs/regridding.html)
describe clustering on a coarsened grid. AMReX
[coarsens tags before collation](https://github.com/AMReX-Codes/amrex/blob/015c14b65715b277fbc54706ebe7455b196d2254/Src/AmrCore/AMReX_AmrMesh.cpp#L707-L719)
using a [maximum within each coarse box element](https://github.com/AMReX-Codes/amrex/blob/015c14b65715b277fbc54706ebe7455b196d2254/Src/AmrCore/AMReX_TagBox.cpp#L33-L70).
OctoII already maps cell coordinates to tiles. Its sparse lists can
contain both sides of every tagged face, including repeated tile coordinates.
We found no published test of adjacent run compaction for this representation.

The trial validates every raw coordinate before division, even if it would
map to the preceding tile. It compacts equal neighboring tiles in the original
vector on lists of at least 64 tags. The threshold is a heuristic. Both patch
buffering and octree splitting still sort and remove nonadjacent duplicates
including any contributed by finer levels. No dense mask, additional allocation
or ownership change is involved. The initial vector capacity stays allocated.
The number of input records avoided in the sort is distinct from peak memory.

## Reproduce the checks

Use separate source trees with identical copies of this benchmark directory
and the same compiler, optimization flags, HPX installation, machine and CPU
affinity. From each source root, with HPX discoverable by CMake, run

```bash
project=$(sed -nE 's/^project\(([[:alnum:]_]+).*/\1/p' ./CMakeLists.txt)
prefix=$(printf '%s' "$project" | tr '[:lower:]' '[:upper:]')
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF \
  "-D${prefix}_CUDA"=OFF "-D${prefix}_BUILD_MMS"=OFF \
  "-DCMAKE_PROJECT_${project}_INCLUDE"="$PWD/benchmark/castro_amrex/target.cmake"
cmake --build build --target cfl_probe cfl_steps
g++ -std=c++23 -O3 -DNDEBUG -march=native -Iinclude \
  benchmark/castro_amrex/layout_tags.cpp -o build/layout_tags
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
build/cfl_probe > cfl.txt
build/cfl_steps fields.bin > steps.txt
build/layout_tags --check > layout.txt
cmake -P tests/check_hpx_only.cmake
```

Compare each of the four output files byte for byte with `cmp`. On GNU/Linux
with GCC, also build and run `cfl_count`. The same object as `cfl_probe` is
relinked with a wrapper counting external `pow` calls, including initialization.
This counter excludes inlined math. Use only the unwrapped executable for timing.

* `cfl_probe` covers ordinary, mixed and entropy-only closures. The last
  direction in a mixed pack is dominated by a cold cell. Widths 1, 3, 16, 17
  and 65 exercise scalar and vector paths depending on native SIMD width.
* `cfl_steps` runs two synchronized intervals on a periodic two-level 3D
  octree. It checks RK and ADER, fixed and rotating axes, and synchronized
  and subcycled stepping. It restores the first endpoint in memory and
  compares the second step and every coefficient, including the tracer.
  It checks mass and energy, fixed-frame momentum, and rejection of a negative
  density mean. This exercises the mesh restore path without HDF5 file I/O.
* `layout_tags` compares ordered levels and boxes with canonical per-tile
  input, validates coverage and periodic balance, and checks both ends of
  the valid coordinate range. Cases include empty, sparse, repeated, aligned
  and unaligned fronts, random tags and a non-power-of-two block size.

## Matched measurements

One logical CPU (10, sibling reserved) on MrCharlie, Intel Xeon Gold 5118,
GCC 13.3.0, CMake 3.28.3, GNU Make, Release `-O3 -DNDEBUG -march=native`.
Local execution on one CPU with GPU offload disabled. HPX-only source
guard passed on both inputs. Neither change introduces communication. These
checks exercise no inter-locality messages and measure no network speedup.

| Complete check | Baseline instructions | Trial instructions | Change | Peak RSS, KiB | Executable text, bytes |
|---|---:|---:|---:|---:|---:|
| CFL | 852,754,085 | 507,564,872 | −40.48% | 42,676 → 42,648 | 80,629 → 77,792 |
| Whole AMR check | 7,747,548,959 | 7,723,752,074 | −0.31% | 33,520 → 33,524 | 3,111,325 → 3,112,905 |
| Layout | 361,263,629 | 318,269,526 | −11.90% | 5,472 → 5,472 | 175,544 → 177,384 |

These are single process-scoped `perf stat -e instructions:u` readings
of the check commands above, including setup, verification and output
redirected to /dev/null. RSS came from separate `/usr/bin/time -f %M`
runs. The largest RSS difference was 28 KiB, too small to infer a memory saving.
The larger layout executable trades some code size for fewer executed
instructions. The CFL probe called external `pow` 4,585,009 times before
the change and 2,137,474 times after it (−53.38%). The compiler had left
repeated calls in this build.

All eight whole-step comparisons passed. The single tagged block at
initialization exercises the small-list path. There is no regridding in
the measured advances. The wave has resolved thermal energy, so its CFL
check does not represent cold material. The full-check instruction count
includes the restore and failure tests. A reduction in this count alone
does not establish a wall-time speedup.

Both times and all 460,800 endpoint coefficients matched bitwise. The
CFL text (18 rows, 538 bytes) and layout text (23,542 lines, 380,719
bytes) also matched exactly. Both builds gave these SHA-256 digests.

```text
4a2dce5bc2613570290c89896e5fb495df002c3e520a0d5a72d7b5d05841d10c  fields.bin
e0d07abdf58d47bb95f246d701d4951a81ed551c2778747e9f64a34d3d8c1ec4  cfl.txt
058c6d12f5909f417591de761475822d7978ecb4d180f0f6384b9622a479abcf  layout.txt
```

## Paired wall times

On 2026-12-27 we ran the same six binaries on MrCharlie CPU 10 during an
exclusive benchmark window, locking its sibling CPU 34 as well. The solver
inputs were `3f2a305` and that revision plus the numerical changes in
`bc0e006` and `ab4a89c`. These times describe those inputs only. The
integrated checks below used separate builds. Executable hashes matched
before and after the run. All 12 pairs completed, alternating which build
ran first. Each invocation used a fresh process. Run these commands in
each build in the specified order for each pair (1 through 12).

```bash
build/cfl_probe 4
build/layout_tags --time "$pair" 5
build/cfl_steps --time 1
```

The [paired measurements](pairs.csv) give per-call times. The CFL key is
dimension/modes per axis/width/closure (0 resolved, 1 mixed, 2 cold),
in ns/cell. Layout keys give dimension/method/tag pattern, in ns/layout.
Step keys give integrator/rotating/subcycling, in ms/step. A zero flag
means off. The speedup is the median of 12 baseline/trial ratios. A value
below one means the trial took longer. Wins count strictly shorter trials.

| CFL grid | Resolved | Mixed | Cold |
|---|---:|---:|---:|
| 65² | 0.936× (5/12) | 1.658× (12/12) | 1.705× (12/12) |
| 16³ | 1.050× (12/12) | 2.302× (12/12) | 2.369× (12/12) |
| 17³ | 1.070× (12/12) | 2.278× (12/12) | 2.301× (12/12) |

The timed call to `beginStep` includes the snapshot. Each invocation checks
four calls against its initial step size. The largest improvements occurred
when the entropy branch evaluated powers. The resolved 2D case had a slower
median with mixed results across pairs.

| Layout | Front within tile | Front on tile edge | Grouped | Random |
|---|---:|---:|---:|---:|
| 128² patch | 1.770× | 0.985× | 3.769× | 0.977× |
| 128² octree | 1.210× | 0.972× | 3.440× | 0.966× |
| 32³ patch | 2.552× | 1.023× | 4.582× | 1.005× |
| 32³ octree | 2.215× | 0.992× | 3.136× | 0.960× |

Each layout time averages five constructions, excluding input copying and
result checks. All 96 grouped and within-tile front comparisons in the
table improved. For the 32³ grouped case the sort sees 2,048 runs from
49,152 tags. The random case has 32,714 runs from 32,768 tags, with little
work left to save. On the random 3D octree trial 11 of 12 pairs slowed.
The CSV also includes 1D, empty and sparse controls.

| Complete 3D step | Fixed, sync | Fixed, subcycled | Rotating, sync | Rotating, subcycled |
|---|---:|---:|---:|---:|
| RK | 1.0100× | 1.0047× | 1.0021× | 1.0010× |
| ADER | 1.0031× | 1.0003× | 1.0058× | 1.0014× |

Each mesh took one warm-up step and one timed step. The trial was faster
in 57 of 96 comparisons. The per-case medians were within about 1% of
parity. This does not establish a general whole-step speedup.

## Integration checks

A separate build on MrCharlie CPU 6 used the combined FO-CCZ4 and MCFLD
preview tree `c91ba352` (base `838e544`) plus both CPU changes and regression
tests. All four files above matched the frozen baseline exactly. The 54 tests
from `test_amr_hydro.cpp`, `test_amr_layout.cpp` and `test_rotating_hydro.cpp`
passed, including the mixed dual-energy row and the invalid repeated tile
regressions. This was a focused Release build with the HPX-only guard.

A second focused Release build on CPU 13 used preview `32e3440b` with
chemistry and multigroup updates plus `d5a593f`. All 54 tests and the HPX-only
guard passed again. The four baseline outputs matched byte for byte. At
integration (`05cacd0`) the 74 compiler-reported project inputs still
matched. The concurrent GPU gravity changes touched none of them.

## Follow-up trials

The [tag sampling and species arithmetic results](followup.md) include a
three-way comparison of the guard and the original layouts, plus strict
floating-point checks and paired timings for the species update. Both
experiments preserved the outputs, but neither justified a production change.
