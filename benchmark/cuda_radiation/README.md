# Split M1 CUDA comparison

The baseline is AstroTiger `de832a853f87b5a92874cc5736c0c67c1565b315` and the
candidate is `12895e1ee61ccd0436ee796894b1514952b71f9a`. Run in an exclusive
GPU allocation on a single host with the usual Release dependencies, Python 3,
GNU time, and GNU-compatible linker wrapping. Use a fresh scratch directory with
this directory copied to `compare/`, full tracked source archives at `base/` and
`candidate/`, and optionally the integrated source at `main/`. For example,
start from the repository root with an already allocated GPU and a fresh `$work`.

```sh
git archive --prefix=base/ de832a8 | tar -xf - -C "$work"
git archive --prefix=candidate/ 12895e1 | tar -xf - -C "$work"
git archive --prefix=main/ e4882cd | tar -xf - -C "$work"
cp -R benchmark/cuda_radiation "$work/compare"
cd "$work"
SM=80 JOBS=4 bash compare/run.sh
```

Set `SM` for the allocated device. Optional inputs are `HPX_DIR`, `GTEST_SOURCE`
for an offline GoogleTest source directory, `CUDACXX`, `CUDAHOSTCXX` for the
nvcc host compiler, and `CXX` for the C++23 compiler. The focused build uses
`CMAKE_PROJECT_astrotiger_INCLUDE` to select the two CUDA sources and the
radiation test suite. Use its build directories for these checks only.

* `split` times stage preparation, one host input edit, packing, synchronous
  derivative evaluation, and unpacking. Each group uses a fresh grid after
  context warmup. The first call includes scratch setup. Warm calls alternate
  optical depths 0 and 8 with changing host data. Grid construction,
  initialization, teardown, and binary output are outside the interval.
  The paired comparison requires no CPU fallback. The verification run checks
  every returned derivative byte, including signed zero.
* `audit` wraps the CUDA allocation, copy and device query functions in a
  separate process. It counts requested live device bytes, excluding CUDA
  context, allocator granularity, module storage and host allocations. It
  injects failures at each allocation and synchronous copy, checks rejection
  and exact recovery, and changes the reported device ordinal while keeping
  the real GPU fixed. This tests the key without exercising a physical
  second device.
* `time.sh` uses six paired processes in alternating order, three fresh grids
  per size and process. Each measurement averages one first call or a block
  of warm calls. The 18 samples per size include three observations from
  each process. RSS is the whole-process high-water mark reported by GNU
  time. The driver has no inter-locality communication.

## Scope and ownership

Octo-Tiger's [hydrodynamics CUDA interface at 623bf699f](https://github.com/STEllAR-GROUP/octotiger/blob/623bf699f127b42910b2b3fec2e82896d80ef66f/src/unitiger/hydro_impl/hydro_cuda_interface.cpp#L35-L159)
uses recyclable host and device buffers and keeps fixed masks per device.
Its radiation kernel at this revision is empty. [Marcello et al.](https://arxiv.org/abs/2101.08226)
describe the HPX task model. [Daiß et al.](https://arxiv.org/abs/2210.06438)
combine GPU memory recycling with dynamic aggregation, and the
[HPX–Kokkos SYCL study](https://arxiv.org/abs/2303.08058) connects completion
futures to accelerator work. The split M1 API is synchronous and a grid has a
single mutable owner, so one set of reusable buffers per grid suffices.

Every call uploads the current modes, clears the device status and checks it
before publishing a derivative. The grid retains one exact-size workspace
after successful calls. A change of device ordinal, grid size or basis bytes
discards it before replacement. A copy starts empty and a move transfers the
workspace. Destroy the grid before resetting the CUDA context. The resident
scattering path drops split storage before allocating its five rows.
The gray M2/M3 interfaces lack a persistent solver owner, so this comparison
leaves them stateless. All numerical kernels are unchanged.

For a grid with *N* cells, let *C* and *B* be the byte sizes of one cell and
the basis. After a derivative the retained device payload is
*N* × (2*C* + 8) + *B* + 4 bytes. Limiter-only use needs one fewer cell array
until the first derivative. Each warmed grid also retains a host copy of the
basis for exact comparison, plus the buffer descriptors. Multiple live
solvers retain these amounts independently. Peak memory for a single split
derivative and memory retained across calls measure different costs.

## Quadro P400 verification

On MrCharlie, Release with CUDA 12.0.140, sm_61 and `--fmad=false`, the
six original tests passed on the baseline and all seven passed on the
candidate. Compute Sanitizer memcheck ran all seven candidate tests with
zero errors and zero bytes leaked. Each grid size passed five injected
allocation failures and four cold copy failures. The candidate also passed
three warm copy failures per size. The 20,444,160-byte paired derivative
dumps matched exactly, with SHA-256
`ab8685abba4a6100449abe8eab066831cbf546c5324161ec5008782d85077576`.
The integrated build `e4882cd` on main `4c6bc7f` repeated all seven tests,
the allocation and fault checks, and the exact comparison successfully.
The suite alternates M1, M2 and M3 for resident octants and checks fallback
for M2 and M3. Split M1 tests cover 2D and 3D, width changes from 3 to 5
and back, in-place basis edits, solver copies and moves, rejected inputs,
the standalone limiter, and switching between split and resident steps.

| Grid | Device peak, both (B) | Warm H2D baseline (B) | Warm H2D reused (B) | D2H, both (B) |
|---|---:|---:|---:|---:|
| 8² | 21,164 | 11,432 | 9,216 | 9,220 |
| 64² | 1,214,636 | 592,040 | 589,824 | 589,828 |
| 4³ | 56,076 | 35,080 | 20,480 | 20,484 |
| 16³ | 2,668,812 | 1,325,320 | 1,310,720 | 1,310,724 |

The baseline made five allocations and five frees per derivative. A cold
candidate derivative made five allocations. A warm one made none and
freed none. Warm uploads fell from two to one, saving 2,216 bytes in 2D
or 14,600 bytes in 3D. Both versions made two downloads on these smooth
inputs. A limited cell can trigger one additional scale-factor download.

## Exclusive timings on MrCharlie

The [raw samples](mrcharlie.csv) were collected on 2026-12-26 at 19:20 CST
on CPU 18 with the sibling idle. The GPU, core pair and global benchmark
locks were held. No other GPU clients were present. Both CPUs in the pair
were idle during preflight. The baseline ran first in odd-numbered pairs.
Times below are medians in microseconds per stage call. The speedup is the
ratio of medians. The final column counts faster candidate samples out of
18 for the first call and for warm calls.

| Grid | First baseline | First reuse | Warm baseline | Warm reuse | Warm speedup | Wins first / warm |
|---|---:|---:|---:|---:|---:|---:|
| 8² | 527.390 | 408.903 | 453.010 | 254.061 | 1.783× | 17 / 18 |
| 64² | 13,530.041 | 13,423.417 | 13,521.824 | 13,279.718 | 1.018× | 18 / 18 |
| 4³ | 825.804 | 713.110 | 765.941 | 566.673 | 1.352× | 18 / 18 |
| 16³ | 35,173.453 | 34,923.791 | 34,960.180 | 34,459.885 | 1.015× | 17 / 18 |

The first-call comparison includes the baseline frees. The candidate pays
those frees at solver teardown, outside the stage interval. Two first-call
samples were slower with reuse. The largest grids saved only 1.4–1.8% in
warm stage time. Whole-process median wall time including setup and teardown
fell from 1.85 s to 1.79 s. Maximum RSS across six processes was 159,084 KiB
and 159,072 KiB respectively. This small RSS difference gives no evidence
of a host memory reduction. The CSV repeats each process's wall time and
peak RSS on its rows. Count those once per version and pair.
