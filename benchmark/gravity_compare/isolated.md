# Isolated multigrid and FFT gravity on MrCharlie

**For repeated solves on this sphere, use fourth-order FFT.** On eight
cores at 128³, it took 129.1 ms per warm solve versus 267.0 ms for
distributed multigrid (MG). The FFT had 205 times smaller relative
force error. For a **single solve** at the same width and core count,
MG finished first because it avoids the FFT kernel setup.

The [39 measurements](isolated.csv) cover three grid widths and one,
two, four and eight HPX localities on one CPU socket. This measures
single-node strong scaling. Different source shapes, especially mass
near the box corners, can change the accuracy comparison.

![Warm isolated solve times by grid size and locality count](isolated.svg)

## Warm solves

All times are milliseconds. Speedup divides the one-locality time by
the eight-locality time for the same implementation. Efficiency divides
that speedup by eight.

| Width | Solver | 1 | 2 | 4 | 8 | Speedup | Efficiency |
|---:|---|---:|---:|---:|---:|---:|---:|
| 32 | FFT2 | 4.275 | 2.423 | 1.569 | 1.38 | 3.10× | 38.7% |
| 32 | FFT4 | 6.982 | 3.902 | 2.407 | 1.742 | 4.01× | 50.1% |
| 32 | MG | 14.56 | 19.01 | 22.82 | 24.4 | 0.60× | 7.5% |
| 64 | FFT2 | 42.22 | 23.37 | 13.7 | 7.692 | 5.49× | 68.6% |
| 64 | FFT4 | 67.93 | 36.96 | 21.3 | 12.14 | 5.60× | 70.0% |
| 64 | MG | 106.9 | 74.09 | 60.92 | 49.15 | 2.17× | 27.2% |
| 128 | FFT2 | 448.2 | 243.5 | 139 | 93.91 | 4.77× | 59.7% |
| 128 | FFT4 | 700.7 | 371.2 | 206.6 | 129.1 | 5.43× | 67.8% |
| 128 | MG | 940.1 | 543.7 | 346.3 | 267 | 3.52× | 44.0% |

The separate optimized **serial** MG control took 6.46, 45.77 and
495.48 ms at 32³, 64³ and 128³. Distributed MG first beats this control
at four localities on 128³, reaching 1.86× the serial throughput at eight.
On both smaller grids serial MG wins over every distributed MG placement.

## Accuracy

Relative L2 errors compare the potential and all three force components
with the analytic sphere, accumulated in long double. The table shows
one locality. Across all placements, each displayed error changed by
less than 2e-19 in absolute terms. MG matched the serial cycle count and
reported residual at every width. Its largest absolute difference from
the serial relative errors was below 2e-20.

| Width | Solver | Potential L2 | Force L2 | Cycles | Relative residual |
|---:|---|---:|---:|---:|---:|
| 32 | FFT2 | 8.490e-9 | 1.155e-2 | — | — |
| 32 | FFT4 | 8.490e-9 | 4.970e-4 | — | — |
| 32 | MG | 1.279e-3 | 6.614e-3 | 12 | 5.27e-12 |
| 64 | FFT2 | 3.313e-11 | 2.909e-3 | — | — |
| 64 | FFT4 | 3.313e-11 | 3.199e-5 | — | — |
| 64 | MG | 3.183e-4 | 1.653e-3 | 12 | 7.47e-12 |
| 128 | FFT2 | 1.277e-13 | 7.284e-4 | — | — |
| 128 | FFT4 | 1.279e-13 | 2.014e-6 | — | — |
| 128 | MG | 7.946e-5 | 4.133e-4 | 12 | 9.37e-12 |

FFT2 is fastest at each fixed width but has higher force error than MG.
FFT4 beats both MG error targets at every width. If grid size can vary,
FFT4 at 64³ also beats both MG errors at 128³. On eight cores, that
comparison gives 12.14 ms versus 267.04 ms, a 22.0× advantage. A coupled
hydrodynamics calculation may require the finer mesh independently.

## Setup and scaling limits

| 128³ on 8 cores | Setup | First solve | Setup + first | Warm |
|---|---:|---:|---:|---:|
| FFT2 | 195.90 | 94.89 | 290.80 | 93.91 |
| FFT4 | 277.20 | 135.28 | 412.48 | 129.10 |
| MG | 1.40 | 267.59 | 269.00 | 267.04 |

Using setup plus first solve and the warm medians for subsequent solves,
FFT4 overtakes MG on the third solve at 128³ and eight cores. The
two-solve estimates are close (542 vs 536 ms), so the crossover can vary.

With eight localities at 128³, the largest per-owner outgoing payloads
were 16.81 MB for MG and 17.42 MB for FFT4. MG sent up to 1,011 logical
packets per owner compared with 16 FFT4 blocks before strip splitting.
MG repeatedly exchanges red and black faces across five distributed
levels. The small grids leave little interior work to overlap with these
exchanges. The 128³ moment fold and face evaluation took 14.62 ms at
eight localities, about 5.5% of warm MG time. Even eliminating that
cost would leave most of the gap. Two promising optimizations are
porting the serial packed SIMD row kernels and reducing synchronization
on the smaller coarse grids. These counters do not measure network
latency or attribute time to individual stencil loops.

## What runs on each locality

The [slab solver](../../include/amr_poisson.hpp) solves the second-order
seven-point Poisson equation on a 3D cube. It retains the source mean and
the absolute potential. [Tomida & Stone](https://arxiv.org/abs/2302.13903)
also use multipoles for open self-gravity boundaries in Athena++.
Here the [existing multipole recurrence](../../src/gravity_multipole.cpp)
sets the finest face ghost values once per solve. The fixed potential
lies half a finest cell beyond the box. On a coarse grid of width
`m` the exterior correction is `(m - n)/(m + n)` times its adjacent
interior correction, so linear interpolation gives zero at the original
prescribed location.

* The running moment sum visits contiguous slabs in global source order.
  Each packet contains the maximum squared source radius and `(l + 1)²`
  real harmonic coefficients through degree `l` (208 bytes for degree
  four). The final owner sends the aggregate to the others. Each rank
  evaluates only its own faces. This preserves the serial fold at the
  cost of serializing part of each solve.
* Paired x planes keep each 2³ restriction block on one owner.
  Direct HPX channels send one updated color per interior interface
  while slab interiors are smoothed. Coarsening transfers only the
  necessary slices. Coarse owners can be idle and rejoin on the way up.
  Coarse levels of width four or smaller default to one owner.
* A maximum of local defect norms can reject a cycle early. For a
  candidate endpoint the running squared norm passes through all
  active slabs in order. The stopping criterion is a relative residual
  of 1e-11. The measured field errors above are against the continuum
  solution, independently of that stopping test.

The implementation covers the CPU static multipole problem in three
dimensions. Keep the source inside the innermost evaluation sphere.
`outsideExpansion()` flags mass at or beyond this radius. James screening
and higher-order distributed multigrid are outside this solver's scope.
The FFT comparison uses [pruned hpxfft](pruned.md) with the free-space
Green function. FFT2 and FFT4 refer to the centered gradient order.

## Reproducing the measurements

Configure [distributed gravity](../../README.md#fourier-gravity), then use
the [benchmark launcher](launch_distributed.sh) with the assigned logical
CPU IDs. The example uses one HPX locality and one worker per physical
core. Only HPX communicates between localities.

```bash
export FFT_ISOLATED=1 FFT_REPS=3 HPXFFTW_STRIP_KIB=512
cpus=(12 13 14 15 16 17 20 21)
for width in 32 64 128; do
    for sites in 1 2 4 8; do
        FFT_N="$width" bash benchmark/gravity_compare/launch_distributed.sh \
            ./build-fft/gravity_scaling "${cpus[@]:0:sites}"
    done
done
```

The fixed [sphere](../../include/gravity_problem.hpp) has mass 0.75,
radius 0.75, box length 2 and G = 1. Its density is proportional to
`(1 - (r/R)²)⁶` inside the sphere and zero outside. One case uses one
solver instance. The driver fills the density before synchronizing.
Each sample measures the maximum elapsed time across ranks for the
solve and all three acceleration components, including communication.
It excludes density generation, analytic comparison, HPX startup and
disk I/O. Constructor time and the first solve are separate. Warm
times are medians of the three subsequent solves. For an accuracy-only
check set `FFT_REPS=0`.

The [CSV](isolated.csv) gives times in milliseconds. `boundary_ms` is
the median maximum time spent forming multigrid moments and faces,
including waits. `max_bytes` and `max_packets` are independent maxima
of per-owner outgoing logical payload counts from the last solve.
They exclude HPX collective internals and transport overhead. FFT counts
peer blocks before packet splitting. The serial control runs only at
one locality. Its optimized local kernels differ from the distributed
code running at one locality.

## Verification and run record

The [distributed tests](../../tests/test_gravity_distributed.cpp) ran on
one, two and three localities. They compare the owned potential and all
force components with serial MG, including physical faces and slab cuts,
with a tolerance of 1e-12 times the larger of one and the reference
magnitude. They cover asymmetric compact data, a corner impulse, degrees
0, 4 and 8, empty and uneven slabs, a zero reset, rejection of a nonfinite
source on one owner and exact repeatability of the potential after recovery.
The driver checks exercise the distributed multipole solve and rejection
of an unsupported gradient order.

Exclusive CPU run on 2026-12-28, 12:41:26–12:42:04 CST, including the
three-locality check. All listed physical CPUs were in socket 1. The
whole node was 99.80% idle at preflight and every reserved hardware
thread was at least 97.67% idle. Measurements used OctoII `54bd4d3`,
[hpxfft `b65d666`](https://github.com/dmarce1/hpxfft/commit/b65d666ee6cf7cbab2a0ff4461d8f7f667e0fbbd)
and the existing local C FFTW archive with rebuilt HPX bindings.
OctoII used release settings with `-march=native -fno-fast-math -ffp-contract=off`.
The SHA-256 of `gravity_scaling` was
`a1632bf4a4eec06d72f13583fdd9a91c7cd4f2706470cb028fae4e1480e0c51d`.
