# M4 on the 1D Gaussian pulse

This study uses the production 256-cell problem at DG order 3, scattering
opacity 5, the original CFL and 64 polar nodes. The two end times are
0.01 (22 outer steps) and 0.2 (427 steps). The [earlier comparison](../README.md)
uses the general M4 state throughout.

## Why the full solver was running

On this pulse the initial intensity is isotropic, and both streaming along x
and isotropic scattering by stationary material preserve rotations around x.
In particular, the unit sphere trace and symmetry give
`Qxyy = Qxzz = (Fx - Qxxx)/2`. In the 25-component implementation each of
these retained components accumulated rounding error independently. The
symmetry test for M4 protects arbitrarily weak transverse skew, so a very
small mismatch where the odd moments are tiny can send the closure through
a 25-variable solve with 64 × 128 directions. M3 permits an absolute
mismatch on the energy scale.

[profile.py](profile.py) counts those dispatches on the original pulse. For
each M4 fallback it repeats the symmetry **test** on a copy, changing only
Qxyy to satisfy the identity. The actual solver always receives the
unmodified data. The maximum discrepancy is measured after dividing each
moment by the local energy.

## Symmetry in the state

The driver now uses `AxialM4State`, which evolves E, Fx, Pxx, Qxxx and
Rxxxx. Flux shifts these powers by one and obtains Sxxxxx from the same
slab inversion. The five moments determine every component by rotational
symmetry. This removes 80% of the state entries and stores one closure
component instead of nine. These counts refer to individual states and
closures. The reduced state is opt-in. A
general 1D problem can have transverse flux or skew and still uses
`M4State`.

The spatial discretization, time integrator, angular quadrature, limiter
and convergence tolerances stay fixed. For background, [Alldredge et al.](https://arxiv.org/abs/1306.2881)
discuss how changing quadrature can change the realizable set during
entropy inversion. [Alldredge and Schneider](https://arxiv.org/pdf/1501.03660#page=23)
describe the discrete slab moment set used in DG limiting.

### Dispatch counts before the change

| End time | Model | Closures | General closures | Admissibility checks | General check fits | Qxyy alone explains |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: |
| 0.01 | M3 | 90,112 | 0 | 113,664 | 0 | — |
| 0.01 | M4 | 90,112 | 23,034 | 113,664 | 0 | 23,034 |
| 0.2 | M3 | 1,748,992 | 0 | 2,187,264 | 0 | — |
| 0.2 | M4 | 1,748,992 | 364,124 | 2,187,264 | 219,050 | 219,158 |

The last column counts general **closures** for which that one replacement
passes the symmetry test. The maximum normalized Qxyy discrepancy grew from
4.39 × 10⁻¹⁶ in the short run to 8.74 × 10⁻¹³ in the full run. In the
latter, 144,966 closure decisions still failed at least one test after
the replacement. Adjusting only the Qxyy tolerance would miss those
cases and risk accepting physical skew. The symmetry-preserving state
cannot call the full-sphere solver for either closure or admissibility.

### M4 CPU samples

| Routine | Original through 0.01 | Original through 0.2 |
| --- | ---: | ---: |
| Sphere quadrature | 80.52% | 83.67% |
| Paired-direction weights | 8.01% | 8.50% |
| 25-variable solve | 4.44% | 3.82% |
| General entropy inversion, self | 2.96% | 2.76% |

These are flat self-time fractions from `gprof` on MrCharlie. Sampling
used the original comparison build at `ebdbb6d`. Both instrumented full
profiles reproduced the archived uninstrumented CSVs byte for byte.
CPU profiles were collected under shared load separately from the
performance measurements.

### A sufficient check for the discrete polar grid

After reducing the state, support checks took 19.57% of CPU samples.
The following sufficient test brought this down to 2.11%. It uses the
same moments as the existing continuous bounds and requires no lookup
table. [Infusino et al.](https://arxiv.org/abs/1504.02989) use expectations
of nonnegative polynomials for discrete moment problems. The specific
spacing bound below is derived here.

Let ⟨·⟩ denote expectation with respect to the normalized angular
distribution, with moments 1, f, p, q, r. Write b for the largest node,
g for the square of half the largest gap, and v = p − f². The solver
has already checked the continuous moment bounds and computed

- L = r − p² − (q − fp)²/v, the minimum mean square of a monic quadratic
- U = p − r − (f − q)²/(1 − p), the minimum of ⟨(1 − x²)(x − c)²⟩ over c.

For two adjacent-node pairs the facet polynomial is the product of two
chords, (x − c)² − h and (x − d)² − j, with h,j ≤ g. If v > g, each
chord has positive mean even at the largest gap. Increasing h and j
to g can only reduce the expected product. The resulting polynomial
is ((x − c)(x − d) − g)² − g(c − d)², whose expectation is at least
L − 4g. For the wraparound pair, the expectation of
(b² − x²)((x − c)² − h) is at least U − 4(1 − b²) − g, since
|x − c| ≤ 2. Positive margins certify all the facets at once. Cases
near either bound retain the individual chord checks.

A deterministic comparison with the previous chord test gave the same
classification for 262,144 mixtures of one to six directions including
poles, with zero or log-uniform isotropic weights from 10⁻¹⁴ to 1.
Of these, 179,954 were interior, 15,671 admissible on the boundary
and 66,519 rejected. The accelerated check left all five saved pulse
moments byte-identical to the reduced state with the original check.

## Accuracy

The 22-step M4 files matched byte for byte. At 427 steps the largest
absolute changes over all 256 cells were as follows.

| E | Fx | Pxx | Qxxx | Rxxxx |
| ---: | ---: | ---: | ---: | ---: |
| 7.82 × 10⁻¹³ | 5.70 × 10⁻¹³ | 4.64 × 10⁻¹³ | 3.65 × 10⁻¹³ | 3.03 × 10⁻¹³ |

Relative L1 errors use the independent [angular transport solution](../gaussian.py)
at 64 ordinates and 512 RK4 steps, with the energy floor excluded from
the normalization. The driver also prints telegraph differences, which
measure agreement with P1 and are unsuitable as a transport reference.

| M4 at t = 0.2 | Energy relative L1 | Flux relative L1 |
| --- | ---: | ---: |
| Original | 0.00098235272313362 | 0.0020886259057569 |
| Optimized | 0.00098235272312284 | 0.0020886259057678 |

The last digits above document solver agreement. The accuracy of the
reference itself is limited by discretization. [accuracy.py](accuracy.py)
also checks conservation, the grid, even/odd reflection, finiteness and
moment bounds. The M3 full profile was unchanged.

## Elapsed time

Median wall time of [three cyclically rotated rounds](samples.csv) on
MrCharlie, 27 December 2026 at 01:13 CST. Each solve used CPU 10 alone,
with sibling 34 idle. Host, worker and sibling were all over 99.6% idle
during the three-second preflight. The production binaries used the same
GCC Release flags, including `-O3 -march=native`. No profiler or output
files were active during the solves.

| End time | Steps | M3 | Original M4 | Optimized M4 |
| ---: | ---: | ---: | ---: | ---: |
| 0.01 | 22 | 74.59 ms | 2,970.94 ms | 84.90 ms |
| 0.2 | 427 | 2.2760 s | — | 2.4602 s |

At 22 steps the new M4 implementation was **35.0× faster** than the
original. At 427 steps it took **8.1% longer than M3**. The full M3
range was 2.255–2.276 s and the full M4 range was 2.445–2.467 s.
The reserved window was too short to rerun the original full pulse. The [earlier
453 s run](../pulse_shared.csv) used another CPU on a busy node, so
there is no matched full-duration speedup here.

The baseline is `3f2a305` and the optimized binary is `1358962` on
`3039e85`. Both M3 timings use the optimized build. Both full M3
profiles matched exactly, and the later combined M4 build reproduced
the optimized full pulse byte for byte.

## Reproducing the comparison

Use the [parent build instructions](../README.md) to build the Release
`gray_study` executable with GCC, Unix Makefiles and
`-DCMAKE_EXPORT_COMPILE_COMMANDS=ON`. Use separate build trees for the
old and new sources at `3f2a305` and `1358962`, respectively. In the commands below `OLD` and `NEW` are absolute
paths to those build trees, `ORIG` is the old source tree and `HERE` is
the absolute path to this directory in the worktree containing this report. Use an empty
working directory and one pinned CPU. Keep its sibling idle for timings.

```sh
mkdir original optimized profiling
for t in .01 .2
do
    mkdir "original/$t" "optimized/$t" "profiling/$t"
    (cd "profiling/$t" && python3 "$HERE/profile.py" "$ORIG" "$OLD" --time "$t")
    (cd "original/$t" && "$OLD/gray_study" gaussian_pulse 4 256 "$t" 0)
    (cd "optimized/$t" && "$NEW/gray_study" gaussian_pulse 4 256 "$t" 0)
    cmp "original/$t/gaussian_pulse_m4.csv" "profiling/$t/gaussian_pulse_m4.csv"
    python3 "$HERE/accuracy.py" "original/$t/gaussian_pulse_m4.csv" \
        "optimized/$t/gaussian_pulse_m4.csv" "$t"
done
python3 "$HERE/timings.py" "$OLD/gray_study" "$NEW/gray_study" --rounds 3 > samples.csv
```

The baseline profiler compiles copies of just the M3 and M4 slab files,
adds dispatch counters, and uses `-pg -no-pie` only at link time. This
gives program-counter samples without per-function call hooks. Read the
`m3.flat` and `m4.flat` files with the counts on stderr. For a sampling
profile of the new implementation, repeat the release link with
`-pg -no-pie` and a separate output name, run the pulse and use
`gprof -bp` on that executable and its `gmon.out`. Only the uninstrumented
binaries are used for timings. The driver runs once per sample with file
output disabled, records elapsed time inside the process, and checks the
expected step count in the harness.
