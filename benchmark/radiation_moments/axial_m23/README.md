# Axial M2 and M3 on the 1D Gaussian pulse

The [M4 optimization](../axial_m4/README.md) also applies to M2 and M3.
The initial intensity is isotropic. Streaming along x and stationary,
isotropic scattering preserve rotations about x. The driver can therefore
evolve only the independent powers of the direction cosine μ.

| Model | Full state | Pulse state | Implicit scattering fields |
| --- | ---: | ---: | ---: |
| M2 | 9 | 3 | 8 → 2 |
| M3 | 16 | 4 | 15 → 3 |
| M4 | 25 | 5 | 24 → 4 |

Field counts refer to a single state or a single source array per stage and mode.
M4 already used the compact representation at the baseline commit.
M1 is unchanged. General 1D initial data can carry transverse moments.
The full tensor states remain available there and in higher dimensions.

## Checks used in the reduced states

[Monreal and Frank, Remark 3.3](https://arxiv.org/pdf/0812.3063#page=6)
describe the slab reduction. Write f, p, q for the energy-normalized
first, second and third moments along x. The M2 covariance is diagonal
with entries p − f², (1 − p)/2 and (1 − p)/2. Its existing slab
inversion still returns the third moment. In particular, for two
counterstreaming axial rays the third moment equals the first.

For M3, [Alldredge and Schneider, Appendix A](https://arxiv.org/pdf/1501.03660#page=23)
describe the discrete slab moment cone. The fixed polar grid has endpoints
±b. For each sign s = ±1, weighting by b + sμ gives mass A = b + sf,
first moment B = bf + sp and second moment C = bp + sq.
If the largest node spacing is h, the chord through neighboring nodes
lies at most h²/4 above μ² over that interval. When |B| < bA and
A(C − Ah²/4) > B² with a roundoff margin, the weighted second moment
is above the chord at B/A. Otherwise the code locates and tests the
actual chord. Both signs must pass. Checks for continuous support, exact
rays, unresolved averages and entropy inversion tolerances are unchanged.

[The support check](check_support.cpp) sweeps the first two normalized
moments and samples skewness both near the boundary and in the interior.
The classification agreed with testing every adjacent chord for all
85,554 inputs (34,834 interior, 50,720 unresolved). This test excludes
the analytic endpoints. Separate DG tests cover vacuum, exact beams,
boundary skew, unresolved cell means, rejected SIMD lanes, active limiting
and compact versus tensor coefficients for DG orders 1–4.

## Accuracy on the Gaussian pulse

Both builds used 256 cells, DG order 3, scattering opacity 5 and the
default 64-node polar grid. All eight CSVs were byte-identical before
and after the changes, including every saved higher moment. The
[raw errors](accuracy.csv) are fractions. The table gives relative L1
errors in percent against the [angular transport reference](../gaussian.py).

| End time | Model | Energy error | Flux error |
| ---: | --- | ---: | ---: |
| 0.01 | M1 | 0.0004763% | 0.1755% |
| 0.01 | M2 | 0.000005717% | 0.0001249% |
| 0.01 | M3 | 0.0000003073% | 0.000004159% |
| 0.01 | M4 | 0.000003884% | 0.000006758% |
| 0.2 | M1 | 11.6765% | 24.9642% |
| 0.2 | M2 | 0.9050% | 3.4927% |
| 0.2 | M3 | 0.2638% | 0.3206% |
| 0.2 | M4 | 0.09824% | 0.2089% |

For energy, the normalization uses the reference pulse above the
constant background of 0.0001. Flux uses its own absolute reference
norm. The reference evolves periodic Fourier modes with 64 angular
ordinates and 512 RK4 steps, then averages over each cell. At t = 0.2,
doubling both resolutions changed reference energy and flux by
3.19 × 10⁻¹¹ and 9.35 × 10⁻¹¹ in relative L1. The comparison checks
conservation, reflection, finite moments and moment bounds. The
driver's P1 telegraph diagnostic measures a different error.

M3 has the smallest errors at 22 steps. At 427 steps M4 cuts the M3
energy error by a factor of 2.69 and the flux error by a factor of 1.53.
These results include the numerical flux and time evolution of each scheme.

## Work removed by the optimization

In separate debugger runs of the original 427-step M2 and M3 pulses,
breakpoints at `radiation::closeM2`, `radiation::closeM3` and
`radiation::gray::fitM3` recorded zero calls. Both profiles matched
the uninstrumented output byte for byte. The full tensor baselines
already used the slab inversion throughout. The reduced state saves
work in fluxes, stage updates, scattering and admissibility checks.
[Original M4](../axial_m4/README.md) also had expensive general angular
fits triggered by rounding differences in transverse components.

## Wall time on a shared host

MrCharlie, Xeon Gold 5118, GCC 13.3 Release with `-O3 -march=native`,
fast math and contraction disabled in both builds. The baseline is
`339c545` and the optimized build is `a426b8d`. Measurements use one
hardware thread pinned to CPU 9. We reserved its sibling, CPU 33. The driver times
one solve per process with file output disabled, excluding process
startup. [Individual samples](samples.csv) cover six complete rounds at
t = 0.01 and five at t = 0.2. Each round rotates the six cases by one
position. The time limit ended the job before a sixth full round could
be recorded. We used all 66 completed samples. Speedup is the original
median divided by the optimized median.

**This was a shared-host measurement** on 27 December 2026 from
03:17 to 03:19 CST. Other jobs used the rest of the machine. During
a three-second preflight the host was 61.1% busy and CPUs 9 and 33
were 99.3% and 99.7% idle. From the start of the trials to retrieval,
the host was 66.3% busy and CPU 33 was 99.1% idle, using the idle
counter from `/proc/stat`. The one-minute load average went from 28.31
to 31.36 across 48 logical CPUs. Compare methods within this run.
Earlier quiet-host timings were taken under different conditions.

The 22-step rows are in **milliseconds**, the 427-step rows in **seconds**.

| End time | Model | Old median | New median | New range | Speedup |
| ---: | --- | ---: | ---: | ---: | ---: |
| 0.01 | M1 | — | 3.454 | 3.249–4.071 | — |
| 0.01 | M2 | 85.352 | 77.655 | 77.140–79.190 | 1.099× |
| 0.01 | M3 | 144.128 | 117.832 | 110.188–121.174 | 1.223× |
| 0.01 | M4 | — | 152.102 | 148.610–155.148 | — |
| 0.2 | M1 | — | 0.06188 | 0.06160–0.06400 | — |
| 0.2 | M2 | 2.86699 | 2.72042 | 2.70167–2.77107 | 1.054× |
| 0.2 | M3 | 4.59639 | 3.98495 | 3.97040–4.01228 | 1.153× |
| 0.2 | M4 | — | 5.15756 | 5.12371–5.17607 | — |

At t = 0.2 the median reductions in elapsed time were **5.1% for M2**
and **13.3% for M3**. Both were faster in every paired round at each
end time. M4 took 29.4% more time than optimized M3 for the full pulse.
M1 was fastest, with substantially larger errors. Ranges describe the
observed runs and do not estimate statistical uncertainty.

The axial solver was integrated at `836d837`. A subsequent arithmetic
update at `08cbf1b` is outside this timed comparison. The strict
integration check reproduced the evolved fields on all eight profiles
after the concurrent changes on `main` through `4957edb`.

## Reproduction

Follow the [parent study](../README.md) to build two `gray_study` targets
in separate Unix Makefiles build directories at `339c545` and `a426b8d`.
Use Release, native GCC, `-DCMAKE_CXX_FLAGS="-fno-fast-math -ffp-contract=off"`
and `-DCMAKE_EXPORT_COMPILE_COMMANDS=ON`. Use absolute paths for the old and
new build directories (`OLD`, `NEW`), the new source tree (`SRC`) and this
report directory (`HERE`). Run in a scratch directory with one CPU and
one BLAS thread. Reserve the physical core, keep its sibling idle and
record host load. Allow enough time to finish all rounds.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 "$HERE/compare.py" profiles "$OLD" "$NEW"
python3 "$HERE/compare.py" accuracy "$OLD" "$NEW" > accuracy.csv
python3 "$HERE/compare.py" timings "$OLD" "$NEW" --rounds 6 > samples.csv
```

To run the independent facet scan, compile `check_support.cpp` with
the flags from the `gray_study` entry for `m3_slab.cpp` in
`$NEW/compile_commands.json`, adding `-I"$SRC/src"`. From the build
directory repeat the link in `CMakeFiles/gray_study.dir/link.txt`
with the resulting object in place of `study.cpp.o` and a separate
output name. Run that executable without arguments.
