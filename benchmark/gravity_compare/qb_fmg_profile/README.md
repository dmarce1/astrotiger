# Where full multigrid spends its time on Queen Bee 4

**Improve the correction per cycle first.** With 256³ cells, 64 HPX
localities and four workers each, the periodic wave took nine fine
V-cycles after full multigrid (FMG) initialization. The isolated sphere
took fourteen. Two benchmark-only changes brought those counts down to
six and eight at the original 1e−11 residual target.

| 256³ at 64 × 4 | Production FMG | Weighted FMG | FFT4 | Time saved vs FMG | Weighted / FFT4 |
|---|---:|---:|---:|---:|---:|
| Periodic | 64.00 ms | **50.23 ms** | 13.81 ms | 21.5% | 3.64× |
| Isolated | 88.57 ms | **68.02 ms** | 45.88 ms | 23.2% | 1.48× |

These are warm solves on four nodes. FFT4 is still faster and more
accurate for both measured problems. Including acceleration readout, the
same three methods took 66.55, 53.39 and 26.27 ms periodic and 92.77,
72.20 and 54.42 ms isolated. Setup matters for one-off solves. The
isolated FFT constructor took 206.47 ms versus 1.81 ms for production
FMG. The isolated FFT uses a padded free-space convolution.

All changes here are confined to the benchmark. Production defaults
remain unchanged. The [first screen](screen.md) gives the motivation,
literature, full residual histories and the exact measured source revision.

## Which updates worked

Use one pre- and one post-sweep at the finest level and two of each
on intermediate levels. At widths ≥16, update both colors and their
reconstructed ghosts with `old + 1.15 * (GS - old)`, where GS is the
ordinary red-black Gauss–Seidel update. For the **periodic wave only**,
multiply the restricted defect by 1.10 on the first descent of each
fine V-cycle. Leave the FMG physical source, the bottom solve and the
convergence test unchanged. These weights add no fields, full-grid
passes or messages to any individual sweep.

[Paired measurements](paired/samples.csv) at 256³ and 64 × 4. Each entry
gives fine cycles and warm milliseconds. The original periodic schedule
already uses two intermediate sweeps. Isolated starts with one.

| Change | Periodic cycles / ms | Isolated cycles / ms |
|---|---:|---:|
| Production FMG | 9 / 64.00 | 14 / 88.57 |
| Only 1.10 correction | 7 / 55.12 | 13 / 85.68 |
| Two intermediate sweeps, unit weights | 9 / 65.40 | 13 / 102.29 |
| Two intermediate sweeps and 1.15 relaxation | 8 / 61.81 | **8 / 68.02** |
| Same with 1.10 correction | **6 / 50.23** | 10 / 83.39 |

The [first](convergence.csv) and [follow-up](paired/weights.csv) histories
show why another startup pass is a lower priority. The periodic residual
after FMG barely changed (7.21e−3 to 7.16e−3), yet the residual after
five cycles fell from 5.26e−8 to 8.94e−11. On the isolated sphere the
outer cell layer initially held 64% of squared residual. By cycle seven
it held only 0.30%. The last seven production cycles mostly reduced
interior defects. The weighted trial cut the late residual ratio from
about 0.23 to 0.07.

The periodic source is a single wave. The isolated source is a compact
sphere with degree-four multipole boundary conditions. The difference
between the two cases includes the source as well as the boundary.
Validate the proposed weights on mixed spectra, displaced and extended
sources and uneven partitions before considering a production option.

| Mesh | Boundary | Cycles | Weighted residual | FMG and weighted force error | FFT4 force error |
|---|---|---:|---:|---:|---:|
| 128³ | periodic | 10 → 6 | 7.80e−12 | 2.01e−4 | 1.93e−7 |
| 128³ | isolated | 15 → 9 | 1.27e−12 | 4.13e−4 | 2.01e−6 |
| 256³ | periodic | 9 → 6 | 3.98e−12 | 5.02e−5 | 1.21e−8 |
| 256³ | isolated | 14 → 8 | 7.78e−12 | 1.03e−4 | 1.26e−7 |

Force errors are relative L2 against the analytic fields. The weighted
iterations change low bits. The validator compared potential and force
errors before CSV rounding, with absolute tolerance 1e−10 and relative
tolerance 1e−7. FFT4 uses fourth-order force readout and a different
potential operator. The comparison fixes the mesh and source.

## Strong scaling

![Warm solves by physical core count for the periodic wave and isolated sphere](scaling.svg)

Timings in ms, averaged over two orders. Each order contributes the
median of three warm calls, using the slowest locality for each call.
Layouts are HPX localities × workers. The two weight choices were fixed
before this scaling run and retained across layouts.

| Grid | Cores | HPX layout | Periodic FMG | Weighted | FFT4 | Isolated FMG | Weighted | FFT4 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 256³ | 32 | 32 × 1 | 158.92 | 118.25 | 23.53 | 245.42 | 167.11 | 127.52 |
| 256³ | 64 | 32 × 2 | 137.83 | 100.66 | 19.51 | 205.94 | 132.63 | 101.34 |
| 256³ | 128 | 32 × 4 | 80.10 | 62.99 | 16.53 | 119.90 | 87.07 | 69.81 |
| 256³ | 128 | 64 × 2 | 106.28 | 68.38 | 14.88 | 131.65 | 91.08 | 63.92 |
| 256³ | 256 | 64 × 4 | 64.00 | 50.23 | 13.81 | 88.57 | 68.02 | 45.88 |
| 256³ | 256 | 128 × 2 | 111.67 | 63.65 | 21.26 | 119.80 | 83.66 | 49.62 |
| 128³ | 128 | 32 × 4 | 22.61 | 15.50 | 4.03 | 29.08 | 24.82 | 9.84 |
| 128³ | 256 | 64 × 4 | 29.79 | 18.10 | 6.35 | 33.50 | 27.29 | 10.06 |

Weighted FMG beat production FMG in **16 of 16** comparisons for each
boundary. It also beat the mean of the two bracketing controls inside
the diagnostic binary in every comparison. The two passes show some
noise. At 128 × 2 on 256³ periodic the production measurements were
116.22 and 107.13 ms. The weighted solves took 61.87 and 65.43 ms.

At 256³ going from 32 × 1 to 64 × 4 gives weighted FMG **2.35× periodic
and 2.46× isolated** speedup for eight times as many workers. With
256 cores, 128 × 2 costs 27% and 23% more than 64 × 4. At 128³, use
32 × 4 among the tested layouts. Doubling to 64 × 4 made each variant
slower.

## Why the gap persists

The FFT uses a forward and inverse transform pair. Every fine multigrid
cycle runs dependent face exchanges, transfers and a global convergence
decision. At 256³ and 64 × 4, mean initialization time was just 5.21 ms
periodic and 5.64 ms isolated, included in the phases below. Locality
zero participates on all levels and entered 150 and 124 face exchange
rounds respectively over the full baseline solve. The corresponding
FFT4 transform stages averaged 9.02 and 38.82 ms per locality.

The [profile](paired/phases.csv) shows mean milliseconds per locality
for the unweighted FMG algorithm at 256³. It averages both launch orders
and includes inactive localities. The total includes preparation,
restoration, boundary evaluation, interlevel routing and control work
omitted from the displayed columns. Different ranks can overlap useful
work and waits. A wait category is not a forecast of achievable savings.
Profiling and uninstrumented timings are separate measurements.

| Boundary | Localities × workers | Smooth | Face pack and replay | Face wait | Restrict and prolong | Inactive wait | Norm and vote | Mean total |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| periodic | 32 × 4 | 28.97 | 16.41 | 6.50 | 10.24 | 8.62 | 8.89 | 92.48 |
| periodic | 64 × 2 | 26.57 | 19.71 | 6.97 | 10.99 | 11.37 | 6.99 | 91.51 |
| periodic | 64 × 4 | 13.45 | 12.48 | 6.81 | 5.46 | 11.85 | 6.60 | 64.36 |
| periodic | 128 × 2 | 10.32 | 13.73 | 8.57 | 5.40 | 31.35 | 11.20 | 91.02 |
| isolated | 32 × 4 | 37.95 | 19.98 | 4.12 | 24.22 | 8.94 | 17.53 | 124.66 |
| isolated | 64 × 2 | 36.89 | 27.03 | 8.07 | 24.73 | 16.98 | 14.61 | 137.98 |
| isolated | 64 × 4 | 17.43 | 16.28 | 7.10 | 13.92 | 14.99 | 13.92 | 92.12 |
| isolated | 128 × 2 | 14.15 | 19.41 | 11.02 | 12.53 | 31.48 | 18.03 | 118.03 |

* **Thinner slabs lose parallel work early.** At 128 × 2 the first
  descent leaves just 64 active owners, whereas at 64 × 4 all 64 remain
  active. Average waiting for the returning coarse correction rose from
  11.85 to 31.35 ms periodic and 14.99 to 31.48 ms isolated. The smoother
  saved only about 3 ms on each problem.
* **Halo overhead grows even at fixed core count.** On the finest grid
  alone, [pack, wait and reconstruction](paired/levels.csv) rose from
  8.26 to 16.02 ms periodic and 13.43 to 24.90 ms isolated. At 64 × 4
  the full hierarchy spent more time packing, posting and replaying
  faces than waiting on faces. Based on rank placement, just 6.6% and
  4.9% of explicit payload crossed nodes. These are logical route
  estimates. They exclude headers, implicit collectives and verification.
* **The convergence vote remains.** Early rejection reduced local scans
  to 22% and 25% of the cells a complete scan would visit at every
  check. The global decisions, including arrival skew, still took
  4.98 and 9.06 ms per locality at 64 × 4. At 128 × 2 they took 10.23
  and 15.21 ms.

Explicit sends and logical decimal GB per 256³ solve on 64 × 4, including
same-node traffic. Extra intermediate work on the isolated solve explains
why the message count drops less than the cycle count.

| Boundary | Production FMG | Weighted FMG | FFT4 |
|---|---:|---:|---:|
| Periodic | 13,569 / 2.168 | 9,735 / 1.493 | 8,192 / 0.401 |
| Isolated | 12,735 / 2.674 | 11,956 / 1.913 | 8,130 / 1.326 |

### What to test next

1. Keep four or more planes per active locality where possible. Compare
   later ownership contraction against the added one-plane halo traffic,
   measuring both payload and message count. The owner waiting times
   suggest prioritizing the first descent and return.
2. Parallelize packing and reconstruction for large faces with the
   existing HPX workers. Leave small faces serial. Check the time of
   the final active owner as well as the mean.
3. Test a short initial block of cycles without convergence votes,
   preserving collective failure handling and requiring a full residual
   before success. Measure extra iterations for easy sources. This can
   address only part of the observed vote time.

## Reproduction

Start with the [source snapshot, build instructions, checks and initial
screen](screen.md#reproduction-and-checks). Keep both stdout and stderr
for the screens, for example redirect the first launch to
`p32.csv` and `p32.err`. Use separate directories for the two screens.
The two screen jobs evaluated 36 weight and schedule combinations.

### Scaling run

Job 1303119 refined the weights on the same layouts with the same
binaries. To reproduce it, repeat the screen command with this list.

```bash
export MG_LIST='w100_100_100_f w100_100_110_f w100_100_115_f w100_100_120_f w115_115_105_f w115_115_110_f w115_115_115_f w115_115_120_f w110_110_110_f w120_120_110_f w125_125_110_f w115_100_110_f w100_115_110_f w115_115_115_o w115_115_120_o w120_120_115_o'
```

Job 1303127 compared the controls, four diagnostic variants and FFT4
on qbd155–158, four Intel Xeon Platinum 8358 nodes. It used the same
binaries, sources, solver settings and stopping rule as the screens.
The [launcher](measure.sh) reverses layout order, executable order and
weight order on pass two. The periodic case always precedes isolated.
Production FMG precedes FFT4 inside the unmodified executable. Both
executables prime each boundary separately. The in-binary FMG controls
surround the probe variants so that code generation differences and
slow drift can be checked separately.

In a four-node allocation, run from the project root. Use the same
four-node launch environment as in the initial screen, with one physical core per
worker. Here `screen` and `refine` contain p32.csv, p64.csv and the
corresponding launcher stderr files p32.err and p64.err for the two
screens. The initial compact extraction needs only stdout.

```bash
bench="$PWD/benchmark/gravity_compare/qb_fmg_profile"
unset MG_COLOR
bash "$bench/measure.sh" "$build" "$build/raw"
mkdir -p "$build/checked"
cd "$build/checked"
python3 -B "$bench/summarize.py" "$build/raw" "$screen" "$refine"
```

[The checks](summarize.py) use the existing
[worker profile validator](../qb_mg_worker_profile/reduce.py). They
verify worker count, CPU masks, contiguous rank placement, exact
method coverage, relative residual and error norms, and repeatable
multigrid fields at each fixed partition and weight. They also check
every residual history against the reported final norm, verify phase
accounting and match explicit byte and packet counters to the solver.

[All screen rows](paired/pilot.csv) and
[all scaling samples](paired/samples.csv) include priming calls for
audit. Exclude those from comparisons. For each launcher order,
[phase views](paired/phases.csv), [level detail](paired/levels.csv) and
[startup diagnostics](paired/startup.csv) take the actual warm sample
with the median maximum solve time. Each level's timings average active
owners and report the inactive contribution separately per locality.
[Current](paired/convergence.csv) and [weighted](paired/weights.csv)
histories follow the first scaling pass on the four-plane layouts.
