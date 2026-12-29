# Release numerical diagnostics on MrCharlie

Measured on December 29, 2026, using the R18 source snapshot. The baseline
and candidate shared the same input files except for the diagnostic
cleanup. The candidate moves redundant diagnostics behind `NDEBUG` or
reuses checks on unchanged data. Admission, rollback and iteration limits
stay active.

## Measurements

Each entry is the median of ten runs. Negative changes mean less elapsed
time. The last column counts pairs where the candidate finished sooner.

| Workload | Unit | Before | After | Time change | Faster pairs |
| --- | --- | ---: | ---: | ---: | ---: |
| GR radiation frame | ns/frame | 129.56 | 98.61 | −23.89% | 10/10 |
| Four-bin dust radiation source | ns/source | 44.15 | 43.44 | −1.62% | 8/10 |
| Implicit M1 source | ns/node | 575.44 | 569.14 | −1.09% | 7/10 |
| Binary head-on evolution | ms/run | 107.90 | 106.99 | −0.85% | 6/10 |
| MCFLD packet transport | ns/event | 232.87 | 226.38 | −2.79% | 6/10 |
| MCFLD coupled diffusion and hydro | µs/step | 748.00 | 731.83 | −2.16% | 8/10 |

The GR frame gain was consistent across pairs. Timing variation overlaps
the smaller changes. These are CPU workload measurements. They cannot
establish a full simulation, GPU or distributed speedup.

## Method

- One hardware thread on an Intel Xeon Gold 5118 at 2.30 GHz, pinned to
  CPU 23 with sibling 47 reserved. Preflight idle fractions were 100%
  and 99%. GCC 13.3, C++23, `-O3 -DNDEBUG -march=native -fopenmp-simd
  -fno-fast-math -ffp-contract=off`. One warm-up of each executable,
  then ten pairs alternating the order of baseline and candidate.
- Each sample constructs 360,000 frames, evaluates 324,000 four-grain
  sources, solves 81,000 M1 nodes, and runs three width-24 head-on
  evolutions to time 0.4 with no observer or history. The M1 baseline
  uses the public solver and the candidate uses the internal AMR path
  with prevalidated parameters.
- Eight batches of 8,192 packets in a periodic 16-cell grid account
  for 356,848 transport events per sample. The coupled case advances
  150 steps of size 0.001 on a 32 by 4 by 1 diffusion grid.
- The driver rejects differing output checksums, packet event counts,
  random-state sums or coupled radiation substep and retry counts.
  Every measured signature matched. Separate checks compared the
  internal and public M1 updates on 512 inputs including the gas and
  radiation states, entropy tracer and nonlinear iteration count.
- With and without `NDEBUG`, all 17 MCFLD and 46 nodal hydro tests and the
  inspiral and head-on checks passed. AMR MHD, AMR radiation hydro,
  Schwarzschild and the GR unit test source passed syntax checks.
  Debug controls used `-O1 -UNDEBUG`.
