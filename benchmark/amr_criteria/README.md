# DG refinement at fixed memory and fixed error

Keep the current cell-mean jump criterion for these two tests. At the
memory used by the default settings it matched or beat all three alternatives
after tuning each threshold. On the aligned shock tube the two cell-local
indicators missed the initial discontinuities. Including face jumps in the
combined indicator fixed that problem.

We swept 12 thresholds per criterion on each of two 2D DG3 problems.
Each entry below is the best of the measured runs satisfying the indicated
upper bound. The limits are rounded up from the current jump criterion
at threshold 0.08. The jump column allows threshold tuning too. Error is
the integral of absolute density error over the unit square. Memory is
the peak increase in live C++ heap, including regrids, in MiB.

## Smallest density error under a memory cap

| Problem | Cap | Current jump | Guillet | Persson | Modal + face jump |
|---|---:|---:|---:|---:|---:|
| Smooth pulses | 3 MiB | 0.00014729 | 0.00014771 | 0.00022176 | 0.00014936 |
| Periodic Sod | 8 MiB | 0.00733125 | 0.01633514 | 0.01630536 | 0.00733125 |

The same runs win under the exact default memory caps. On Sod the
best Guillet and Persson runs used 6.038 MiB each. Spending the rest of
the budget on more aggressive refinement did not improve the error.
All 24 of those runs began with 576 cells. At their best thresholds,
jump and combined started with 4,320 cells. A face-aligned discontinuity
has zero nonconstant coefficients in each adjacent cell. Waiting four
steps to refine can lose accuracy before either modal sensor reacts.

## Smallest peak heap meeting a density error target

| Problem | Target | Current jump | Guillet | Persson | Modal + face jump |
|---|---:|---:|---:|---:|---:|
| Smooth pulses | 0.00015 | 2.648 | 2.648 | 8.679 | 2.648 |
| Periodic Sod | 0.0075 | 6.646 | — | — | 7.582 |

Dashes indicate that no sampled threshold met the target. For Sod the
combined criterion needed 14.1% more memory than the tuned jump criterion.
On the pulses, Persson needed 3.28 times the memory. The jump thresholds
giving minimum memory were 0.10 and 0.24 for pulses and Sod, respectively.

## Sensitivity to the limits

* The unmodified default at 0.08 used 2.923 MiB for error 0.000147488 on
  the pulses and 7.985 MiB for 0.00746566 on Sod. Using the exact default
  errors as ceilings keeps the Sod row unchanged. The pulse row becomes
  2.648, 3.362, 8.679 and 8.434 MiB, respectively. The discrete grid
  layouts and threshold spacing make a tight tolerance sensitive to small
  shifts in error.
* At a tighter pulse budget of 2,630,592 bytes (2.509 MiB), combined
  reduced the best sampled jump error by 39%. The best feasible jump
  run used only 1.530 MiB. There are gaps between attainable layouts
  and between sampled thresholds. We compare feasible runs directly
  without interpolating across those gaps.
* These are two short evolutions with a specific initial projection and
  regrid cadence. The results do not establish a universal ranking or
  a new production threshold.

## Checks and data

Both sweeps produced identical peak bytes, cell counts, step counts and
conservation diagnostics at each setting. The largest absolute change
in any conserved integral was 2.78e-15. Doubling samples along each
axis changed errors by at most 0.344% for the pulses and 0.00134% for
Sod, relative to the fine estimate. At combined threshold 1.4 the pulse
error moved from 0.000149964 to 0.000150393, crossing the target.
Treat sub-percent differences on that problem cautiously.

* [Method, references and reproduction steps](method.md)
* [All selected runs and ratios](matches.md) and [full precision comparisons](matches.csv)
* [Thresholds](thresholds.txt), [primary measurements](results.csv) and
  [coarser error samples](coarse_samples.csv). Both data files report
  peak process RSS separately, including runtime and allocator overhead.
* [Consistency checks](verify.py) verify the two datasets and independently
  compare the selected runs with every eligible measurement.
