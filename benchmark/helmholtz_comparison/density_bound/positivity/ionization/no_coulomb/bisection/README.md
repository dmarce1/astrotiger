# Carbon Sedov with bisection after a stalled Saha inversion

Both fluxes reached t = 0.1 with their previous step counts, no retries
and no full resets. Bisection removed the large early HLLC asymmetry at
step 29. The maximum final mismatch fell 51% for HLLC and rose 30% for HLL.
The annular mean density changed little for either solver.

![Radial density, changes and symmetry](comparison.png)

## Symmetry and positivity

For each limiter visit, the error is the maximum absolute difference of
cell-mean densities across the two coordinate reflections and exchange
of x and y. The peak uses all visits. The final error uses the saved
end state. A partial repair scales the higher modes by 0 < α < 1. It is
one-sided if any of the three partners is untouched on that visit.
A full reset sets α to zero.

| Flux | Inversion | Steps | Peak error | Final error | Partial repairs | One-sided | Full resets |
|---|---|---:|---:|---:|---:|---:|---:|
| HLL | Previous | 714 | 0.12815 | 0.05078 | 66,878 | 6,744 | 0 |
| HLL | With fallback | 714 | 0.13668 | 0.06609 | 67,341 | 6,391 | 0 |
| HLLC | Previous | 862 | 0.24657 | 0.12091 | 64,493 | 3,913 | 0 |
| HLLC | With fallback | 862 | 0.05928 | 0.05928 | 62,261 | 1,183 | 0 |

At HLLC step 24 stage 3 the error fell from 1.92 × 10⁻¹² to 2.33 × 10⁻¹⁴.
At step 29 stage 2 it fell from 6.41 × 10⁻⁸ to 2.35 × 10⁻¹⁴.
The first one-sided repair shifted from step 466 stage 2 to step 575 stage 3.
The first error over 0.001 shifted from step 495 to 599. Late-time
asymmetry remains, with the largest final difference at cells (31,13)
and (32,13), near r = 0.289. The final transpose error rose from 0.00855
to 0.03619 even as the larger reflection errors declined. HLLC reverted
to HLL at 15,526 of 84,738,048 face points, down from 15,745.

For HLL the first one-sided repair moved from step 159 to step 205.
The density mismatch still exceeded 0.001 at step 183 and the largest
final difference remained at (29,48) and (34,48), near r = 0.261. Fewer
one-sided interventions did not guarantee a smaller maximum error.

## Final density

The columns give annular means at the indicated bin centers. All four
profiles peak in the same bin, 0.28125 ≤ r < 0.296875.

| Flux | Inversion | r = 0.0078125 | r = 0.1484375 | r = 0.2890625 |
|---|---|---:|---:|---:|
| HLL | Previous | 0.012651 | 0.036985 | 3.05612 |
| HLL | With fallback | 0.012642 | 0.036987 | 3.05650 |
| HLLC | Previous | 0.008417 | 0.039478 | 3.02295 |
| HLLC | With fallback | 0.008417 | 0.039487 | 3.02520 |

The largest change over all 45 bins was 0.000555 for HLL and 0.002252
for HLLC. The mean absolute change was 0.0000462 and 0.0001611,
respectively. The mean absolute difference between the two new profiles
was 0.01260. The mean profile is less sensitive to the inversion than
to the flux, and it averages over angular differences.

Each case used one HPX worker on MrCharlie, a periodic 64² grid, total-degree
P2 DG, SSPRK3, the eight-neighbor density bound, the same smooth factor
with ε = 10⁻²⋅⁵ = 0.0031622776601683794, and the same conservative
positivity scaling. The initial fields matched their controls byte for
byte. Relative drift in total mass and energy stayed below 5 × 10⁻¹⁶.
HLLC was paused and resumed in memory for shared timing work. No timing
claims are made here.

## Reproducing the experiment

The simulation uses the archived carbon-12 Saha implementation from
`28c05ad` and the [previous Coulomb-off build](../README.md). The
[small patch](inversion.patch) changes only the temperature iteration
in `invertSaha`, matching the production fix in `bfb5cbc`. Coulomb remains
enabled in production. The only experimental change relative to the two
Coulomb-off controls is how the solver handles a stalled inversion.

The original Newton path takes up to 80 evaluations. A nonpositive derivative
or an out-of-bracket proposal already caused a geometric midpoint step.
A Newton step could stay in bounds and oscillate between the ends for the
entire budget. Previously that meant a failed recovery that the limiter
treated as inadmissible. The new tail bisects the remaining interval in
log temperature for up to 56 additional evaluations. It keeps the relative
residual test of 2 × 10⁻¹² and the checks for positive pressure, energy,
heat capacity and squared sound speed. A collapsed bracket alone never
qualifies as a root.

An early experiment forcing midpoint steps on residual oscillation
changed which roots were recovered around the Coulomb switch. The final
version preserves the original successful path. Only complete runs with
the final version are included here.

Use a new `bisection/` directory beside the completed `no_coulomb/`
and `ionstudy/` controls. Set `here` to the absolute path of this
repository directory and run the following from the new directory.

```sh
bash "$here/build.sh"
bash "$here/../../run.sh" carbon_saha hll
bash "$here/../../run.sh" carbon_saha hllc
python3 "$here/analyze_guard.py"
python3 "$here/plots.py"
python3 "$here/archive.py"
```

The build reuses the same Sedov and EOS adapter objects, relinking only
the recompiled Saha object. [The check](check.cpp) exercises archived
rejected states, a reflected partner and a cold state near the 1,000 K
table boundary. The analysis checks identical input fields, positive
internal energy and density, conservation, final time, full visit coverage,
and the earlier controls against their published summaries, step
histories and profiles.

[Summary](summary.csv) · [Step history](steps.csv) ·
[Annular profiles](profiles.csv) · [Density differences](differences.csv).
`off` denotes the previous no-Coulomb case and `guard` the new case.
The radial comparison weights each of 45 equal-width bins equally. The
grid comparison weights each of 4,096 cells equally. Neither is a measure
of the absolute physical accuracy of the EOS.
