# Carbon Sedov with density-only limiting

Both fluxes reached t = 0.1 with near-roundoff reflection and transpose
errors, no retries, no one-sided positivity interventions and no full
resets. The density-only bound increased the number of partial repairs.
The shock peak rose and the density around r = 0.15 fell.

![Annular means, changes and symmetry histories](comparison.png)

## Matched experiment

The controls are the [guarded Saha runs](../README.md) with the Coulomb
correction disabled, carbon-12, ε = 0.0031622776601683794 and smooth
coupling of the density bound to momentum and energy. All four cases
use the same periodic 64² mesh, total-degree P2 DG, SSPRK3, eight neighbors
and initial fields. The two new cases use exactly the controls' EOS objects.

The usual slope limiter still acts on all fields. Only density receives
the additional bound from the eight neighboring means and the cell's own
mean. Momentum and energy skip this scaling. The separate positivity
repair still contracts **all** nonconstant conserved modes if needed
and rechecks the 16 Lobatto nodes. Neither stage changes the means.
Epsilon has no role once smooth coupling is disabled.

[Zhang and Shu, section 3](https://www.math.purdue.edu/~zhan1966/research/paper/euler.pdf#page=19)
also limit density first and then check the full state. Here the density
bounds come from neighboring cells and admissibility requires successful
Saha EOS recovery. This experiment makes no positivity theorem claim for
the tabulated EOS.

## Step counts, symmetry and positivity

| Flux | Bound | Steps | Peak mismatch | Final mismatch | Partial repairs | One-sided | Full resets |
|---|---|---:|---:|---:|---:|---:|---:|
| HLL | Smooth | 714 | 0.13668 | 0.06609 | 67,341 | 6,391 | 0 |
| HLL | Density only | 721 | 8.19 × 10⁻¹⁴ | 4.00 × 10⁻¹⁴ | 102,648 | 0 | 0 |
| HLLC | Smooth | 862 | 0.05928 | 0.05928 | 62,261 | 1,183 | 0 |
| HLLC | Density only | 856 | 1.26 × 10⁻¹³ | 6.86 × 10⁻¹⁴ | 122,384 | 0 | 0 |

Mismatch is the maximum absolute cell-mean density difference over
reflection in x, reflection in y and exchange of coordinates. The peak
covers all limiter visits. The final value uses the saved end state.
These tests measure the discrete symmetries of the square mesh.
They do not measure angular uniformity within a radial bin.

A partial repair has 0 < α < 1. A full reset has α = 0. Each event
counts once per cell per visit. One-sided means that any of the three
symmetry partners required no repair. Zero one-sided events allow small
differences in the nonzero factors applied to two repaired partners.
A zero density-bound factor alone is separate from a full positivity reset.

HLL required seven more steps (+0.98%) and HLLC six fewer (−0.70%).
HLLC still required 18.7% more steps than HLL. Partial repairs rose from
5.75 to 8.68 per thousand cell visits for HLL and from 4.41 to 8.72 for
HLLC. The density-only experiment preserves symmetry despite the higher
repair rate. This supports the diagnosis that the smooth coupling amplified
small differences in the original runs.

HLLC fell back to HLL at 59,792 of 84,148,224 face points (0.0711%),
up from 15,526 of 84,738,048 (0.0183%) with smooth coupling. These flux
fallbacks are distinct from cell positivity repairs.

## Final density

Values are annular means for bins of width 1/64 at the indicated centers.

| Flux | Bound | r = 0.0078125 | r = 0.1484375 | r = 0.2890625 | r = 0.3203125 |
|---|---|---:|---:|---:|---:|
| HLL | Smooth | 0.012642 | 0.036987 | 3.05650 | 1.28857 |
| HLL | Density only | 0.013053 | 0.032573 | 3.23698 | 1.18731 |
| HLLC | Smooth | 0.008417 | 0.039487 | 3.02520 | 1.41056 |
| HLLC | Density only | 0.008570 | 0.034892 | 3.22333 | 1.23862 |

All four profiles peak at 0.28125 ≤ r < 0.296875. The peak rises by
5.9% for HLL and 6.5% for HLLC. At r ≈ 0.15 the mean falls by 11.9% and
11.6%, respectively. Over the 45 equally weighted bins the mean absolute
change is 0.01064 for HLL and 0.01197 for HLLC. The difference between
the two solvers decreases from 0.01260 to 0.01120. These are differences
between numerical solutions. They do not establish which radial profile
is more accurate.

## Reproduction and verification

Use the archived sweep with completed `ionstudy/` and `bisection/`
directories. Set `here` to the absolute path of this directory in the
source tree. Run from a new sibling directory named `density_only/`.
The benchmark uses one HPX worker per run on MrCharlie. No timings are
inferred from shared-host runs.

```sh
python3 "$here/build.py" ../bisection >build.log
bash "$here/run.sh" hll
bash "$here/run.sh" hllc
python3 "$here/analyze_density.py"
python3 "$here/plot.py"
python3 "$here/archive.py"
```

The build changes the logging condition in a private header copy so
the density-only path also records symmetry and advances the visit ID.
It reuses the existing density-only implementation. No production defaults
change. The analyzer verifies EOS input hashes, byte-identical initial
states, steps and radial bins of both controls, final time, visit counts,
positive cell means, density bounds, and conservation. Both new runs
preserve total mass and energy to within 10⁻¹⁵ relative error.

[Summary](summary.csv) · [Profiles](profiles.csv) · [Differences](differences.csv) ·
[HLL steps](hll_steps.csv) · [HLLC steps](hllc_steps.csv) ·
[Control steps](../steps.csv)

`guard` denotes smooth coupling and `density` denotes density only.
