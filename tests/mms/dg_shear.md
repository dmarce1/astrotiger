# Density in the oblique Helmholtz shear

**The DG mass flux produces a density error even with burning disabled.**
For the [reacting shear](dg.md) we measured nearly the same error with both
source half-steps disabled. In that control the solver still transports
all 13 species, uses the local Helmholtz EOS and evaluates HLLC fluxes.
The uniform 98% He-4 and 2% C-12 mixture must be initialized with the
reacting setup first. Switching the initialization itself to passive
species would introduce composition bands.

## Same initial condition, with and without burning

The relative L2 density errors at t = 0.01 differ by at most 3.27 parts
per million across all 12 comparisons. The number of steps matches in
each pair. With burning off the accumulated heat is exactly zero and
the maximum sampled fraction error relative to the largest exact fraction
is below 10⁻¹². The partial-density error follows the gas density error.

| DG order | Burning on, 16³ | Burning off, 16³ | On, 8³ → 16³ | Off, 8³ → 16³ |
| --- | ---: | ---: | ---: | ---: |
| 1 | 2.093043e−6 | 2.093047e−6 | 0.864777 | 0.864777 |
| 2 | 1.967516e−4 | 1.967517e−4 | 0.841591 | 0.841591 |
| 3 | 1.962108e−5 | 1.962111e−5 | 2.046222 | 2.046220 |
| 4 | 1.442299e−6 | 1.442300e−6 | 3.073166 | 3.073165 |

[Burning on](dg_reacting.csv) · [Burning off](dg_passive.csv)

## Where compression begins

For phase s = x + y + z − 0.15 t the components satisfy
v_x(s) + v_y(s) + v_z(s) = 0.15, so the analytic divergence is zero.
The L2 error in the initial density is at most 7 × 10⁻¹⁷. Projecting
each momentum component separately on each cell leaves different traces
of the normal momentum on opposite sides of a face.

The first unlimited RK stage returns an increment. Divide its density
component by the step size to get the actual semidiscrete rate R with
no RK recombination or burning. For each Legendre mode, compare R with
the sum of two terms computed directly from the initial momentum modes.

* V is minus the divergence inside the cell.
* J is the face correction obtained by replacing each cell's own normal
  momentum trace with the arithmetic mean of the two traces. For a normal
  mode of degree j, this contribution is
  −(2j + 1) [δF₊ − (−1)ʲ δF₋] / h, where δF is the average minus the
  interior trace in the positive coordinate direction.

R − V − J measures the remaining difference from using the actual HLLC
flux. All norms below are absolute L2 norms in the unit cube. Ratios
are norms of fields, so the columns need not sum to one.

| DG order, 16³ | ‖R‖₂ | ‖V‖₂ / ‖R‖₂ | ‖J‖₂ / ‖R‖₂ | ‖R−V−J‖₂ / ‖R‖₂ | Highest degree / ‖R‖₂ |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 | 2.0930e−4 | 0 | < 10⁻¹² | 1 | 1 |
| 2 | 2.4030e−2 | < 10⁻¹² | 0.9992 | 0.0410 | 1.0000 |
| 3 | 2.7547e−3 | 0.0059 | 0.9968 | 0.0659 | 0.9849 |
| 4 | 2.0776e−4 | 0.1809 | 1.0282 | 0.0829 | 0.9535 |

For DG2–4 the cell-mean rate is below 0.1% of the total norm on 16³.
The compression mainly excites the highest-degree modes. At DG1 the
centered term cancels by symmetry and the small rate comes from the
Riemann flux correction. DG1 already meets the target on 8³ → 16³.

[Full first-stage measurements](dg_shear_rate.csv)

## Why the first density derivative loses one power of h

A degree p−1 approximation can leave an O(hᵖ) error in a face trace.
The surface term above multiplies it by 1/h. For the diagonal shear,
even a centered mass flux leaves a nonzero O(hᵖ⁻¹) derivative in the
highest modes. For example, at DG2 the leading centered-flux contribution
to the slope in direction j is h vⱼ″(s) / 2. It comes from the omitted mixed
second derivatives on the transverse faces. The mean cancels to this order.

[An independent calculation](shear_projection.py) projects the single
complex Fourier harmonic with the same p-point Gauss rule, using the
weak form of the mass equation. Like the DG wave analysis by
[Hu and Atkins](https://www.sciencedirect.com/science/article/pii/S0021999102971846),
this calculation isolates the spatial operator. It does not evolve a solution.
Each extra cell along any axis contributes only a phase shift. This
lets us evaluate the initial divergence at smaller h without allocating
a larger grid. The comparison replaces only the normal trace with the
exact wave value, keeping the same tangential quadrature.

| DG order | Solver ‖R‖₂ at 16³ | Centered traces | Analytic trace | Centered rate, h = 1/128 → 1/256 |
| --- | ---: | ---: | ---: | ---: |
| 2 | 2.4030e−2 | 2.4009e−2 | 5.4326e−5 | 0.999 |
| 3 | 2.7547e−3 | 2.7487e−3 | 1.4843e−6 | 1.999 |
| 4 | 2.0776e−4 | 2.0705e−4 | 3.1284e−8 | 2.999 |

The analytic trace is a diagnostic intervention. It would require knowing
the solution in advance. The test leaves the production flux unchanged.
The distinction between cell divergence and normal jumps is also used
by [Fehn et al.](https://www.sciencedirect.com/science/article/pii/S0021999118304157)
in incompressible DG. Here it diagnoses a compressible flow.

## End-time dependence

The initial spatial rate and the convergence order of the evolved
solution are different quantities. Initially the change in density is
approximately t R. The original study stops after one to three steps,
including just **one** DG4 step on each mesh. Extending the end time
while holding it fixed across meshes gives these no-burn density rates.

| End time | DG1 | DG2 | DG3 | DG4 |
| --- | ---: | ---: | ---: | ---: |
| 0.01 | 0.865 | 0.842 | 2.046 | 3.073 |
| 0.05 | 0.884 | 1.245 | 2.631 | 3.571 |
| 0.20 | — | 1.534 | — | — |

All rates use 8³ → 16³, CFL 0.5 and the full polynomial. At t = 0.05
DG3 and DG4 meet their targets. DG2 first clears its 1.5 target in this
series at t = 0.2, with 15 and 29 steps on the two meshes. A very short test
of this initially constant field is sensitive to the projected face
error. It does not determine the asymptotic rate of the split reaction
integrator. Neither solver fluxes nor the acceptance thresholds changed.

## Burning restored at t = 0.2

On 8³ → 16³, **DG2–4 meet the density and partial-density targets**.
Only DG1 and DG2 meet the mass-fraction targets. The [raw measurements](dg_reacting_02.csv)
include all 12 runs with CFL 0.5. A dagger marks a relative L2 rate
below the existing p−0.5 threshold.

| Field | Refinement | DG1 | DG2 | DG3 | DG4 |
| --- | --- | ---: | ---: | ---: | ---: |
| Density ρ | 4³ → 8³ | 0.42065† | 0.27073† | 2.72818 | 4.04899 |
| Density ρ | 8³ → 16³ | 0.41526† | 1.53355 | 2.76385 | 3.60728 |
| Partial densities ρX | 4³ → 8³ | 0.42068† | 0.27074† | 2.72816 | 4.04897 |
| Partial densities ρX | 8³ → 16³ | 0.41526† | 1.53354 | 2.76384 | 3.60725 |
| Mass fractions X | 4³ → 8³ | 0.72078 | 0.28575† | 2.82375 | 3.19385† |
| Mass fractions X | 8³ → 16³ | 0.94512 | 1.68356 | 2.02504† | 0.06774† |

The 16³ relative L2 errors use the full polynomials at 125 Gauss points
per cell. Each species column combines all 13 isotopes in one norm.
We divide each reconstructed partial density by the local density at
each point to measure X. The reference has ρ = 1 and uniform fractions
from one isochoric burn over the full 4 × 10⁻⁸ s with the same network.

| DG order | Steps at 16³ | Density ρ | Partial densities ρX | Mass fractions X |
| --- | ---: | ---: | ---: | ---: |
| 1 | 10 | 2.649648e-05 | 2.649473e-05 | 6.592005e-08 |
| 2 | 29 | 5.557101e-04 | 5.556628e-04 | 7.093481e-08 |
| 3 | 47 | 3.763548e-05 | 3.763298e-05 | 8.871191e-09 |
| 4 | 13 | 2.071207e-06 | 2.071091e-06 | 7.359925e-09 |

With exact fractions X★, the partial-density error is
(ρ − 1) X★ + ρ (X − X★). The density term dominates here. Across all
12 cases the relative L2 errors in ρX and ρ agree to within 0.01%.
For DG2 the fine density rate is 1.53355 with burning and 1.53354
[without burning](dg_passive.csv), with 15 and 29 steps in both runs.

The DG4 mass-fraction error falls only from 7.71372 × 10⁻⁹ to
7.35993 × 10⁻⁹ on the last doubling. DG3 still reduces that error
by a factor of about four. These fixed-CFL runs vary space and time
steps together, so they cannot isolate the cause of the low rates in X.

## Reproduce

Use the [DG build](dg.md#run) with Helmholtz and aprox13. Omit
`--check` to keep all coarse and fine errors in the output regardless
of the observed slope.

```sh
dg=build-dg/tests/mms/mms_dg
for t in 0.01 0.05; do
    "$dg" --hpx:use-process-mask --physics=hydro+passive --min-width=4 \
        --max-width=16 --final-time="$t" --cfl=0.5 >"passive-$t.csv"
done
"$dg" --hpx:use-process-mask --physics=hydro+passive --min-width=4 \
    --max-width=16 --final-time=0.2 --order=2 >passive-0.2.csv
"$dg" --hpx:use-process-mask --physics=hydro+passive --min-width=4 \
    --max-width=16 --initial-rate >dg_shear_rate.csv
"$dg" --hpx:use-process-mask --physics=hydro+nuclear --min-width=4 \
    --max-width=16 --final-time=0.01 >reacting.csv
"$dg" --hpx:use-process-mask --physics=hydro+nuclear --order=0 --min-width=4 \
    --max-width=16 --final-time=0.2 --cfl=0.5 >dg_reacting_02.csv
python3 tests/mms/shear_projection.py
```

The [passive results](dg_passive.csv) combine the three end times.
They were measured with one HPX worker on Sagan using a focused driver
for the same 3D solver, GCC 15.2 and `-O2 -DNDEBUG`. The initial-rate CSV
is from the full `mms_dg` executable on MrCharlie with `-O1 -DNDEBUG`.
The original [reacting measurements](dg_validation.md#reacting-hydro)
also used the Sagan setup. The t = 0.2 reacting sweep reused the exact
executable from the t = 0.01 and 0.05 passive sweeps, built from
`1442918` with the shear controls later committed in `410c713`.
All runs use double precision on the CPU.
