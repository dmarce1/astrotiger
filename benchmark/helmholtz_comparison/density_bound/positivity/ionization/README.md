# Carbon Sedov blast with partial ionization

Switching from fully ionized carbon to Saha equilibrium barely changed
the step counts or radial profiles. It reversed the symmetry ranking.
HLLC had the smaller final density mismatch in the fully ionized case
and the larger one with partial ionization. All four cases reached
t = 0.1 without retries or full positivity resets. Relative mass and
energy changes were below 10⁻¹⁵.

## Symmetry and positivity

| Solver | Ionization | Steps | Peak error | Final error | Partial repairs | One-sided repairs | Full resets |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HLL | Full | 714 | 0.13552 | 0.09926 | 69,830 | 8,504 | 0 |
| HLL | Saha | 717 | 0.13761 | 0.12523 | 68,567 | 14,275 | 0 |
| HLLC | Full | 862 | 0.04970 | 0.04348 | 64,879 | 991 | 0 |
| HLLC | Saha | 863 | 0.21984 | 0.19164 | 66,394 | 8,496 | 0 |

![Peak density symmetry error per step for both solvers](symmetry.png)

The HLLC final error grew by a factor of 4.41, while HLL's rose by 26%.
In both Saha runs the largest final discrepancy was across y = 0.5 in
the shock. For HLLC the reflected cells (13,30) and (13,33) had
densities 2.89177 and 3.08341 at r = 0.2900. For HLL the pair was
(49,29) and (49,34) at r = 0.2762.

| Solver | Ionization | Final x reflection | Final y reflection | Final x ↔ y | First one-sided repair | First error > 0.001 |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| HLL | Full | 0.07631 | 0.09926 | 0.07162 | 160/3 | 245/4 |
| HLL | Saha | 0.12438 | 0.12523 | 0.10356 | 81/1 | 80/2 |
| HLLC | Full | 0.04348 | 0.04218 | 0.01649 | 682/2 | 671/2 |
| HLLC | Saha | 0.18917 | 0.19164 | 0.10741 | 182/2 | 224/4 |

With Saha, HLLC's first one-sided positivity repair occurred at step
182, stage 2 (step end t = 0.01159). Its error exceeded 0.001 by the
end of step 224 at t = 0.01612 and peaked at step 485, stage 2.
HLL had already crossed 0.001 before its first one-sided repair.
These timings alone cannot identify the source of the asymmetry.

HLLC's total repair rate changed only from 4.591 to 4.693 per 1,000
cell visits despite 8.57 times as many one-sided repairs. HLL's rate
went from 5.965 to 5.833. HLLC fell back to HLL at 10,629 of 84,836,352
face quadrature evaluations (0.01253%) with Saha, down from 12,269 of
84,738,048 (0.01448%) with full ionization.

## Density profiles

| Solver | Ionization | Central four cells | Near r = 0.15 | Peak annulus | Peak cell |
| --- | --- | ---: | ---: | ---: | ---: |
| HLL | Full | 0.012678 | 0.037101 | 3.05366 | 3.19944 |
| HLL | Saha | 0.012646 | 0.036940 | 3.05630 | 3.20754 |
| HLLC | Full | 0.008423 | 0.039620 | 3.02002 | 3.17621 |
| HLLC | Saha | 0.008414 | 0.039195 | 3.01694 | 3.15612 |

![Full, interior and shock profiles at the same final time](density.png)

The 60-cell annulus at 9/64 ≤ r < 10/64 lost 0.43% in mean density
with HLL and 1.07% with HLLC. All four profiles peak at
18/64 ≤ r < 19/64. The largest change between EOSs was one bin
inward, with increases of 0.00843 for HLL and 0.00596 for HLLC.

The mean absolute change across the 45 annuli was 0.000704 for HLL
and 0.000550 for HLLC. Switching solvers at fixed Saha EOS gave
0.01309. The maps show why the radial averages can stay so close
even as reflection symmetry degrades. Positive and negative changes
occur in adjacent cells along the shock near the coordinate axes.

![Final fields and signed change when switching to partial ionization](fields.png)

## What was held fixed

The [earlier full-ionization controls](../README.md) used Ā = 12 and Z̄ = 6.
The Saha runs use a single carbon-12 component, `hydro.sahaMixture=1:12:6`.
This keeps the nuclei fixed while the free charge follows local equilibrium.
The [Saha implementation](../../../../../src/saha.cpp) includes ionization
energy, the density-ionization prescription and the Coulomb correction.
The comparison measures sensitivity to the full EOS change. There is no
exact reference density curve for this EOS in this study.

Both EOSs start at density 1, pressure 10⁻⁴ and zero velocity, with
ρ₀ = 10⁻⁴ g/cm³ and v₀ = 2 × 10⁸ cm/s. The four central cells each
receive an additional 1024 in energy density. The integral of this excess
is one. We check conservation against each EOS's own initial state because
equal pressure does not imply equal thermal energy.
The Saha ambient temperature is 122,892 K. Evaluating
`stellar_eos::evaluateSaha` at this density and temperature gave 3.9224 free
electrons per carbon nucleus, compared with 6 by construction in the control.

The periodic 64² mesh, total-degree P2 basis, SSPRK3, CFL rule, eight-neighbor
density bound and smooth momentum and energy factor are unchanged. The
transition parameter is ε = 10⁻²⋅⁵ = 0.0031622776601683794, retaining
the unrounded value used for the earlier runs. Each case runs to t = 0.1
with one HPX worker on MrCharlie.

## Reading the data

- [Summary](summary.csv) reports absolute differences of cell-mean density.
  The peak is the largest over every limiter visit, both coordinate
  reflections and exchange of x and y. The final error uses the same
  comparisons on the saved field. The listed cell indices are zero-based.
- [Step histories](steps.csv) include the step start and end times. Visits
  1–3 are the SSPRK stages and 4 is the final combination. A step/visit
  in the summary is one-based, with its time given at the end of the
  enclosing step.
- One positivity action is one cell at one visit, regardless of how many
  quadrature points fail. A partial repair retains a factor 0 < α < 1
  of the higher modes after density limiting. A full reset has α = 0.
  A one-sided repair has at least one reflected or transposed partner
  with α = 1. Two active partners may still receive different factors.
- [Radial profiles](profiles.csv) average equal-area cell means in 45
  annuli of width 1/64 about (0.5, 0.5). The [differences](differences.csv)
  give equal weight to each bin for the radial mean and to each cell for
  the grid mean. Signed changes subtract the first case from the second.

## Reproduction

The hydrodynamic code is pinned to AstroTiger `09669ab` with the original
[sweep patches](../../reproduce.sh), [positivity scaling](../repair.patch)
and the same embedded HELM library at `c5ada4f`. The fully ionized results
come from the stored `hll` and `hllc` runs of the positivity study at
`e14341a`. Their raw logs and fields are read again. The analysis checks
the published step counts, reduction and reset counts, per-step peak errors
and all 45 density bins. The new runs use the EOS adapter and atomic data at
`28c05ad`, with the sweep's exact-input cache keyed also on the mixture.
An independent visit counter leaves the IDs unambiguous after an incomplete
grid pass. No changes to the production hydro solver are required.

Start with the [positive-scaling study's setup](../README.md#reproduction)
and its completed `positivity/` directory. The following commands run from
that study's **parent** work directory, alongside `src/` and `build/`.
Set `repo` to the checkout containing this comparison.

```bash
here="$repo/benchmark/helmholtz_comparison/density_bound/positivity/ionization"
mkdir ionstudy
cd ionstudy
mkdir eos
git -C "$repo" archive 28c05ad include/options.hpp include/saha.hpp \
    src/helmholtz_eos.cpp src/saha.cpp src/saha_data.hpp | tar -xf - -C eos
python3 "$here/build.py" eos > build.log
bash "$here/run.sh" carbon_saha hll
bash "$here/run.sh" carbon_saha hllc
python3 "$here/analyze.py"
python3 "$here/figures.py"
python3 "$here/pack.py"
```

To rerun the two controls with the same driver, use `carbon_full` in
place of `carbon_saha` for both solvers. The analysis uses those folders
when present. All four cases use the same limiter. A smooth density
factor of zero and an HLLC fallback are separate from a positivity reset.
