# Partial positivity scaling in 2D Helmholtz Sedov

Scaling the higher modes eliminated full positivity resets. HLL's final
density symmetry error fell by half, though it grew earlier. HLLC's
final error rose from $1.67\times10^{-7}$ to 0.0435. The new runs took
slightly more steps. This is a benchmark-only trial.

Both new runs used the same 64² total-degree P2 setup as the archived
[zero-reset controls](../symmetry/README.md), with the eight-neighbor
density bound and $\epsilon=10^{-2.5}$ (0.0031622776601683794).
They used a single HPX worker each on MrCharlie, with the same Release
build settings, AstroTiger `09669ab` and the sweep patches. The runs
paused in memory for a shared timing window. Both reached $t=0.1$
without retries. Each reproduced its control's initial state exactly.
Final relative mass and energy changes were below $10^{-15}$.

## Symmetry and positivity

Symmetry error is the largest absolute difference between paired
cell-mean densities under x reflection, y reflection or axis exchange.
Peak includes every limiter visit. The [step histories](steps.csv)
take the largest error across the three RK evaluations and final
combination at each step.

| Flux | EOS action | Steps | Partial | Full resets | Asymmetric actions | Peak error | Final error |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| HLL | Zero | 700 | 0 | 12,480 | 6,006 | 0.24390 | 0.19855 |
| HLL | Scale | 714 | 69,830 | 0 | 8,504 | 0.13552 | 0.09926 |
| HLLC | Zero | 853 | 0 | 10,872 | 0 | 4.396e-7 | 1.669e-7 |
| HLLC | Scale | 862 | 64,879 | 0 | 991 | 0.04970 | 0.04348 |

![Density symmetry throughout the four runs](symmetry.png)

The [limiter statistics](summary.csv) show an increase in how often
the EOS check intervened, even after accounting for step counts.
Actions per 1,000 cell visits rose from 1.087 to 5.965 for HLL and from
0.777 to 4.591 for HLLC. Among these interventions the mean retained
factor was 0.94988 and 0.95065 respectively. Only 8 HLL and 4 HLLC
factors fell below 0.5. These factors multiply the higher modes left
by the preceding limiters.

- HLL first exceeded 0.01 at step 258 with scaling, compared with step
  294 with zeroing. The first asymmetric scaling decision occurred at
  step 160, stage 3. Cell (31,39) retained 0.99999646 while (32,39)
  needed no positivity scaling.
- Scaled HLLC first exceeded 0.001 at step 671, *before* the first
  asymmetric activation at step 682, stage 2. Cell (14,30) retained
  0.99989760 while (49,30) needed no scaling. The zeroing control
  never exceeded 0.001.

An asymmetric activation means only one partner needed a reduction.
Two active partners can receive different factors before this happens.
These runs establish that sizable asymmetry can develop without any
full resets. They do not isolate which mechanism drives late HLLC growth.

## Density profiles

Each radial bin is an unweighted average of the equal-area cell means in
an annulus of width 1/64 about (0.5,0.5). The first bin has four cells,
and the highlighted interval $9/64\le r<10/64$ has 60 cells.

| Flux | EOS action | Central bin | Near 0.15 | Peak annulus | Peak cell |
| --- | --- | ---: | ---: | ---: | ---: |
| HLL | Zero | 0.013445 | 0.037761 | 2.99625 | 3.15519 |
| HLL | Scale | 0.012678 | 0.037101 | 3.05366 | 3.19944 |
| HLLC | Zero | 0.008502 | 0.040707 | 2.96518 | 3.06203 |
| HLLC | Scale | 0.008423 | 0.039620 | 3.02002 | 3.17621 |

![Full radial profiles, interior and shock](density.png)

The [peak bin](profiles.csv) remains $18/64\le r<19/64$ in all four
runs. The [largest profile change](differences.csv) is on the outer
side of the shock, $20/64\le r<21/64$. Scaling lowers that annular
mean from 1.4420 to 1.2922 for HLL and from 1.5636 to 1.4171 for HLLC.
The mean absolute differences over all 45 bins are 0.00816 and 0.00826.
The comparison measures sensitivity to the limiter. There is no exact
Helmholtz density profile in this study.

## How the trial works

The [previous experiment](../symmetry/README.md) found a large jump in
HLL's symmetry error when only two of eight symmetry-related cells failed
the EOS check. The control discarded all higher modes in a failed cell.
Here the same componentwise minmod, eight-neighbor density bound and
smooth momentum and energy factor run first. Only the handling of the
failed EOS check changes.

Following the conservative scaling construction in
[Zhang & Shu, §3, Eq. (3.6)](https://www.math.purdue.edu/~zhan1966/research/paper/review.pdf#page=14),
we replace the bounded polynomial by

$$U_{\alpha}(x)=\bar U+\alpha(U(x)-\bar U),\qquad 0\le\alpha\le1.$$

One factor per cell multiplies all five nonconstant modes of density,
both momenta and total energy. The mean stays fixed. The extra scaling
also preserves the density bound because that interval contains the mean.

- Start with $\alpha=1$. The mean has already passed EOS recovery.
- At a failed node, bisect between zero and the current factor 50 times,
  testing the actual reconstructed state with the Helmholtz pressure
  recovery used for fluxes. Keep the passing lower endpoint and move it
  inward by a relative $2^{-46}$ (64 double-precision machine epsilons).
  Each probe starts from the same bounded modes.
- Reconstruct and check all 16 Lobatto nodes again, reducing the factor
  further if needed. The same nodes supply the face fluxes. Accept only
  after a complete pass succeeds. Valid cells sharing the SIMD pack
  retain their own factors.

This finds a factor close to the admissible boundary along the segment.
The experiment does not assume a globally convex tabulated EOS domain
or prove the factor globally maximal if EOS recovery has gaps.

## Reproduction

Use the parent [sweep](../reproduce.sh) with the same pinned sources and
dependencies as the [symmetry study](../symmetry/README.md). From
`benchmark/helmholtz_comparison/density_bound` run

```bash
here=$PWD/positivity
bash reproduce.sh --sweep -G 'Unix Makefiles' -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
# Change to the run directory printed by reproduce.sh.
bash "$here/run.sh"
```

An existing sweep directory with the generated build files and two
control runs can be reused. The script builds in a new `positivity/`
directory and accepts individual actions `build`, `hll`, `hllc` and
`compare`. [The patch](repair.patch) applies to a private copy of
the sweep's instrumented header. The [SIMD check](check.cpp) exercises
an unconstrained lane, competing bounds in both node orders and
near-zero and near-unit factors.

[Analysis](analyze.py) checks matching initial fields, step continuity,
flux counts, final positive densities and internal energies, mass and
energy conservation, and agreement of the controls with the archived
stage maxima, reset counts and every annular density. Visits include
two initialization passes, three RK stages and a final combination per
accepted step. The analysis requires zero retries for this mapping.
A cell counts once per visit regardless of the number of failed nodes.
An asymmetric reduction has at least one unreduced partner under
axis exchange or reflection in either coordinate. Factor statistics
cover only strictly partial reductions.
