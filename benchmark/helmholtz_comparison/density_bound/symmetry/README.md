# Why HLL loses symmetry at the second sweep point

The [64² Helmholtz Sedov sweep](../README.md) used the eight-neighbor
density bound and smooth momentum and energy coupling with
$\epsilon=10^{-2.5}=0.0031622776601683794$. The HLL error grows in
two stages. Differences in the smooth factor amplify a small perturbation.
Then two cells fail the positivity check while their six symmetry partners
pass. That discontinuous change in the polynomial drives the first large
jump in mean density error. HLLC keeps the reset decisions symmetric.

Both runs reached $t=0.1$ and reproduced the sweep's numerical logs and
initial and final fields exactly. A reset counts as asymmetric if at
least one of the three direct partners passes on the same visit.
Each failing cell counts once per visit, even if several partners pass.

| Flux | Steps | EOS resets | Asymmetric resets | Peak density error | Final density error |
| --- | ---: | ---: | ---: | ---: | ---: |
| HLL | 700 | 12,480 | 6,006 | 0.243896 | 0.198553 |
| HLLC | 853 | 10,872 | 0 | 4.396e-7 | 1.669e-7 |

![Density symmetry over time and through the first asymmetric reset](symmetry.png)

## What breaks first

We measure the maximum absolute difference of cell-mean densities under
transpose, x reflection or y reflection. Cell indices start at zero.
Steps and RK stages start at one. Each step has three RK evaluations at
$t$, $t+\Delta t$, $t+\Delta t/2$, followed by the final combination.
The order below is evaluation order. Visit $v=4(n-1)+2+(s-1)$ for step
$n$ and phase $s$ in 1–4. Visits 0 and 1 precede the first step.

- The initial projection has a reflected higher-mode difference of
  $1.02\times10^{-14}$, removed by the initial limiting pass. Step 1
  starts symmetric. By stage 2 both fluxes have momentum differences
  of order $10^{-16}$ in the central cells. This is consistent with
  floating-point roundoff. The trace does not isolate an individual
  arithmetic instruction.
- HLL first differs in mean density at the end of step 3, by
  $1.11\times10^{-16}$ between (31,32) and (32,31), among tied maxima.
  The error exceeds $10^{-8}$ in the central cells at step 81, stage 3,
  then $10^{-6}$ at (31,24) and (32,24) at step 188, stage 2.
  HLLC first differs *earlier*, at step 2, stage 3, between (28,30)
  and (30,28). See [first crossings](onset.csv).
- For all steps starting before $t=0.031765561223516786$ (the start of
  HLL step 293), the [peak error](presplit.csv) is $2.32\times10^{-4}$
  for HLL and $3.92\times10^{-8}$ for HLLC. All 4,048 HLL and 3,256
  HLLC resets through those steps have matching decisions.

## How a small perturbation grows

After componentwise minmod, the cell has density mean $m$, maximum
absolute nodal excursion $A$ and density factor $\theta$. Its momentum
and energy modes are multiplied by

$$
\phi=1-(1-\theta)\frac{(A/m)^2}{\epsilon^2+(A/m)^2}.
$$

The smooth blend protects a flat cell. It still responds to changes in
the extrema of the nine means and in the nodal excursion. At step 3's
final combination the maximum nodal density in (32,33) and its transpose differs
by one floating-point spacing. Their factors differ by only $1.62\times 10^{-14}$,
but the corresponding energy slope has magnitude 115.64.
This alone contributes about $1.87\times10^{-12}$ to the slope difference.

By the end of HLL step 291 the [largest factor difference](front.csv)
occurs just inside the shock. The first cell is slightly below its local
maximum. The second equals its local maximum, so the density bound
flattens its density polynomial.

| Cell | Mean density | Upper bound | $A/m$ | $\theta$ | $\phi$ | Energy slope before → after |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| (21,32) | 2.449185 | 2.449226 | 0.000733 | 0.1158 | 0.9549 | 2.4203 → 2.3111 |
| (32,21) | 2.449215 | 2.449215 | 0.000942 | 0 | 0.9185 | 2.2698 → 2.0847 |

The absolute difference in the corresponding x and y energy slopes
increases from 0.1505 to 0.2264. Across the preceding steps above, the
largest single factor contribution $|\Delta\phi|\max(|a_i|,|a_j|)$
for paired momentum or energy coefficients after minmod is 0.0882
for HLL and $2.81\times10^{-6}$ for HLLC. Neither flux ever has a zero
momentum and energy factor from this smooth blend.

To isolate this feedback, two [short HLL restarts](factor.csv) applied
the minimum $\phi$ within each group of cells related by reflections
and transpose, leaving each cell's own density bound and EOS test in
place. No means, fluxes or other modes were averaged between cells.

| Steps | Peak error, original | Peak error, matched $\phi$ | Mismatched reset pairs, original → matched |
| --- | ---: | ---: | ---: |
| 55–81 | 1.06e-8 | 4.44e-12 | 0 → 0 |
| 276–295 | 0.03489 | 5.44e-5 | 16 → 0 |

The early interval isolates growth before any asymmetric reset.
Matching the factor also changes the amount of damping. These are
diagnostics specific to this symmetric problem. They do not give a production rule
or a general stability result for either flux.

## The first asymmetric positivity reset

Step 293, stage 2 (visit 1171, stage time 0.0319201670) resets ten
cells. Eight have matching decisions. Only two of another
set of eight fail, at cell-center radius 0.179857. Each fails at just
one of the 16 Lobatto nodes. The [corresponding corners](corners.csv)
show *where* the specific internal energy $e=(E-|\mathbf m|^2/(2\rho))/\rho$
goes negative.

| Cell | Node | Before minmod | After minmod | At EOS check | Decision |
| --- | ---: | ---: | ---: | ---: | --- |
| (31,20) | 0 | 0.27849 | −0.001872 | −0.001872 | reset |
| (32,20) | 12 | 0.29508 | 0.007918 | 0.008787 | keep |
| (31,43) | 3 | 0.27870 | −0.001580 | −0.001580 | reset |
| (32,43) | 15 | 0.29488 | 0.007969 | 0.008834 | keep |

In the failing cells both $\theta$ and $\phi$ are 1. For example, at
(31,20) the normal quadratic energy mode falls from 0.64856 to zero
during minmod. The remaining slopes and transverse terms give nodal
total energy −0.002686 at positive density 1.47355. The failure is
already present before the smooth bound. Pressure zero in the trace
is the EOS rejection sentinel. All six partners pass at every node.

**Why HLLC passes here.** At the [closest HLLC stage](shock.csv),
step 353, stage 2 ($t=0.0319287650$, about $8.60\times10^{-6}$ later),
all 128 nodes in the same eight cells pass. The lowest specific
internal energy is 0.988824. The shock profiles differ at these fixed
grid points. At (31,20) HLLC has mean density 2.228 and mean total
energy 6.903, compared with 1.958 and 3.639 for HLL. The HLLC energy
slope of 3.958 still leaves 2.940 total energy at node 0. Thus HLLC
has a substantial margin at the corner where HLL crosses zero.
The comparison uses each trajectory's own RK stage without interpolation.

A failed node erases all five higher modes of all four fields in that
cell. The largest difference between corresponding higher coefficients
jumps from 0.2091 to 3.6392. The current means are unchanged. At the
next RK evaluation the largest density difference appears one cell
farther out at (19,31) and (31,19). The original run splits the same
set again in the final combination of step 293.

A [restart after step 292](reset.csv) confirms the effect. For visit 1171
alone, keep every normal reset and also clear the higher modes in the
six passing partners. Resume normal evolution immediately.

| Evaluation | Original maximum density error | Six extra resets once |
| --- | ---: | ---: |
| 293 stage 2 | 0.00032139 | 0.00032139 |
| 293 stage 3 | 0.00434294 | 0.00023956 |
| 293 final | 0.00296870 | 0.00030307 |
| 294 stage 2 | 0.02028136 | 0.00044318 |
| 295 stage 2 | 0.03489175 | 0.00051020 |

These short experiments establish the immediate effect of each operation.
They do not establish that either intervention would preserve symmetry
to the final time. Also, the two fluxes use different CFL steps. The
observations concern the coupled flux, RK and limiter trajectories here.

## Reproduce and audit

We used the [sweep build](../reproduce.sh) of AstroTiger `09669ab`
and the same Helmholtz library and compiler flags on MrCharlie. The
observer targets this specific total-degree P2, 64², single-worker case.
The [patch](instrument.patch) applies to scratch copies of the already
instrumented driver and headers. There are no production options.

The original observer saved extra step boundaries. For the short
factor controls we rebuilt it with an optional read-only pass to
calculate all $\phi$ values before selecting the minimum for each
symmetry group. The unchanged and six-extra-reset replays produced
identical histories, masks, node and mode records and final fields
between the two observer builds. The reproduction patch retains only
the five snapshot steps needed by the controls.

From the parent benchmark directory, with its dependencies installed,
run the following commands. An existing sweep scratch directory made
using Unix Makefiles with compile commands enabled can be reused.

```bash
here=$PWD/symmetry
bash reproduce.sh --sweep -G 'Unix Makefiles' -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
# Enter the run directory printed by reproduce.sh.
bash "$here/replay.sh"
cd diagnosis
python3 "$here/plot.py"
```

[Analysis](analyze.py) compares the two uninterrupted numerical
trajectories with the sweep, including initial and final conserved means,
all stage symmetry measurements, flux attempts, CFL records and limiter
counts. Pausing the processes for shared timing windows retained their
state in memory. For the short restarts only the completed step number,
time and conserved polynomial are restored. Discard the two initialization
visits and use the new window's history, since run counters do not restart.
The unmodified restarts must match their full-run visit histories exactly.
This reproducer checks the recorded visits and decisions, which can move
with floating-point evaluation order on other builds.

- [Totals](totals.csv) count one reset per cell and limiter visit. A
  split pair is one unordered pair under one of the three maps with
  exactly one reset. A single reset can be counted in several pairs.
  Distinct split resets count each such failed cell only once per visit.
- `history.csv` stores one row per visit and map (0 transpose, 1 x
  reflection, 2 y reflection). Maxima compare distinct cell pairs.
  For momentum and modes the signs and indices transform with the map.
  `raw`, `mm`, `bound` and `post` track nonconstant coefficients at
  entry, after minmod, after smooth scaling and after positivity.
  `impact` is the factor term defined above. `i_*` is the first
  maximizing cell index $64x+y$, or −1 if the maximum is zero.
- `events.csv` records the two masks for every split pair. Bit $q$
  indicates pressure recovery failed at node $q=4q_x+q_y$. Split
  decisions compare whether each mask is nonzero. Different nodes
  failing in two cells that both reset do not split the decision.
  The extra resets in the control are counted separately after this check.
- For selected cells, `details.csv` holds the actual EOS inputs and
  pressure. Headerless `modes.csv` holds visit, cell, failure mask,
  nodal density extrema, neighboring bounds, $\theta$, $\phi$, then
  24 raw and 24 minmod coefficients in field order $m_x,m_y,\rho,E$
  and mode order $1,y,x,P_2(y),xy,P_2(x)$. We reconstruct corner
  states independently and check them against the recorded EOS inputs.
