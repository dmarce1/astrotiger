# One-period 3D Alfvén waves on nested patches

[Full-period pairs](comparison.csv) · [Individual runs](full/runs.csv) · [Projection and convergence](convergence/README.md) · [High-resolution magnetic convergence](diagnosis/README.md)

## Results

All 12 runs reached the full period. Each pair gives synchronized
followed by subcycled measurements. Error columns show L1 multiplied
by one million.

| Refinements | Base | Time (s) | Speedup | Wave L1 × 10⁶ | Density L1 × 10⁶ |
|---:|---:|---:|---:|---:|---:|
| 2 | 8³  | 38.16 / 27.23 | 1.40× | 558.56 / 565.23 | 355.63 / 356.22 |
| 2 | 10³ | 96.30 / 67.83 | 1.42× | 205.69 / 209.35 | 197.11 / 198.09 |
| 2 | 12³ | 203.43 / 137.90 | 1.48× | 90.21 / 92.45 | 127.88 / 128.55 |
| 3 | 8³  | 99.53 / 59.41 | 1.68× | 558.51 / 565.27 | 356.02 / 356.61 |
| 3 | 10³ | 243.52 / 149.98 | 1.62× | 205.68 / 209.39 | 197.28 / 198.25 |
| 3 | 12³ | 534.96 / 301.79 | 1.77× | 90.20 / 92.46 | 127.93 / 128.60 |

Subcycling saved 28.7–32.2% of wall time with two refinements and
38.4–43.6% with three. It raised wave L1 by 1.19–2.50% and density L1
by 0.17–0.53%. At a fixed base width, resolving the additional 1/512
of the volume at the third refinement had little effect on global L1.

Across the twelve endpoints, the maximum absolute modal divergence
was 2.29 × 10⁻¹⁶, the peak normal-field mismatch was 3.00 × 10⁻¹⁵
and the largest conservation drift was 4.11 × 10⁻¹⁵. The smallest
cell-mean pressure at these endpoints was 0.099315. Each solver process
used at least 99.96% of one logical CPU. Activity on the reserved
siblings was 0.5–3.2% and total host utilization was 54–80%.

## Why pressure went negative

The 3D CT patch solver uses a total-degree P2 fluid polynomial and the
curl of a vector potential for the magnetic field. This curl is in the
larger Raviart–Thomas space RT2. Even when the normal traces agree at
every point and the field is solenoidal, interior modes of the curl can
carry magnetic energy that the fluid polynomial cannot represent.

On the uncorrected 8³ mesh with two refinements and subcycling, the last
accepted time was 0.3572657416. On the final retry, the inactive fine
trace at a coarse–fine face normal to z had density 1.057883, total
energy 0.646818342 and $|B|^2=1.2831687$. After subtracting kinetic
and magnetic energy the gas pressure was −1.24084 × 10⁻⁶. The lowest
cell-mean pressure in the last accepted state was still 0.09767. Holding
density, momentum and energy fixed at that same sample and evaluating
only the P2 magnetic projection gave $|B|^2=1.01880164$ and positive
pressure 0.0881211. The difference in pressure agrees with
$-(\gamma-1)\Delta |B|^2/2$ for $\gamma=5/3$. The P2-only field was
used for this diagnostic alone.

The growth was also visible in the active stages. In a separate
instrumented replay, the minimum nodal pressure in a step near
$t=0.086$ was 0.0717, and near $t=0.227$ it was 0.0419. The corresponding
peaks of $|B|^2$ were 1.088 and 1.168, compared with the analytic
wave's 1.01. An experimental linear magnetic-energy correction in
the flux states delayed the stop to $t=0.4373$. A smaller timestep
also failed in prior runs. Controlling the unconstrained
interior curl alone recovered the full wave. Seven out of twelve
configurations had previously exhausted retries, including two runs
without subcycling.

## Magnetic projection

[Balsara (2009), §2](https://arxiv.org/pdf/0811.2192#page=8) chooses free
coefficients in a divergence-free reconstruction by minimizing the cell
integral of magnetic energy. [Chandrashekar and Kumar (2020)](https://arxiv.org/abs/2007.13056)
evolve face and interior magnetic moments in a constraint-preserving
DG method in two dimensions. We adapted the energy criterion to the
3D patch solver's particular combination of total-degree fluid modes
and a tensor-product potential.

After the stage's shared potential traces have been synchronized,
`PotentialBasis::minimizeInteriorEnergy` uses the curl that the solver
already computed. It removes the orthogonal projection onto the
zero-normal-trace curl modes of total degree above two. Only interior
coefficients of the potential change. Density, momentum, total energy,
all magnetic coefficients of total degree at most two and the complete
normal field on each face stay fixed. The routine uses no tuned
dissipation coefficient or pressure floor. It applies to all 3D P2
patch CT cells at stage completion. Initialization, remap, checkpoint
restore, rollback, GLM and the two-dimensional solver retain their
prior behavior.

Let $a=(a_0,a_1,a_2)$ with $0\le a_i\le 2$, $|a|\ge4$ and
$g_i=2a_i+1$. For each $a_i>0$, use the reference-cell Legendre basis

$$
V_i=e_i\frac{P_{a_i-1}(x_i)-P_{a_i+1}(x_i)}{g_i}
\prod_{j\ne i}P_{a_j}(x_j).
$$

All these vectors have the same divergence and zero normal trace. Each
difference $V_j-V_i$ is the curl of one interior potential basis function
times $h/(2g_i g_j)$. Its lowest total degree is $|a|-1\ge3$. Different
triples are orthogonal. Within a triple, minimizing the norm over the
span of the differences is equivalent to equalizing
$\langle B,V_i\rangle$ over the active axes. The inverse squared norms of the $V_i$
are proportional to $(g_i^2-4)/2$. Ten triples suffice.
The projection preserves the differential identity for the curl.

This controls a failure mode in the tested smooth waves. It does not
guarantee positive pointwise pressure for arbitrary input states.

## Measurements

Use local AstroTiger solver revision `6fc9ece` (change `5d18cd6`).
The circularly polarized wave has amplitude 0.1, background pressure
0.1, density 1, $\gamma=5/3$, and propagates along the periodic unit
cube's diagonal. The method uses HLLD, SSPRK3 and constrained transport.
The comparison ends at one period $T=1/\sqrt{3}$.

Each level refines a cube half as wide in each direction as its parent.
Cumulative coverages are exactly 1/8, 1/64 and 1/512. Levels count
refinements above the base grid. The 8³ and 12³ layouts are concentric.
With 10³, each cut spans five parent cells and is centered half a parent
cell below the domain center along each axis. Both clocks receive the
same integer boxes. The driver initializes the base grid and prolongs
once via `regrid`, then holds the layout fixed. There are $6L+1$ patches
and $6Ln^2$ coarse–fine subfaces. Every level except the finest contributes
$7n^3/8$ leaves, and the finest contributes $n^3$. The measurement script
checks all counts, non-overlap and exact rational volume fractions.

Wave L1 is the volume-weighted average of the absolute cell-mean errors
in the second transverse polarization of momentum and magnetic field,
averaged over those two quantities. Its unit vector is
$(-1,-1,2)/\sqrt{6}$. The analytic average includes one sinc factor along
each axis. Density L1 is the volume-weighted absolute deviation from one.
The recorded divergence is the largest absolute coefficient of the
physical divergence polynomial in any leaf. The normal field jump is
the largest mismatch between independent normal traces evaluated at the
face quadrature points, including coarse traces on every subface.
These checks precede any Riemann-solver reconciliation. Drift is the
maximum absolute change in the eight global conserved integrals relative
to the pre-refinement state.

The timed runs check initialization and the full-period endpoint.
Separate 8³ two-refinement runs also checked after every accepted outer
cycle. With initialization included, the synchronized run gave 325
samples with peak divergence 2.78 × 10⁻¹⁶ and peak jump 1.44 × 10⁻¹⁵.
The subcycled run gave 82 samples with peaks 2.22 × 10⁻¹⁶ and
1.22 × 10⁻¹⁵. These checks sample synchronized states.

## Reproduction

The shared host was MrCharlie, an Intel Xeon Gold 5118 with GCC 13.3.
Each solver process used one pinned logical CPU. A pair ran sequentially
on the same physical core, with alternating order across meshes. The
second physical core handled independent pairs. Sibling threads were
reserved. The individual rows include process CPU time and Linux CPU
accounting for the sibling thread and the host. Each mode was measured
once per mesh after separate excluded warm-ups. Wall time covers process
launch through exit, including initialization and endpoint diagnostics.
The separate `advance_s` measurement covers the evolution loop alone.
The serial adapter runs the ordinary per-patch loop and rejects calls
requiring distributed execution. No HPX startup, checkpoint I/O or
runtime output files are included.

Use a fresh output directory. Set `REPO` to an AstroTiger checkout,
`STUDY` to the directory containing these files, and `CORES` to
the allocated physical CPU IDs (here `12,13`). Retain Python assertions.

~~~sh
set -eu
git -C "$REPO" archive 6fc9ece include src/amr_mhd.cpp | tar xf -
cp "$STUDY"/{wave.cpp,norms.hpp,serial.cpp,measure.py,summarize.py} .
g++ -std=c++23 -O3 -march=native -DNDEBUG -Iinclude -c src/amr_mhd.cpp -o production.o
g++ -std=c++23 -O3 -march=native -DNDEBUG -Iinclude -c wave.cpp -o w.o
g++ -std=c++23 -O3 -march=native -DNDEBUG -Iinclude -c serial.cpp
g++ -O3 w.o serial.o production.o -o wave
taskset -c "$CORES" python3 -u measure.py --out full --fraction 1 --repeats 1
python3 summarize.py
~~~

For the independent per-cycle diagnostic, run `./wave 8 2 0 1 1` and
`./wave 8 2 1 1 1` on one core each. The arguments give base width,
number of refinements, subcycling flag, period fraction and diagnostic
cadence. The two new regressions in `tests/test_amr_mhd.cpp` check
projection invariants and the one-period 4³ centered patch problem
in both modes. The 27 patch MHD tests were run with the production HPX
launcher linked.
