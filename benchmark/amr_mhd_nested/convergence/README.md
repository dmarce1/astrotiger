# Does the interior magnetic energy projection lower accuracy?

The measured convergence rate **increases** when the projection is enabled.
The full magnetic field converges at about order 2.83 over the common
8³, 12³ and 16³ base grids. Disabling the projection gives 1.80–1.82.
Subcycling has little effect on either rate. These finite-resolution
measurements fall short of establishing exact third-order magnetic
convergence.

## One-period orders

Each entry gives the fitted order **without / with** the projection.
All 24 runs on the common grids completed. The two uniform clock
selections produced identical recorded diagnostics, so one row covers both.

| Grid and clock | Magnetic L2 | Momentum L2 | Density L2 | Pressure L2 | Wave mean L1 | Interface magnetic RMS |
|---|---:|---:|---:|---:|---:|---:|
| Uniform, either | 1.797 / 2.827 | 2.914 / 3.087 | 2.535 / 2.756 | 1.714 / 3.129 | 4.231 / 4.579 | — |
| AMR, synchronized | 1.820 / 2.828 | 2.645 / 3.069 | 2.065 / 2.747 | 1.794 / 3.059 | 3.894 / 4.495 | 1.526 / 2.831 |
| AMR, subcycled | 1.821 / 2.830 | 2.646 / 3.069 | 2.065 / 2.745 | 1.794 / 3.054 | 3.887 / 4.459 | 1.526 / 2.823 |

The cell-average wave error decays faster than the error of the field
inside each cell. Since the projection preserves those averages directly,
the field and interface diagnostics are important for assessing its effect.

### Full magnetic field L2 errors

| Base width | Uniform, off / on | AMR synchronized, off / on | AMR subcycled, off / on |
|---:|---:|---:|---:|
| 8 | 3.8341e-3 / 2.2033e-3 | 4.2431e-3 / 2.0931e-3 | 4.2450e-3 / 2.1021e-3 |
| 12 | 1.8178e-3 / 6.7789e-4 | 2.0023e-3 / 6.4512e-4 | 2.0025e-3 / 6.4735e-4 |
| 16 | 1.1057e-3 / 3.1180e-4 | 1.2035e-3 / 2.9591e-4 | 1.2035e-3 / 2.9674e-4 |
| 20 | 7.3257e-4 / 1.7012e-4 | — | — |

The projected 8→12 and 12→16 orders are 2.91 and 2.70 on the uniform
mesh, 2.90 and 2.71 on the synchronized hierarchy, and 2.90 and 2.71
with subcycling. Two more uniform runs at 20³ used the synchronized
flag. Including this point changes the uniform magnetic fit to 1.800
without and 2.793 with the projection. The projected 16→20 rate is
2.72. The data show a residual shortfall from three on both meshes.
They do not determine the limiting rate at higher resolutions.

At a quarter period, the projected magnetic orders on the three common
grids are 2.76, 2.77 and 2.78, compared with 2.46, 2.44 and 2.44 in the
same order without projection. The gain is present before the wave
returns to its initial phase.

### Density and deeper hierarchies

The projected AMR cell-mean density L1 order is 2.51 for both clocks,
up from 2.11. On the uniform grid the projected density L1 errors are
1.79e-5, 2.85e-5, 1.88e-5 and 1.31e-5. They are nonmonotone and do
not give a reliable order. The reconstructed density L2 falls throughout
the sequence and gives a four-grid fit of 2.96 with projection.

As a separate check, the earlier [full-period runs](../full/runs.csv)
with the projection give the following two-point rates from 8³ to 12³.
The 10³ cuts are offset from the center and were excluded. These runs
measured cell averages only. They do not enter the matched projection study.

| Refinements | Wave L1, sync / subcycled | Density L1, sync / subcycled |
|---:|---:|---:|
| 2 | 4.496 / 4.466 | 2.523 / 2.514 |
| 3 | 4.497 / 4.465 | 2.524 / 2.516 |

### Projection and divergence checks

The isolated L2 change on initial fields scales as $h^{2.96}$ on the
common grids. Across all projected runs at initialization, a quarter
period and one period, the largest absolute divergence coefficient
was 2.29e-16, the largest normal trace mismatch was 1.22e-15,
and the largest change in a stored P2 coefficient was 1.04e-17.
At both evolved outputs the L2 change on reapplying the projection
stayed below 1.08e-17. The smallest pressure at the sampled interior
quadrature points was 0.0935 with projection and 0.0472 without.
These bounds apply to the sampled states.

## What the test measures

Both builds use the single-application-thread CPU solver at `6fc9ece`
on MrCharlie with GCC 13.3. The control build replaces the single call
to `minimizeInteriorEnergy` at stage completion with a no-op. It still
evolves the potential and retains all other CT operations. Both builds
use the same HLLD flux, P2 fluid, SSPRK3 update, CFL rule, initial
condition and mesh. The actual number of accepted steps can differ
because the wave speeds depend on the solution. Each trajectory clips
a step to land at $T/4$ and continues to $T=1/\sqrt{3}$. The earlier
[timing study](../README.md) clipped only at $T$.
For compatibility, rerunning `./on 8 2 0 1 0` and `./on 8 2 1 1 0`
without the extra output reproduced every endpoint field in the earlier
timing data. The new accuracy runs shared physical cores 8 and 17 with
their respective siblings 32 and 41. No timings are inferred from them.

The uniform case is the same patch solver with one level. It takes one
fine step per cycle in both modes. A refined case replaces the central
cube $[1/4,3/4]^3$ with cells of half the base spacing. It covers 1/8 of
the volume at every resolution. The mesh stays fixed after the initial
conservative regrid. Base widths are divisible by four, so no refinement
boundary moves. Subcycling takes two fine steps per coarse step.
All diagnostics are taken at synchronized states.

[Rossmanith (2013), §6.3 and Table 6.2](https://arxiv.org/pdf/1310.4251#page=18)
uses magnetic L2 errors and log-log fits for a 3D DG constrained-transport
Alfvén test. Here the primary error is the absolute vector norm

$$
E_B = \left(\sum_{K\,\mathrm{leaf}} \int_K
\left|\mathbf{B}_h(\mathbf{x},t)-\mathbf{B}(\mathbf{x},t)\right|^2
\,dV\right)^{1/2}.
$$

The field is the full RT2 curl plus background, including the interior
modes affected by the projection. The reference is the analytic wave,
evaluated at the actual time. The diagnostic uses a tensor product of
five Gauss–Legendre points per axis, distinct from the solver's Lobatto
nodes. It reconstructs P2 momentum, density and conserved energy and
computes pressure with the full magnetic field. The interface RMS uses
only cells touching a coarse–fine face on either side, with the integral
divided by their combined volume before taking the square root. This
band shrinks as the grid is refined. The separate wave and density L1
diagnostics retain the [cell-average definitions](../README.md#measurements).

At each output the diagnostic also projects a **copy** of the potential.
It computes the L2 norm of the resulting field change by the exact
diagonal Legendre mass matrix and checks the P2 coefficients against the
stored modes. The initial change measures the projection in isolation.
The change after evolution measures how much a second projection could
still remove. Each removed basis vector has total degree at least three
and zero normal trace, so the projection leaves every P2 field unchanged.
This explains the smooth approximation property. Time evolution also
depends on tangential traces, so its order needs a separate measurement.

For successive base widths $n_i<n_j$, the rate is
$\log(E_i/E_j)/\log(n_j/n_i)$. Fitted orders are the negative slopes of
least-squares fits of $\log E$ against $\log n$ with equal weight per
resolution. The measured rates include both space and time errors.

## Reproduction

Use a fresh directory with `REPO` pointing at the repository, `STUDY`
at `benchmark/amr_mhd_nested`, and `CPUS` a comma-separated list of
allocated logical CPUs. The build uses two concurrent compiler processes.
The sweep runs one trajectory per available logical CPU. Retain Python
assertions. Each output log is created exclusively.

~~~sh
set -eu
mkdir source
git -C "$REPO" archive 6fc9ece include src/amr_mhd.cpp | tar -C source -xf -
cp "$STUDY"/{wave.cpp,serial.cpp,norms.hpp} .
cp "$STUDY"/convergence/{build.sh,sweep.py,assess.py} .
taskset -c "$CPUS" bash build.sh source
taskset -c "$CPUS" python3 -u sweep.py 0:8,12,16 1:8,12,16
taskset -c "$CPUS" python3 -u sweep.py 0:20 --clock 0
python3 assess.py
~~~

The last command checks the level counts, interface volume, final times,
step ratios, update counts, initial states, uniform clock agreement,
solenoidal constraints, P2 moment preservation and projection residuals.
It writes [errors.csv](errors.csv) and [orders.csv](orders.csv).
In these files, `depth` counts refinements and `sub` is one for the
subcycling flag. To read the three-grid uniform fit directly, use
the `sub=1` rows. The `sub=0` uniform fit includes 20³.
The convergence driver adds an optional eighth argument to `wave`
to specify the intermediate output in periods and enable field norms.
For example, `./on 16 1 1 1 0 0 1 0.25` measures one subcycled
period with the projection.
