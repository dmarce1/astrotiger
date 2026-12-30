# Patch timesteps for modal ADER hydro

Use `--hydro.integrator=ader --amr.levels=1 --amr.patchTime=true` with the
periodic ideal Euler driver. The option is off by default. It requires
`--amr.subcycle=true` (the usual AMR default), spatial refinement ratio 2,
one locality, CPU execution and no shadow tagging, species, split sources
or frame motion. Both rectangular patches and octrees work in 2D and 3D.
The library entry point is `mesh.advance(t, stop, amr::TimeStepping::patch)`.

## Method

[Dumbser et al. (2007), Eqs. 15–16](https://academic.oup.com/gji/article/171/2/695/657128)
integrate ADER fluxes on overlapping predictor intervals, retaining already
computed neighbor contributions. [SeisSol](https://seissol.readthedocs.io/en/v1.1.3/local-timestepping.html)
groups elements by their CFL limits and limits the timestep ratio across faces.
Here each OctoII patch is a unit of scheduling.

At the start of each synchronization interval the patch limit is

$$
 d_p = \frac{C_{\rm ADER} h_p}{(2N-1)\sum_j \max_{x\in p} (|v_j(x)|+c(x))}.
$$

Here $N=3$ is the number of modes per axis and the directional maxima use
the existing hydro CFL samples. Take the largest of 1, 2, 4 or 8 times
the shortest limit that fits the longest limit. Clip that interval to the
remaining time. Each patch takes the largest dyadic subdivision that fits
its limit. Propagate the 2:1 time constraint over the limiter and dual
energy stencils by shortening steps. If this removes the slowest bin,
use the first common endpoint. The eight-tick cap bounds the time between
CFL samples. As for level subcycling, a failed admissibility check rolls
back the whole interval and halves all steps.

For each shared face, evaluate both predictors over their common time
interval. Either the spatially coarser side or the spatially finer side
may have the longer predictor. One flux integral enters the two updates
with opposite signs, retaining the usual area projection at spatial
mortars. The unfinished patch accumulates contributions directly in its
trial state. The limiter and dual-energy stencils read its predictor
at the midpoint. Scheduling adds a byte per patch and reuses the speed
workspace. There is no additional face register. Checkpoints contain
synchronized states and a policy marker. Missing markers denote legacy
stepping. Recompute bins after restart or regridding.

## Reproduce the comparison

```bash
export TMPDIR=/var/tmp
cmake -S . -B /var/tmp/octoII_time -G Ninja -DCMAKE_BUILD_TYPE=Release \
  -DOCTOII_CUDA=OFF -DOCTOII_BUILD_MMS=OFF -DOCTOII_JAMES=OFF \
  -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -fno-fast-math -ffp-contract=off"
cmake --build /var/tmp/octoII_time --target ader_patch_time -j1
/var/tmp/octoII_time/ader_patch_time 32 8 .012 > local.csv
```

The standalone executable takes base width, repeat count and end time.
Each pair starts from identical projections on eight periodic strips in x.
The single-level mesh has equal widths. For the mixed mesh the right half
is refined by two. The fixed layout removes tagger and regridding costs.
Each mode warms up once, then the order alternates. Only complete advances
are timed, including CFL selection, prediction, correction, limiting,
dual energy and any retries. Counts include only accepted updates.

* The two stationary contacts have density 1/64 in the first strip and
  1 elsewhere, constant unit pressure and zero velocity. The speed contrast
  is eight. On the mixed mesh a fast coarse patch touches a slow fine one.
* The moving contact has density $1-0.94\cos(2\pi(x-0.125-0.5t))$,
  velocity (0.5, 0.25) and unit pressure. Compare against analytic cell means.
* Periodic Sod starts the two shocks at x = 1/4 and 3/4. Compare against
  the mirrored Riemann solutions, averaging 512 midpoint samples per cell.
* Uniform flow at rest on the mixed mesh measures the control case.

The density error is the volume-weighted sum of absolute cell-mean errors.
Drift is the largest absolute change in integrated mass, either momentum
component or total energy. The driver also checks a 3D mixed mesh before
timing. These runs measure one CPU worker, with no distributed or GPU work.

## Sagan results

The [raw observations](sagan.csv) use one pinned core of a Ryzen 9 3900X
on 2026-12-29. GCC 15.2 compiled both methods in the same binary with
the release flags above and `-march=native`. This measurement used the
2D and 3D ADER instantiations on base `c14c72c9`, base width 32 and
end time 0.012. Each row reports median milliseconds from eight pairs.
Speedup is the median of the eight level / patch time ratios. Brackets
show the 25th and 75th percentiles of those ratios by linear interpolation.

| Problem | Level ms | Patch ms | Paired speedup [quartiles] | Level updates | Patch updates |
|---|---:|---:|---:|---:|---:|
| Same-level stationary contact | 114.51 | 40.01 | 2.801× [2.771, 2.844] | 40,960 | 14,720 |
| Mixed-level stationary contact | 547.54 | 102.82 | 5.320× [5.283, 5.341] | 184,320 | 35,200 |
| Moving contact | 303.49 | 125.16 | 2.425× [2.395, 2.439] | 101,376 | 41,728 |
| Sod | 80.94 | 80.77 | 1.001× [0.999, 1.004] | 27,648 | 27,648 |
| Uniform | 66.38 | 66.45 | 1.000× [0.998, 1.000] | 23,040 | 23,040 |

The contacts concentrate high wave speeds in a small area. Allowing the
other patches longer steps saved 64%, 81% and 59% of accepted updates,
respectively. In the mixed stationary case the fastest cells were coarse,
so the level policy also forced extra steps on the entire refined half.
Sod and uniform flow took the same number of updates under both policies
and showed no clear timing difference.

The maximum conservation drift was 4.22e-15. The density errors for
level and patch stepping were 8.963e-7 and 8.487e-7 on the moving
contact, and 0.00306921 and 0.00306913 on Sod. The two stationary
contacts and the uniform control had zero density error. These short
fixed-mesh runs do not establish long-time accuracy or parallel scaling.
