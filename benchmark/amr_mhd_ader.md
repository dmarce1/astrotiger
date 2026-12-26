# ADER on periodic MHD patches

Use `--hydro.integrator=ader` on the stationary patch or octree mesh.
The 2D Alfvén wave and Orszag–Tang drivers enter this solver when
`--amr.levels` is positive or `--amr.layout=octree` is selected.
The 3D Alfvén wave always uses patches. The one-dimensional tubes and the
uniform 2D MHD driver retain their Runge–Kutta solver.

The following pair advances the same mixed mesh with two HPX workers.
The first run uses a common step and the second gives each child two
steps per parent step. Both use the same spatial tagging and freeze
the initial layout for this comparison. Set `--amr.parallel=false` to
serialize patch work in the same executable. Use `--hydro.mhdCleaning=glm`
in both commands to compare the alternative divergence treatment.

```sh
./build/astrotiger --run.problem=alfven_wave --grid.cellsPerAxis=16 \
  --hydro.integrator=ader --hydro.mhdCleaning=ct --amr.levels=1 \
  --amr.regridInterval=0 --run.finalTime=0.012 --output.enabled=false \
  --hpx:threads=2 --hpx:use-process-mask

./build/astrotiger --run.problem=alfven_wave --grid.cellsPerAxis=16 \
  --hydro.integrator=ader --hydro.mhdCleaning=ct --amr.levels=1 \
  --amr.regridInterval=0 --run.finalTime=0.012 --output.enabled=false \
  --amr.subcycle=true --hpx:threads=2 --hpx:use-process-mask
```

## Local predictor

[Balsara et al., §§3.1–3.2](https://arxiv.org/pdf/0811.2200#page=23)
use continuous-in-time ADER polynomials with prescribed spatial data and
local iteration. Their magnetic update also uses electric fields at shared
edges. [Balsara (2001)](https://doi.org/10.1006/jcph.2001.6917) describes
the need for consistent electric integrals when fine cells take smaller
steps. The particular combination below adapts those ideas to the
[existing DG patch solver](../src/amr_mhd.cpp) and its
[vector-potential basis](../include/amr_potential.hpp).

Write $s=(t-t_0)/\Delta t$ on one local step, $N$ for the spatial order,
and $L$ for the strong derivative of the projected fluxes with a minus
sign, plus the GLM source when selected. This cell-local operator uses
the physical flux, with no neighbor solves. Let $P_j$ retain spatial
terms of total degree at most $j$. The predictor starts with

$$
a = \Delta t\, P_{N-2}L(U_0), \qquad q(s) = U_0 + s a.
$$

The order-two solver uses this linear predictor. At order three, integrate
the linear interpolant of the residual at the endpoints of the first
prediction, retaining the spatially constant part of the quadratic term.

$$
b = \tfrac{1}{2}P_0\left[\Delta t L(U_0+a)-a\right],
\qquad q(s)=U_0+s a+s^2 b.
$$

Only $a$ and $b$ need additional modal storage. The predictor evaluates
the full initial magnetic curl in the CT case. It retains the high normal
modes that would be lost by projecting that initial field onto the fluid
basis. Intermediate local predictions need not have matching normal
traces. For each CT Riemann solve, both traces use their arithmetic mean
normal field. Each total energy changes by the corresponding change in
magnetic energy to preserve the gas pressure in that face state.

## Correction and clocks

Two Gauss points in time supply the average physical volume flux and the
average HLLD or HLL numerical flux. The weak DG lift applies one shared
flux to both neighbors, with spatial restriction on a hanging face.
A parent accumulates all contributions until the end of its step.
For GLM, volume quadrature spans a patch step and face quadrature spans
the shorter of the adjacent steps. The damping term enters both the
predictor and the corrector.

For CT, four quadrants must agree on the electric integral at a shared
edge. The solver evaluates the flux and electric quadrature on each
finest time interval and advances the potential at that cadence.
It freezes the starting potential on coarser patches until their fluid
step ends. The fluid predictor, conservative update and limiter run once
per local step. This extra CT quadrature matters when comparing timings.
The reported `cell_updates` counts fluid steps and excludes repeated
electric-field quadrature. Check `divB_modal_max` and `Bn_jump_max` at
synchronized endpoints, where the magnetic field is the curl of the
shared potential.

The HPX phases operate on disjoint patch data. The limiter reads only
neighbor means, including predicted means from a waiting parent.
Patch-internal faces can update both cells in the same task. External
faces and electric trace synchronization remain ordered. A failed
physical-state check retries the entire synchronized interval at half
the requested step. Restart files contain the synchronized state and
the CT potential when applicable. Repeat the original integration,
cleaning, layout and subcycling options on restart.

## Checks

```sh
ctest --test-dir build --output-on-failure \
  -R '^(AmrMHD[.]Ader|Problems[.]AmrMhd(Ader|Restart))'
```

The [unit tests](../tests/test_amr_mhd.cpp) exercise both cleaning choices
on regridded 2D and 3D waves, a three-level limited vortex and a uniform
GLM damping problem. The [driver test](../tests/check_amr_mhd.cmake)
compares restart diagnostics on synchronized and subcycled 2D waves and
checks for incompatible cleaning modes. These tests cover short evolutions.
Long-time stability and convergence for every shock and layout combination
remain separate numerical questions.
