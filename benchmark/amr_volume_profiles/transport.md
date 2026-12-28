# Transport on resident Euler patches

The two cube problems use the same contact and velocity as the existing
[finite-volume profiles](../volume_hydro.md). In
[Hopkins §4.2.2](https://arxiv.org/pdf/1409.7395#page=14), a planar density
jump moves through a periodic domain at uniform pressure 2.5. The fast boost
is (142.3, −31.4). OctoII also has the slower (1, −1) control. In 3D the
interior is a cube with all three coordinates in (¼, ¾), and the velocity
has a third component of 1. The initial density is 4 inside and 1 outside.
Mass is 1.75 in two dimensions and 1.375 in three. A base width divisible
by four places every discontinuity at a cell face for DG projection.

[PLUTO's moving vortex](https://plutocode.ph.unito.it/Doxygen/Test_Problems/_h_d_2_isentropic___vortex_2init_8c.html)
returns at t = 10 in a periodic box of side 10.
[Ranocha et al.](https://doi.org/10.1007/s42967-021-00159-w) also test a
tilted tube in a three-dimensional periodic cube. The DG driver uses
OctoII's own tilt, boost and temperature perturbation from
`literature_hydro::tiltedVortex`. The transverse coordinates at physical
time t are x + z − 10 − t and √2 (y − 5 − t), wrapping the two differences
into [−5, 5] before multiplying the second by √2. The boost is (½, 1, ½).
The tilt preserves equal x and z momentum. The two useful density
harmonics have indices (1, 0, 1) and (0, 1, 0).

## Running the cases

Use `--hydro.gamma=1.4` with ideal gas, RK, order 3 and CPU execution
(`OCTOII_CUDA=0`). The air model has a separate HPX owner selection.
The Euler accelerator kernels use γ = 5/3. No Air state is routed to them.
Use positive AMR levels or the octree layout. The uniform finite-volume
routes and monatomic DG problems retain their existing equations.

For example, append these options to the two-locality HPX invocation.

```sh
--run.problem=isentropic_vortex_3d --grid.cellsPerAxis=8 --grid.order=3 \
--hydro.gamma=1.4 --amr.distributed=true --amr.layout=octree \
--amr.blockSize=2 --amr.levels=1 --amr.ratio=2 --amr.subcycle=false \
--amr.regridInterval=4 --amr.threshold=.04 --run.finalTime=.1
```

Use `advected_square_3d` or `advected_square_slow_3d` with threshold .08
for the cubes. Omit the `_3d` suffix for the planar analogues. Leave
`grid.boxLength` at its input default. The selected profile determines L.

The [acoustic scaling](acoustic.md) applies to both dimensions. For a
vortex, q = X/10 and τ = t/10. For a contact L = 1. The output mesh and
time are physical. Global mass and total energy include L² or L³. The
version 11 checkpoint stores `advected_profile` (1 fast, 2 slow, 3 vortex),
`advected_length` and `advected_tau`. The reader checks these with the
dimension, gas, time, cycle, refinement ratio and regridding schedule.
Keeping the absolute solver clock avoids rounding it a second time during
restart. Version 10 remains specific to the acoustic profiles.

## Validation on MrCharlie

Configure the optional check using the HPX launcher of the production
build and the following extra CMake settings.

```sh
-DCMAKE_PROJECT_octoII_INCLUDE="$PWD/benchmark/amr_volume_profiles/pilot.cmake" \
-DOCTOII_AMR_TRANSPORT_SUSTAIN=ON
```

```sh
cmake --build "$build" --target check_amr_volume_profiles
ctest --test-dir "$build" -V --no-tests=error -R '^AmrVolume\.Transport'
```

MrCharlie used strict CPU arithmetic with contraction disabled, one
thread per locality. All three short W8 runs started with 256 coarse and
2048 fine cells. The remote owner advanced 1152 cells on the first step.
The short tests compare all modal coefficients and layout against serial
both before and after the one-to-two locality checkpoint. They follow
the fast cube through t = 0.00025, the slow cube through 0.01 and the
vortex through 0.1. The extended cases use two HPX owners and sample
the solution at quarter intervals. Serial comparison in these tests stops at the
first restored state. The W16 vortex checkpoint keeps both owners.

For each sampled state the test checks density, entropy tracer, raw
internal energy and recovered pressure at cell means. The phase check
integrates the piecewise constant density perturbation against complex
harmonics, including leaf volumes and a sinc factor for each oscillating
coordinate. Amplitude is relative to the initial harmonic on the same
initial mesh. Phase error removes the analytic translation modulo 2π.
These are low-order spatial diagnostics. They do not measure pointwise
error at a discontinuity. Scaled drift is the largest sampled change
in a physical conserved integral divided by max(1, |initial integral|).
Logical halo counts include the first step and exclude remapping, file
I/O, HPX framing and diagnostics.

## Results

All times below are physical. The W8 octree uses base width 8, refinement
ratio 2, maximum level 1 and block size 2. W16 doubles the base width. The
tests used synchronized RK, regridding every four cycles. The W16 vortex
started with 12,160 cells, 6,080 on the second locality.

| Case | End time | Cycles | Mesh changes after split | Updates | Halo bytes | Buffers | Scaled drift |
|---|---:|---:|---:|---:|---:|---:|---:|
| W8 fast cube | 1/142.3 | 104 | 19 | 352,288 | 312,346,496 | 1,664 | 2.04e-15 |
| W8 slow cube | 1 | 697 | 32 | 2,557,216 | 2,574,608,096 | 11,152 | 1.50e-15 |
| W16 tilted vortex | 1 | 119 | 8 | 1,530,368 | 868,241,344 | 1,904 | 5.40e-15 |

The fast cube made **one x crossing**. The nominal t = 10 interval would
make 1,423. The slow cube completed its full diagonal circuit and was
fully refined by t = 0.25. At the end, the two x harmonics retained
92.02% and 91.62% of their initial amplitudes respectively, with phase
errors of −0.00313 and −0.00190 radians. Sampled pressure deviations from
2.5 stayed below 1.7e-14 and 8.5e-15 respectively. The raw internal
energy remained positive even when the high Mach flow used the entropy
tracer to recover pressure.

For the [vortex reference interval](../volume_hydro.md), the density error
is the sum over leaves of logical cell volume times absolute mean density
error. The analytic cell reference is `volumeProfile` at the leaf's own
resolution, with the same tensor quadrature as the finite-volume test.

| Base width | t | Mean density error | x+z amplitude ratio | x+z phase error (rad) | y phase error (rad) |
|---|---:|---:|---:|---:|---:|
| 8 | 1 | 0.00546295 | 0.917915 | −0.008926 | −0.001731 |
| 16 | 1 | 0.00100869 | 0.995225 | −0.001060 | −0.0000167 |
| 8 | 10 | 0.0127465 | 0.422574 | −0.458036 | −0.106280 |

**The W8 full-period vortex fails the 0.25 radian phase check.**
The x+z phase error reached −0.23262 at t = 7.5 and −0.45804 at t = 10.
At t = 10 the minimum cell-mean density was 0.835905 and the minimum
pressure was 0.897855. The vortex had diffused substantially. The
positive means and conserved integrals do not establish accuracy.
To reproduce this negative control, use the same HPX launcher and pass
`--sites=2 --prefix=coarse_ --vortex-reference --coarse` to the test binary.
The W16 check uses t = 1. No W16 full-period result or convergence
order is implied.

To isolate distribution effects, the W8 test was instrumented to stream
each leaf's level, box and modal coefficients before applying the phase
gate. A separate t = 1 control uses physical sample times ¼, ½, ¾ and 1.
The t = 10 run uses 2.5, 5, 7.5 and 10. One and two locality streams
matched byte for byte at every sample, including cycle, clock, update
count and drift. Both full-period runs failed the same phase check. The
two-locality t = 10 run used 539 cycles, 29 mesh changes and 1,467,424
cell updates with 1,408,415,232 logical halo bytes in 8,624 buffers.
Scaled drift was 1.47e-15 or less. The same t = 1 comparison used 60
cycles, 2 mesh changes, 158,848 updates and 150,462,464 bytes in 960 buffers.

## Production subcycling and physical output

A second check used the combined production executable with subcycling,
automatic regridding and checkpoint output. Two localities wrote the
first checkpoint at t = 0.00001 using the hyphenated aliases. Serial
and two-locality restarts used the canonical names. Each pair produced
identical data in all 24 scalar attributes and all six planar or seven
volume datasets. An independent Silo reader checked the cycle and time
and matched all 19,326 axis coordinates against the HDF5 leaf bounds
over the eight initial and resumed snapshots.

| Problem | Base width | Physical endpoint | Solver clock | Mass | Energy |
|---|---:|---:|---:|---:|---:|
| Planar vortex | 16 | 0.075 | 0.0075 | 98.24174363 | 344.75933056 |
| Tilted vortex | 8 | 0.075 | 0.0075 | 987.58401956 | 3216.18204015 |
| Fast cube | 8 | 0.00036 | 0.00036 | 1.375 | 14606.171875 |
| Slow cube | 8 | 0.006 | 0.006 | 1.375 | 8.3125 |
