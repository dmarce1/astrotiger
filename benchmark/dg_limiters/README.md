# Newtonian DG limiter comparison

The two runs use the same hierarchical primitive jump limiter. A zero
threshold runs it in every cell. A positive threshold enables the
[Kochi and Ramakrishna FS2 detector, Eqs. 9–11](https://arxiv.org/html/2309.11973v2).
The detector tests density and total energy separately. It uses the
target polynomial to predict each neighbor mean on that neighbor's volume.
A sum of absolute prediction errors above the threshold times the largest
absolute mean in the stencil triggers limiting. The two tests are combined
with a logical OR.

On a Cartesian stencil only pure normal Legendre modes contribute to each
predicted mean. The P2 weights are 1, ±2 and 6. For AMR, the patch solver
uses its existing face ghosts at the target resolution and stage time.
The sensor adds no ghost fields or EOS calls. Helmholtz now exchanges the
highest modes too, since the primitive moment limiter uses them when
comparing facing moments.

The threshold is a run parameter. The value 0.03 below is a trial setting
for these tests. Total energy depends on the inertial frame. A change in
shear, tracer or mixed modes alone can escape detection. Smooth cells still
undergo admissibility checks, and the ideal-gas solver can redistribute
linear modes to conserve moments.

## Reproduction

Use the usual HPX, HDF5 and Silo environment. The benchmark hook requires
CMake 3.19 or later. Run in an allocated CPU slot.

```sh
export TMPDIR=/var/tmp
build=$(mktemp -d /var/tmp/octoII_dg_limiters.XXXXXXXX)
cmake -S . -B "$build" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -fno-fast-math -ffp-contract=off" \
  -DCMAKE_PROJECT_octoII_INCLUDE="$PWD/benchmark/dg_limiters/target.cmake" \
  -DOCTOII_BUILD_MMS=OFF -DOCTOII_JAMES=OFF -DOCTOII_CUDA=OFF \
  -DOCTOII_HELMHOLTZ=ON -DDG_LIMITER_HELMHOLTZ=ON -DDG_LIMITER_WIDTH=32
cmake --build "$build" --target dg_limiter_compare -j2
APEX_DISABLE=1 OMP_NUM_THREADS=1 "$build/dg_limiter_compare" 6 0.035 0.03 > results.csv
python3 benchmark/dg_limiters/summarize.py results.csv
```

Arguments give the number of measured pairs, stop time and positive threshold.
Zero pairs exercises both settings without timing. The program warms both
paths before measurement and reverses the order on alternate pairs.
The clock covers complete calls to `advanceHydro`, including stage limiting,
timestep selection, retries and endpoint corrections. Initialization and
error integration are outside the measured interval. Each leg starts from
a fresh grid. The end time is shared, so a change in timestep count affects
elapsed time. The CSV also reports nanoseconds per cell per accepted step.

All tests use two-dimensional, periodic, total-degree P2 DG. The moving
contact has density `1 + 0.2 sin(2π(x − t))`, velocity (1, 0) and pressure 1.
The ideal gas also uses two mirrored Sod problems, with discontinuities at
1/4 and 3/4 and γ = 5/3. The two Riemann solutions remain disjoint through
the selected time. Both ideal-gas problems run with SSPRK3 and ADER.
The optional Helmholtz contact uses SSPRK3 on an 8 × 8 grid with the default
carbon composition and units.

Errors integrate the absolute differences of the final DG polynomial from
the exact solution at 6 × 6 Gauss points per cell. Velocity error uses the
Euclidean norm. The minimum, maximum and peak errors are sampled there too.
`max_abs_drift` is the largest absolute change in the four periodic integrals
of mass, momentum components and gas energy from before initial limiting.
