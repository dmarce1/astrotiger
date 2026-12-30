# Full-order DG3 species storage

This fixture advances a moving He/CO contact with transverse composition gradients,
a 2:1 AMR interface and isolated self-gravity. It exercises a complete
`advanceBatch` with one coarse and two fine steps on 32 + 256 active cells.
The second run enables both halves of the guarded aprox13 source. The first run
uses the same 13 species and local Helmholtz EOS with burning disabled.

## Why retain the full basis

[The deal.II step-67 example](https://dealii.org/9.2.0/doxygen/deal.II/step_67.html)
combines RK vector operations with DG operators to reduce storage and traffic.
[Hoang et al., section 3](https://arxiv.org/abs/1905.09705) use temporal
predictions and conservative interface corrections with local time stepping.
[Plewa and Müller](https://arxiv.org/abs/astro-ph/9807241) enforce consistent
species and gas fluxes during advection. Here the original SSPRK(3,3) table,
predictor, limiter and normalized nodal mass fluxes all stay in use.

Each partial density has a mean and nine higher coefficients. Dropping the
quadratic coefficients would remove six modes entering the He/CO face traces,
EOS and 64 Lobatto reaction samples. Storing a residual isotope would save
one thirteenth per field but couple a trace abundance to subtraction of bulk
densities. Neither approximation is used. Checkpoint and halo representations
are unchanged.

## Storage lifetimes

* At the beginning of the synchronized interval the reaction driver saves
  all modes in `savedSpecies`. They survive both source halves and all retries.
* The first fine endpoint becomes `previous` for the next fine step. From
  this point the original means still supply the positivity fallback.
  Its original higher-mode vector can serve as the new trial workspace.
  `returnModes` returns a full-sized vector before commit or retry, so the
  rollback copy can be restored without allocating another polynomial.
* A finest-level patch has no future child queries. The only provisional
  fine extrapolation is at stage 1. When preparing stage 2, form
  `(u + a20 K0) + a21 K1` and `(u + b0 K0) + b1 K1` in their original
  order. The limiter modifies only the former. Keep the latter in slot 0,
  zero and move slot 1 to slot 2, then add `b2 K2` at the endpoint.
  Waiting parents retain both predictors until the last fine flux is known.
  Synchronized steps have no waiting parents. The donor budget still reuses
  slot 0 after the endpoint combination.
* Only local reacting 3D modal Helmholtz RK3 in CPU builds enables the new
  storage plan. CUDA and partitioned runs retain the original scratch plan.
  On the host, the volume loop uses the Helmholtz identity that the mass flux
  equals normal momentum. It reuses the consumed gas rows for velocity and
  synthesizes a partial density once across directions. The 13-component
  DG3 face path saves the selected upwind samples in 1,664 bytes of stack
  space per active call. Both operations preserve quadrature and summation
  order and send no messages.

### Double-array payload

A complete field costs 13 × 10 × 8 = 1,040 bytes per cell. Its means take
104 bytes and its higher modes take 936. The reference allocates accepted
and trial fields, three derivatives and one rollback field. A second
substep adds a seventh field. The compact plan saves one derivative when
there are no waiting children and 936 bytes on every subcycled cell.
Local mass flux and donor scratch take 5 doubles per cell and interior
transfers take 39. The figures include the snapshot and these 352 bytes.

| Reacting RK3 patch | Reference B/cell | Compact B/cell |
| --- | ---: | ---: |
| Synchronized | 6,592 | 5,552 |
| Coarsest waiting parent | 6,592 | 6,592 |
| Subcycled waiting parent | 7,632 | 6,696 |
| Subcycled finest | 7,632 | 5,656 |

For this fixed mesh, add 112 bytes per patch interface for gas and partial
mass plus 624 per mixed interface for six flux modes per species. There
are 208 interfaces, including 128 mixed ones. For a Double_Det run with
diode boundaries, count only actual interpatch interfaces and add 112 bytes
per physical boundary face for its one-sided transfer (one gas and 13 partial
mass integrals). This fixture has no diode faces. The benchmark
reads actual per-block field and transfer capacities after commit and
reconstructs the transient snapshot and released mass arrays from the mesh.
The second sensor uses 16 bytes per cell. The ensuing single-worker burn
uses 8 bytes per cell for rates plus 7,784 bytes for its nodal buffer.
The larger of those phases is counted once. Values describe the peak live
array payload for this step, excluding gas and gravity fields, network
internals, stack frames, vector headers and allocator overhead. Process RSS
also includes unrelated runtime and table allocations. Remapping separately
stages the destination polynomials and may retain old face capacities.
Partitioned modal RK also allocates four fields and two scalars (4,176 bytes)
per remote interface cell in `allocateRemoteSpecies`. These ghost arrays and
the device buffers are unchanged and absent from this local measurement.

## Reference checks

The baseline is `2749ecee`. On a fresh mesh the reacting step's array
payload drops from 2,277,992 to 1,772,136 bytes, or 7,909.69 to 6,153.25
bytes per active cell (22.2%). The 505,856 bytes saved correspond to one
derivative and nine higher modes per isotope on the 256 fine cells.
Passive transport uses 1,968,384 bytes in both builds because it lacks
the independent reaction snapshot.

The reference Release, compact Release and compact Debug snapshots for the
passive and reacting cases together share SHA-256
`0071402f4fc99f634a42b0c12da8fcfcea1b2d3659b2c672fb779ad5d1cb0826`.
The largest discrepancy between the sum of species
and the gas density across all modes is 4.44 × 10⁻¹⁶. All tested means and
Lobatto samples are nonnegative. The reacting run releases 1.4476411881 × 10⁻⁵
in code units and the gas plus potential energy residual after subtracting
the heat is −1.09 × 10⁻¹⁴.

The compact time integration test compares all 130 coefficients with the
full layout at 8, 16 and 32 steps. The first species mean errors against
the analytic relaxation solution are 1.40006 × 10⁻⁵, 1.66452 × 10⁻⁶ and
2.02921 × 10⁻⁷ (orders 3.07 and 3.04). The existing smooth two-species
subcycled RK3 transport check gives orders 2.90 and 3.00. These tests
isolate the time update and smooth advection. The sharp reacting interface
is checked by direct comparison with the full-order solution.

All 20 species tests, the reacting hydro retry and restart test and the
3D AMR detonation checks passed in Release and Debug. Debug used GCC
AddressSanitizer and UndefinedBehaviorSanitizer with leak detection off.

## Full-step timing

On Sagan (Ryzen 9 3900X, one pinned HPX worker, sibling reserved), GCC
15.2.0 with native code generation, `-O2 -DNDEBUG` and strict arithmetic,
the [12 alternating pairs](timings.csv) gave these results against
`2749ecee`. Both executables used that checkout with the same benchmark.
Only the candidate incorporated the storage and transport changes.
Each row reports the two median wall times and the median of the 12
individual reference/compact ratios.

| Full step | Reference (s) | Compact (s) | Paired ratio | Range | Faster pairs |
| --- | ---: | ---: | ---: | ---: | ---: |
| Passive | 0.76253 | 0.75314 | 1.0123 | 0.911–1.033 | 8/12 |
| Reacting | 5.40813 | 5.36814 | 1.0090 | 0.963–1.056 | 8/12 |

The median paired elapsed-time reductions were 1.22% and 0.89%.
Run-to-run variation exceeded both gains. The host volume loop reduces
13-species synthesis calls from 39 to 13 per cell batch and velocity
divisions from 39 to 3 per quadrature point at the source level. The
face loop halves the number of upwind trace evaluations. Neither change
reduces the 64 reaction samples per cell per source half. These timings
cover only the reduced local problem, before the separate cold-fuel
screening change. They do not predict the speed of a production merger
or a GPU or distributed run.

## Reproduction

Set `bench` to the absolute path of `benchmark/species_dg_storage` in
the optimized checkout. Use this same benchmark for both source trees.
In a shell with HPX, mathlib and the nuclear dependencies available, set
`src` to the selected checkout and `build` to its own build directory.
On Sagan use an assigned core and place both directories for build products
under `/var/tmp`. Use an unmodified reference checkout for the first run.

```sh
export TMPDIR=/var/tmp
cmake -S "$src" -B "$build" -G Ninja \
  -DCMAKE_PROJECT_octoII_INCLUDE="$bench/targets.cmake" \
  -DBUILD_TESTING=ON -DOCTOII_BUILD_MMS=OFF -DOCTOII_HELMHOLTZ=ON \
  -DOCTOII_CUDA=OFF \
  -DOCTOII_JAMES=ON -DOCTOII_NUCLEAR_NETWORK=aprox13 \
  -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_CXX_FLAGS_RELEASE="-O2 -DNDEBUG -fno-fast-math -ffp-contract=off"
cmake --build "$build" -j1 --target species_dg_step species_dg_tests \
  amr_detonation nuclear_hydro_tests
cd "$build"
export APEX_DISABLE=1 OCTOII_CUDA=0
./species_dg_tests
./amr_detonation
./nuclear_hydro_tests
./species_dg_step state.bin
```

Use `cmp` on the two snapshots to compare the step duration, heat release,
potential energy, every gas mode and all 13 species polynomials after each
of the two cases. Repeat with a Debug build. For timing run
`./species_dg_step --time` in alternating order on the same pinned core.
Each invocation warms the transport path once and measures a first full step
on fresh meshes, including scratch allocation. Initialization, gravity setup
and the post-step checks are outside the timer.
