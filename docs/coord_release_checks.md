# Evidence for the mapped grid release matrix

## Magnetic flux and spacetime charts

After adding `Coord.MHD` and `Coord.Relativity` to the root build,
all 38 single-locality Release tests and 22 selected sanitized Debug
tests passed on Sagan. The other two sanitized Debug regrid executables
matched the previously tested binaries byte for byte. Their earlier
results remain separate. Both new tests passed again in both builds after
adding rejection checks for nonfinite shift, invalid lapse or volume,
indefinite metric and singular or nonfinite area.

* [Magnetic flux](coord_mhd.md) used 910 independent single-edge
  circulations. Every one preserved the cell balance exactly. A refined
  ball included 64 split sides. This tests the discrete curl on each fixed
  forest. Fluid evolution and magnetic transfer between forests remain open.
* [Relativity](coord_relativity.md) transformed all 58 spatial field
  gradients and integrated proper and densitized measures separately.
  In flat spacetime on an annular chart the connection was nonzero and
  the largest absolute Riemann component was below 4.1e-10. A curved
  lapse profile supplied an independent nonzero control. These are
  local chart checks, without a dynamical spacetime update.

## Adaptive components on Sagan

The joint CPU build at `3e64460c` passed **36 of 36** single-locality
Release tests and **22 of 22** selected Debug tests with GCC 15.2.
The Debug build used `-O0 -g1 -fsanitize=address,undefined -fno-omit-frame-pointer`.
Each selected executable linked both sanitizer runtimes. The two longer
nodal and WENO regrid tests ran again on this revision because the new
executables differed from those tested earlier.

For Release, select `^Coord[.]` and exclude the two distributed forest
entries. For Debug, also omit the original 14 evolution tests that end in
`ball`, `boxes`, `probe`, `rotation`, `sod`, `vortex`, `transport`, `shock`,
`steps`, `wave`, `seams`, `Radiation.pulse` or `evolution`. Build the test
targets first. Require each registered command to exist and every selected
test to pass. The [qualification matrix](coord_release.md#mapped-qualification-queue)
keeps the production status separate.

| CTest under `Coord.` | What the combined tests exercised |
|---|---|
| [Nodal.regrid](coord_nodal_dg.md) | A contact crosses the curved interface during four prescribed regrids in RK3 and ADER3 |
| [Weno.regrid and Weno.rollback](coord_weno.md) | Reconstruct after each of six mesh changes and recover from a rejected change |
| [AMR.checkpoint](coord_amr.md#disk-checkpoint-and-restart) | Match the uninterrupted 64-step solution across HDF5 restarts, refuse 28 invalid files and retry a failed regrid |
| [GravityModal](coord_gravity.md) | Use the same transported mass in the energy budget and the gravitational work at each RK stage for a prescribed field |
| [Particles.Ballistic](coord_particles.md) | Change a seven-root ball to 14 and then 42 leaves, route across hanging faces and restore from memory within one process |
| [Outer.shell and Outer.pulse](coord_outer.md) | Connect two finite layers to the ball and compare an outgoing scalar pulse with a longer domain |

The adaptive comparisons use one process. Distributed adaptive exchange
and CUDA parity remain open. The scalar pulse has no incoming mode,
so it cannot measure reflection of a two-way wave.

## Wave 3 CPU components on Sagan

Starting from `13dd6fcc`, the joint build combines synchronized AMR
(`5109b2f0`), radiation (`de42f468`), nodal DG (`9cb2e0bd`) and finite
volumes (`e83bc315`). GCC 15 passed all 28 single-locality Release
checks under `Coord.`. The first Debug build lacked sanitizer instrumentation.
A separate build on `e365ea43` passed the 14 checks outside the evolution
suite with AddressSanitizer and UndefinedBehaviorSanitizer. The earlier
forest exchange is separate. These results cover the tested components
and their common interfaces. No mapped production dispatch, distributed
adaptive evolution or GPU execution is implied.

[Coord.SectorMoments](../tests/coord_release/check_moments.cpp) compares
projected P2 modal DG, three-node nodal DG and finite-volume means against
closed-form physical integrals over 88 annular sectors at two levels.
The test uses density $1+r^2$, Cartesian momentum $(x/4,y/8)$ and energy
density 5. Each radial integral includes the polar weight $r$. The angular
index starts at the positive x-axis. An initial extra half turn in the
reference reversed both momentum signs and failed the check.

For three Gauss nodes, the angular integral of sine or cosine has error
at most $h^7/2016000$ for angular width $h$, since the absolute sixth
derivative is bounded by one. The test multiplies this by the radial
moment and checks both rescaled momenta separately. Each method must
also reject a reflected momentum and a density integrated with uniform
radial weight. This projection test leaves reconstruction, time stepping
and seam fluxes to their respective evolution tests.

## Combined CPU checks on Sagan

The root CMake build registers the geometry, forest and independent
integral checks under `Coord.`. With GCC 15.2, Debug and Release passed the
serial tests and the two-locality forest exchange. At each distributed
stage the owners solved 374 and 322 tiles, then swapped those counts on
migration. The idle-owner case solved all 696 tiles locally with zero
traffic. These tests cover static topology and geometry. They do not
qualify a mapped production solver.

Two extra regressions failed before the precision correction. The annulus
lost a supplied inner radius of 1e-10 through midpoint cancellation.
The wedge inverse accepted points halfway inside a hole of radius
2^-50. Both pass with the radial map anchored at the supplied inner
radius and a physical inner-bound check in the wedge inverse.

The first distributed Debug launch crashed before solver output. The
test now uses the [same Open MPI setting as the tracers](distributed_tracers.md#controlled-cpu-results)
to disable its memory patcher for that test. The unchanged executable
then completed both localities but LeakSanitizer reported allocations
during shutdown. The passing run kept leak detection enabled and used a
local suppression file matching `libpmix.so`, `libopen-pal.so`, `libmpi.so`
and `libhsa-runtime64.so`. These suppressions are not project defaults.
Release ran without the Debug workaround.

Use the [matrix](coord_release.md) to identify the exact route under review.
A pilot on one backend establishes only the tested combination.

## Cartesian control · component baseline only

The original CPU control at `ca6d8340f0eec0a1180a62af1326e42de9de320b`
ran on Sagan on 2026-12-31, one physical core, GCC 15.2.0, system GoogleTest.
No OctoII executable or HPX worker was started. The three existing translation
units were compiled directly with C++23, `-march=native`, `-fno-fast-math` and
`-ffp-contract=off`. The builds differed only in `-O3 -DNDEBUG` versus `-O0 -g1`.

| Existing source | What the tests exercise | Debug | Release |
|---|---|---:|---:|
| [WENO](../tests/weno_reconstruction.cpp) | cell averages, mixed modes, convergence and stencil selection | 8/8 | 8/8 |
| [Nodal](../tests/test_dg_nodal.cpp) | Gauss and Lobatto operators, SIMD lane and scaling checks | 8/8 | 8/8 |
| [Transfers](../tests/test_amr_transfer.cpp) | orders 1–4 in 1D–3D, projections, space-time faces and conservative mortar lifts | 27/27 | 27/27 |
| **Original control** | **15 suites, zero skips** | **43/43** | **43/43** |

Both manifests contain the same 30 project inputs including `tests/dg_reference.hpp`.
The SHA-256 of the path-sorted `sha256sum` manifest was
`5ccbac806c173e43d4c6a04a6ccb71eb5b3516c9695c450820a64a81e8164a08`.
This cross-configuration check leaves the before/after comparison open.
There is no production catalog capture, Cartesian solver comparison, device
parity or timing claim in this record.

### Reproduce after scheduling

Use a fresh output directory for each checkout and configuration. On Sagan
place the directories and compiler scratch under `/var/tmp`. Reserve the
assigned CPU pair and pin the whole single-job process tree. In the chosen
checkout, set `out` to the fresh directory and `mode` to `Release` or `Debug`.

```bash
set -euo pipefail
export TMPDIR=/var/tmp
flags=(-std=c++23 -march=native -fno-fast-math -ffp-contract=off -Iinclude -Isrc)
case "$mode" in
  Release) flags+=(-O3 -DNDEBUG) ;;
  Debug) flags+=(-O0 -g1) ;;
  *) exit 2 ;;
esac
for t in weno_reconstruction test_dg_nodal test_amr_transfer; do
  g++-15 "${flags[@]}" -MMD -c "tests/$t.cpp" -o "$out/$t.o"
done
awk '{for(i=1;i<=NF;i++) if($i ~ /^(src|tests|include)\//) print $i}' "$out"/*.d |
  sort -u | xargs sha256sum > "$out/inputs"
sha256sum "$out/inputs"
g++-15 "${flags[@]}" "$out"/*.o -lgtest_main -lgtest -pthread -o "$out/standalone"
"$out/standalone" --gtest_output=xml:"$out/results.xml"
```

From the revision containing the [offline checker](../tests/coord_release/check_cartesian.py),
compare like configurations. A single file audits the baseline. Two compare
completed case identities and parameters or the full public catalog including
build flags, defaults, modes, aliases, availability and AMR layouts. Review
any intentional changes, including additions. Keep the original record.

```bash
python3 -B tests/coord_release/test_check_cartesian.py
python3 -B tests/coord_release/check_cartesian.py gtest "$before/results.xml" "$after/results.xml"
python3 -B tests/coord_release/check_cartesian.py catalog "$before/catalog.json" "$after/catalog.json"
python3 tests/check_source_size.py
```

### Paired production runs still required

1. Compare the integration candidate with its immediate pre-change parent.
   Rebuild both on the same machine and core set with matched compiler,
   libraries, FP flags, CMake cache features, backend selection, input and
   output controls. Save both commits, tracked and generated input hashes,
   build and runtime logs, return codes, hardware, placement and memory peaks.
   Compare each to the original control where the inputs still match.
2. In an approved HPX window capture `octoII --run.catalog` as JSON from each
   binary. Exercise [catalog dispatch](../tests/check_amr_catalog.py) and
   expected rejections, including invalid chart and coupling requests. Verify
   accepted order, integrator, physical model, number of leaves by level,
   localities, backend and nonempty device/remote work from the actual runs.
3. First compare unchanged Cartesian `sod` and `gresho` at width 64 and
   `sod_3d` at 16, P2 RK, one CPU locality, final time 0.01. Add periodic
   `mms_hydro` at orders 2 and 3 on widths 8/16/32 to time 0.04. With MMS
   enabled include the [mixed fixed mesh](amr_benchmark_routes.md) with
   `amr.levels=1`, ratio 2, level partition, octree block 2, threshold 0.5,
   synchronized steps and regrid interval 0. Confirm both levels contribute.
   Compare steps, dt history, physical output fields, conserved integrals,
   minima, limiter counts, errors and restart results. Keep exact comparisons
   where the old deterministic path is unchanged. Investigate deviations
   before changing tolerances.
4. Repeat with explicit mapped identity and then each eligible chart via the
   same user entry point. Require the sharpest applicable independent checks
   below. Expand from scalar CPU to SIMD, HPX and forced CUDA only for the
   specific combinations selected. Verify old Cartesian restart compatibility
   and mapped restart on one and two localities, including a change of owners.

## Independent geometry checks

[The standalone C++ check](../tests/coord_release/check_geometry.cpp) consumes
the geometry and forest headers directly. Compile with the same host flags
as the controls, once per configuration. It requires both header sets from
the agreed source revisions. In a combined checkout the ordinary include
directory suffices. No CMake registration or HPX startup is needed.

```bash
g++-15 "${flags[@]}" tests/coord_release/check_geometry.cpp -o "$out/geometry"
"$out/geometry"
```

* Integrate `J` and each component of the outward area vector separately
  with composite eight-point Gauss–Legendre quadrature on eight panels per
  logical axis. The constants and long-double reductions are independent
  of OctoII’s quadrature. On every closed cell require ∮ nⱼ dS = 0 and
  ∮ xᵢ nⱼ dS = δᵢⱼ V, with V determined analytically. This tests each
  Cartesian linear flux individually. A shared erroneous scale on all
  faces and in J cannot pass by cancellation.
* Check stretching, a translated anisotropic box and a strict subcell of
  the manufactured warp. The image of [0,¼] × [0,½] has area ⅛ + 0.05/π.
  Check annulus, disk, extrusion, ball and shell roots individually. Subtract
  the core from the exact disk or ball measure and divide among congruent
  wedges. Compare physical surface measures as well as vector integrals.
* For the annulus with radii ½ and 2, refine either neighbor of the arc at
  r = 5/4 over [0,π]. For the first quadrant the length is πr/2, the outward
  radial vector integral is (r,r), and ∫x dS = (r²,r²). The matrix ∫x⊗n dS
  has diagonals πr²/4 and off-diagonals r²/2. Reflect x for the second
  quadrant and reverse normals on the other side. Check every tile and the
  unsplit semicircle. Compare the actual two charts at each point before
  integration. Do not substitute the negated owner area for the peer.
* For the ball with core half-width a = ½, the +Y face meets wedge 3 whose
  first tangent points toward −X. The four tiles have area a² and centroids
  (±a/2,a,±a/2). Use integer owner tile bits with the appropriate reversal.
  Require the exact count and sequence in both refinement directions.
* For these smooth finite fixtures use 256 binary64 epsilons times the largest
  of the absolute sum of contributions, analytic magnitude and dimensional
  scale (area for a normal integral, length × area for a first moment).
  The bound includes quadrature error for these fixtures and is independent
  of the solver’s tolerance. It does not transfer to a low-order DG operator.

[Kopriva et al., §5, conditions V and F and Eq. 44](https://arxiv.org/pdf/1809.05206#page=12)
derive separate volume and face requirements for free-stream preservation.
[Chan, Bencomo and Del Rey Fernández, pp. 11–15](https://arxiv.org/pdf/2005.03237#page=11)
relate mortar interpolation, weighted return projection and metric accuracy
to quadrature exactness. These results motivate a separate test of every
discrete mode after the analytic checks. No close precedent was found that
qualifies this combination of OctoII drivers, HPX ownership and coupled
physics from a single geometry test.

### Wave 1 results · checked components

The check used its own source blob `7352cfe8ecba69c590e37bf0fb1ca0c0810ffe4f`
on the Cartesian control, with the following frozen headers. The compiler
dependency list also contained the unchanged `box.hpp` and `face.hpp`.
Input hashes agreed before and after the runs.

| Owner commit | Header under `include/coord` | Tested Git blob |
|---|---|---|
| `abf07a33` | `geometry.hpp` | `17e0ecb35f546c4b69b0630159c094b3bd66f8b8` |
| `abf07a33` | `geometry_charts.hpp` | `b0af9d5a19281a1abaa117e072c48c2607941c8a` |
| `6061931a` | `forest.hpp` | `214f4f4aa92575d471a79061904c8367c5be84bd` |
| `6061931a` | `forest_geometry.hpp` | `5418ee4512f3a08a4662760a8238c222d040f948` |

Debug and Release each passed 28 cell checks, five arc mortars and nine
square mortars with both sides evaluated. The following faults were injected
one at a time into scratch copies of `sides` immediately after evaluating
`p` and `q`. Both copies passed the pairwise position and normal comparisons
and exited with failure on the independent check, as required.

| Injected fault on both sides of hanging tiles, Release | Independent observable | Expected | Measured |
|---|---|---:|---:|
| Multiply every area component by ½ | quarter-circle length | 1.96349540849362 | 0.98174770424681 |
| Negate physical x in 3D | first x moment of square tile | +0.0625 | −0.0625 |

The phase 02 owner’s separate Release CTest log for `6fb6ef49` showed
4/4 passing, including one and two HPX localities. Only the CMake invocation
changed after `6061931a`. In each distributed ownership arrangement, 244
of 696 tiles crossed localities, including 80 hanging tiles. The two solve
counts swapped from 374/322 to 322/374 on migration. The fixture recorded
5,856 payload bytes in four packets per active exchange, excluding setup
and transport overhead. With all tiles on one locality it reported zero
payload traffic. This is evidence for the test exchange only.

These tests cover the analytic maps and the actual integer mortar adapters.
They use neither the production solver's quadrature nor a time update.
In particular the pairwise comparisons here concern coincident physical
points. For translated periodic links first bring both positions into one
frame, subtracting the translation times the area from the peer's first
moment. Check equal and opposite flux in that frame.

## Solver acceptance gates

* **Metrics and free streams.** Use a constant Euler state with nonzero
  velocity in every direction. Test all DG modes or nodes before and after
  the mass solve, RK stages and accepted steps. Repeat across rotated 1:1
  and 2:1 faces, corners and both coarse-side choices. Check exact affine
  normals, pullback and cofactor identities, inverse maps, bad parameters
  and singularity rejection in the chart suite. Exercise the actual mass
  and trace projections as well as the analytic chart.
* **Budgets.** For each invariant integrate the physical state over active
  leaves once. Require ΔQ + outward boundary transport − integrated sources
  − floor changes − explicit remap corrections = 0 within the recorded
  numerical bound. Count each physical interface flux once, check its signed
  scatter separately and require a conservative remap to have zero net
  correction. Include accepted-step time weights, hanging substeps, reflux
  and excluded or escaped material. Reject any unaccounted drift.
* **Roundoff.** Record the operation depth k, unit roundoff u = 2⁻⁵³,
  sum of absolute terms S and the reference reduction for each comparison.
  For a k-deep sum use γₖ S with γₖ = ku/(1−ku) when ku < 1. Include
  upstream evaluation, quadrature and projection errors separately. Scale
  face rates by physical cell volume and bound modal amplification by the
  actual inverse mass operator. Calibrate bounds against a higher-precision
  or compensated reference on the control before judging candidates.
* **Smooth flow.** Use at least three successively refined meshes at the
  same physical end time. For pointwise error e report ∫|e| dV / ∫dV and
  √(∫e² dV / ∫dV) globally and on leaves touching a root seam, with the
  same restriction in numerator and denominator. Use independent physical
  quadrature and report the band volume, resolution h and log(E₁/E₂) /
  log(h₁/h₂). Establish the expected rate from spatial order, geometry,
  limiter, temporal order and dt scaling. Keep the baseline and expected
  acceptance range with each case. Record seam maxima, positivity, accepted
  dt and retries. Crossing shocks use integral, jump and positivity checks.
* **Coupled cases.** Test rotation with pressure p₀ + ρΩ²R²/2 and track
  angular momentum. With gravity check isolated sphere and off-axis force,
  torque, binding energy and conservative work. For radiation require a
  rotated pulse, a diffusion limit, zero equilibrium exchange and total
  energy and momentum across unequal gas and radiation meshes. Check
  particle IDs, ownership and escape, reporting packet sampling uncertainty.
  Check CT edge circulation and divergence separately from GLM damping.
  For GR distinguish computational J and physical √det γ. Apply each factor
  once, then check Minkowski curvature, baryon/floor budgets, face jumps
  and constraints. Isolate each chemical, nuclear, passive or EOS coupling.
* **Performance and distribution.** Schedule paired, warmed repetitions
  on the target hardware. Hold the build, worker affinity, workload, initial
  state and output cadence fixed. Compare per-root descriptors, compact
  caches and recomputation with the Cartesian scalar-spacing path. Report
  peak allocation, bytes per cell and face, instructions, transfer bytes
  and message count, dt, wall time per step and time to common physical
  time at matched resolution and matched error. Keep profiling separate
  from timings. Verify stable APEX action names locally and remotely with
  actual remote work, and verify the HPX-only communication path. No
  performance result follows from static inspection or test duration.
