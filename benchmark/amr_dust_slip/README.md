# Periodic gas and dust slip on adaptive meshes

The cosine case in this private CPU check uses the concentration, initial velocities and grain
parameters from [dust_hydro.cpp](../dust_hydro.cpp). Start both meshes on
a uniform 6³ grid of 2³ blocks. Cap each synchronized interval at the next
of 32 equally spaced times through 0.05. Check the gas jump indicator every
two steps and the dust density every four steps. The gas can refine once
and the grains twice. At step 4 both fields refine. At step 8 the two dust
bands straddle the tag threshold, so only one reaches the finest resolution.

## Running the checks

Set `work` to an existing absolute scratch directory and `two` and `three`
to the launcher commands. Use an empty `three` for a two-site build.
In a private test build, supply the normal HPX and HDF5 dependencies,
enable testing and provide a two-locality HPX launcher. The optional second
launcher adds three-locality checks. Each launcher takes the executable
and its arguments and places one HPX worker per assigned physical core.

```sh
printf '%s\n' 'cmake_language(DEFER CALL include "${PROJECT_SOURCE_DIR}/cmake/amr_dust_drag.cmake")' > "$work/register.cmake"
cmake -S . -B "$work/build" -DBUILD_TESTING=ON -DOCTOII_CUDA=OFF \
  -DCMAKE_PROJECT_octoII_INCLUDE="$work/register.cmake" \
  -DOCTOII_AMR_LAUNCHER="$two" -DOCTOII_AMR_THREE_LAUNCHER="$three"
cmake --build "$work/build" --target amr_dust_slip
ctest --test-dir "$work/build" -R 'AmrDistributed.DustSlip' --no-tests=error -V
```

The two-owner writer saves the accepted step 4 before and after the joint
remap and the completed step 32. The one-owner run checks the uniform prefix
against serial `dust::Hydro`, then compares the complete adaptive run with
the writer. Each restart changes ownership to one, two reversed or three
localities. The last owner vetoes both staged grids. Every owner checks
its old state, clock and revisions, retries the remap, and compares all
gas modes and dust fields bit for bit at the remap and final endpoints.
The checkpoints stream at most 64 rows per batch. Verification reads a
second owner-local state for comparison.

## Reading the output

The unit-volume cosine has zero discrete mean. Gas mass is 1, dust mass
is 0.1, total momentum is (0, 0, 0.0025) and initial energy is 0.01503125.
`dv` is the difference between mass-weighted axial velocities. The profile
is spatially varying, so the homogeneous [DUSTYBOX solution of Laibe and
Price](https://arxiv.org/abs/1106.1736) does not predict this velocity.
`gas_gain` measures total gas energy gained since initialization. `dE`
measures the change in gas plus dust energy since the segment started,
adding back the measured kinetic losses during pressureless transport
and remapping. `drag_residual` isolates the source exchange.

- `start` is the accepted step at entry. `steps` is the final step.
  `updates` counts gas and dust cells advanced during that segment.
- `migrated` counts same-resolution cells whose owner changed during a
  remap. `first_dust` counts the subset moved at the joint remap.
  `finer` counts remote drag overlaps in fine cells, gas first.
- `gas`, `dust`, `drag`, `regrid` and `checkpoint` give outgoing logical
  bytes and packets for successful evolution and its own field I/O.
  Checkpoint metadata bytes are separate. These counters exclude the
  verification reads, rejected remap, diagnostic reduction, collective
  votes and HPX framing. They measure work and payload only.

## Moving peaks across the periodic boundary

The `DustSlipSeam` cases run with the command above. To select only these
cases use `-R AmrDistributed.DustSlipSeam`. This test follows the periodic
density advection example in [Deiterding's AMROC notes](https://rdeiterding.website/pub/AMROC/lecture2.pdf#page=79).
The two interacting fluids have different velocities, so this case uses
flux balance and serial field comparisons instead of an imposed rigid shift.

Both meshes begin at 6³ and allow one 3:1 refinement. The gas starts at
unit density with a single denser cell at (3,3,5), constant pressure and
axial velocity 0.5. The dust starts at density 0.1 with an offset peak
at (1,1,5), a shoulder at (1,1,0) and axial velocity 0.525. A synchronized
step is capped at 0.005 through time 0.26. Gas tags are due every third
step and dust tags every fourth. These schedules exercise separate changes
of ownership as well as steps on which both meshes reconsider refinement.

The two-owner writer saves both fields on either side of the gas remap at
step 21 and the dust remap at step 32, then saves the final state. One and
three owners each run a fresh trajectory and a continuation from the
pending step 21. On continuation the last owner rejects each of these
remaps after projection. The checks compare all resident coefficients,
clocks and layouts before retry and after acceptance with the uninterrupted
writer. They also require the same traffic and candidate size on retry.

The one-owner fresh run checks the two mixed steps ending at 21 and 32
against the unpartitioned DG solver. It expands the old dust onto a uniform
18³ grid, takes one finite-volume step and averages over coarse cells. The
serial `dust::Hydro` source runs separately at each dust resolution. Each
gas mode and dust component is checked against the matching resolution.
These temporary reference grids exist only in the one-owner test.

- `peak` and `gas_peak` show the lower and upper half-box density maxima
  before and after the segment. `balance` compares the dust mass change
  in the lower half with the integrated donor flux at z = 1 minus that
  at z = 0.5. All normal dust velocities must remain positive.
- `collapse` measures kinetic energy lost during dust remaps. On one owner
  `variance` independently sums half the mass of each collapsed child times
  its squared velocity difference from the parent. The `variance` and
  `maxerr` controls are inactive on distributed runs.
- `changes` gives cumulative layout changes. `migrations` counts changes
  that moved same-resolution cells during this segment. `moved` counts
  those cells. Gas precedes dust.
- `failed` gives logical remap bytes and packets for the rejected attempts,
  separate from accepted traffic. On retry runs `extra` is the largest
  replacement field on one owner in bytes. `live` is the largest per-owner
  sum of both accepted fields and the replacement. These are logical
  field sizes. They exclude scratch, geometry, plan storage and I/O buffers.

## DUSTYWAVE amplitude, phase and energy

Select `-R AmrDistributed.DustSlipWave` to run just the acoustic test. It
uses one right-going mode of [Laibe & Price (2011), equations 19–24 and
section 3.5](https://arxiv.org/pdf/1106.1736#page=4). In a unit periodic
cube the equilibrium gas and dust densities, sound speed and drag coefficient
are all one. The ideal gas uses pressure $1/\gamma$. Setting the grain column
to $\sqrt{8/(\pi\gamma)}$ matches the Epstein coefficient to that equilibrium.
Variations of the coefficient multiply a first-order slip and enter at second
order. This is a linear reference for small perturbations of the adiabatic
solver. Its accuracy limits include splitting, backward Euler drag, spatial
discretization and nonlinear effects.

Write the perturbation as $A\,\mathrm{Re}[\hat q\exp(st+ikz)]$, with $A=10^{-4}$
and $k=2\pi$. The reference factors the dispersion polynomial

$$
s^3 + 2s^2 + k^2(s+1) = 0
$$

using its real root in $[-2,-1]$. For the oscillatory root with negative
imaginary part the gas density, gas axial momentum, dust density and dust
axial momentum coefficients are

$$
\left(1,\; is/k,\; 1/(s+1),\; is/[k(s+1)]\right).
$$

The pressure perturbation equals the gas density perturbation. At unit
equilibrium density and zero bulk speed the linear momentum perturbations
are also the velocity perturbations. The simulation initializes gas with
DG quadrature and dust with exact cell means. To recover each complex mode,
fit volume-weighted leaf means to the cell-averaged cosine and negative
sine. Each owner sends seven numbers per mesh to the console for the fit.
The two columns share a two-by-two Gram matrix. This accounts for unequal
cell widths without reconstructing a uniform mesh.

The two-owner writer uses base widths 6 and 12, blocks of width 2 and 4,
and one level of 2:1 refinement. The initial cuts cover the same physical
volumes at both resolutions. The 24 and 48 synchronized steps end at
$t=1/8$. Both meshes independently retag at the midpoint. The files store
the pending state before retagging at the midpoint and at the terminal
step. One owner repeats the fresh run. One and, when enabled, three owners
restart from the midpoint and compare endpoint clocks, layouts and every
resident coefficient bit for bit with the writer.

- `amp_err` is signed relative amplitude error and `phase_err` is the
  wrapped phase difference in radians. `mid` and `final` give the maximum
  relative complex error over all four fields for each resolution.
- `heat` measures the increase in gas internal energy across the source
  update alone. A constant velocity kick on each gas cell makes the
  change in kinetic energy of its mean sufficient for this diagnostic.
  The reference integrates the squared linear slip over volume and time
  on just the segment that ran. `fv` and `remap` account separately for
  dust kinetic energy lost in transport and adaptation.
- `gas`, `dust`, `source`, `grid` and `io` report outgoing logical bytes
  and packets. Checkpoint metadata is separate. The counters exclude
  comparison reads, fit reductions, votes and HPX framing.

### MrCharlie CPU check

For the fresh two-owner run at $t=1/8$, errors relative to the analytic
mode are signed. Phase differences are in radians.

| Field | Amplitude, 6 | Amplitude, 12 | Phase, 6 | Phase, 12 |
| --- | ---: | ---: | ---: | ---: |
| Gas density | −0.3065% | +0.0430% | −0.00900 | −0.00129 |
| Gas axial momentum | −0.2098% | +0.0633% | −0.00618 | +0.00080 |
| Dust density | −1.2850% | +0.3593% | +0.11279 | +0.02985 |
| Dust axial momentum | −1.6217% | −0.8135% | −0.00226 | −0.00236 |

The tests require the worst amplitude, phase and complex errors across
the four fields to decrease at both sampled times. The small phase error
of the dust momentum increased slightly at the endpoint. Integrated drag
heating differed from the linear solution by 4.63% and 1.10%. These
two resolutions check improvement over one eighth of a sound crossing.
They do not establish an asymptotic order of convergence.
