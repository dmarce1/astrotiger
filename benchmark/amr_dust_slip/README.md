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

## Stiff DUSTYBOX with gas heating

Run `ctest --test-dir "$work/build" -R DustSlipStiff -V` with the private
registration above. This is a spatially uniform test on *different* initial
gas and dust octrees. [Laibe and Price, section 2](https://arxiv.org/pdf/1106.1736#page=2)
use conservation of the barycentric velocity and solve for the relative
motion. Their constant linear drag gives exponential decay. Here gas heating
changes the subsonic Epstein rate in [the solver](../../include/dust_drag.hpp).
We derive the reference for that thermal feedback below.

The unit box has $\rho_g=1$, $\rho_d=1/2$, gas internal energy density
$U_0=3/8$, barycentric velocity $(4,-2,1)/32$ and initial dust minus gas
velocity $w_0=(3,0,-6)/32$. Write $w=f w_0$. With $\rho=\rho_g+\rho_d$,
the available relative kinetic energy density is
$Q=\rho_g\rho_d |w_0|^2/(2\rho)$. Conservation gives $U=U_0+Q(1-f^2)$.
For grain mass column $a\rho_\mathrm{mat}$, define the initial stopping time
of the **relative** motion by

$$
t_0^{-1}=\frac{\rho}{a\rho_\mathrm{mat}}
\sqrt{\frac{8(\gamma-1)U_0}{\pi\rho_g}}.
$$

Then $t_0\,df/dt=-f\sqrt{U/U_0}$. With $b=\sqrt{1+Q/U_0}$ and
$z=\exp(-bt/t_0)$ the solution is

$$
f(t)=\frac{2bz}{b+1+(b-1)z^2}.
$$

The discrete reference freezes the thermal speed at the beginning
of each step and uses backward Euler,
$f_{j+1}=f_j/(1+r\sqrt{1+(Q/U_0)(1-f_j^2)})$, where $r=\Delta t/t_0$.
Every resident cell mean is checked against this recurrence after each
step and remap. The comparison includes all three momentum components
of each phase and the gas total energy. The integrated slip diagnostic
projects the measured velocity difference onto $w_0$ and divides by
$|w_0|^2$. This stays well defined even when the exact slip vanishes.

The two-owner writer saves step 2 before the pending dust coarsening.
Gas coarsens at step 3. Each mesh uses 2³ cells per block and a base
width of 6, with 2:1 refinement on displaced patches. The density threshold
and gas jump indicator remove all initial refinement in this uniform
problem. The schedules continue every two and three steps respectively.
A fresh one-owner run compares the pre-remap and final states. Restarts
on one and optionally three owners compare final layouts, regrid counts,
pending flags, clocks and every gas and dust coefficient bit for bit.

`heat` is the measured gain in gas internal energy across drag alone
on the segment advanced. For restarts this excludes the first two steps.
`drag_err` measures the change in gas total plus dust kinetic energy
across drag. `fv` and `remap` account separately for any dust kinetic
loss in advection and coarsening. These should vanish for a uniform
solution. `dE` adds the losses back before comparing against the
initial thermal, barycentric and relative energy. `dv` is the norm
of the final barycentric velocity error. Each owner contributes one
diagnostic row at the endpoint. The byte and packet counts exclude
that reduction, agreement votes, comparison reads and HPX framing.

### Accuracy and step limits on MrCharlie

Use $t_0=1/64$ for the resolved cases and compare the states at $t=t_0$.
The table gives absolute errors in slip divided by $|w_0|$ and in
heating divided by $Q$ for the two-owner writer.

| Steps per initial stopping time | Slip error | Heat error |
| ---: | ---: | ---: |
| 4 | 0.0424067 | 0.0328271 |
| 8 | 0.0222286 | 0.0167587 |
| 16 | 0.0113933 | 0.00846626 |
| 32 | 0.00576960 | 0.00425488 |

For this setup 16 steps miss a 1% slip target. Even the scalar
implicit solution exceeds the original trial bound $0.18/16=0.01125$.
The test retains this miss as a negative control. It checks for less
than 1% error at 32 steps and for improvement at each halving.

For $r\ge 1$ keep $\Delta t=1/256$, change the grain column and take
four steps. Compare the **first** accepted step to expose transient
errors that can disappear at the final checkpoint.

| $r$ | Numerical slip fraction | Analytic slip fraction | Heat error divided by $Q$ |
| ---: | ---: | ---: | ---: |
| 1 | 0.5 | 0.36584849 | 0.116155 |
| 8 | 0.11111111 | 0.00031187 | 0.0123456 |
| 1024 | 0.00097561 | Below binary64 range | 0.000000951814 |

The implicit source sets no explicit stopping-time ceiling. In a separate
run with $t_0=1/262144$ and a requested endpoint of 1, the first step
was 0.00762256123437, about 1,998 initial stopping times. It matched
the synchronized RK gas bound
$1/[(2p-1)N(3c+\sum_i |v_{g,i}|)]$ for DG order $p=3$,
finest width $N=12$ and sound speed $c$. The dust bound
$1/(2N\sum_i |v_{d,i}|)$ was 0.121212121212. Meeting these transport
conditions alone does not resolve the drag transient.

Across the seven two-owner runs the largest absolute discrepancy in a
checked cell mean from the discrete solution was $1.67\times10^{-16}$
or less. The barycentric error stayed below $3\times10^{-17}$. The
drag energy residual stayed below $4\times10^{-17}$, and the reported
total energy error, FV loss and coarsening loss were zero.

In the 32-step run, 8 gas and 32 dust cells migrated without changing
resolution. The drag exchange counted 192 remote gas-finer and 80
remote dust-finer contributions. The three-owner continuation began
at the pending dust collapse, so only the gas-finer direction remained
remote. It migrated 8 gas and 48 dust cells. The following counts are
outgoing logical bytes and packets for the segment that ran.

| Operation | Two-owner writer | Three-owner continuation |
| --- | ---: | ---: |
| Gas transport | 19,629,120 / 512 | 26,739,464 / 1,380 |
| Dust transport | 177,344 / 64 | 245,760 / 180 |
| Drag | 87,632 / 128 | 201,936 / 302 |
| Regrid | 64,512 / 23 | 103,728 / 65 |
| Checkpoint data | 163,840 / 21 | 147,712 / 21 |

Checkpoint metadata added 352 and 2,112 bytes respectively. The
writer saved both the pending and the terminal states. The continuation
read the pending state and advanced the remaining 30 steps.

## DUSTYWAVE at intermediate and stiff drag

Select `ctest --test-dir "$work/build" -R DustSlipDispersion -V`
in the private build. The equilibrium, amplitude and acoustic branch
are those of the $K=1$ wave above. Dividing the grain column by $K$
sets the linear drag coefficient. With both densities equal to one,
the relative stopping time is $t_s=1/(2K)$.

For $K=4$ and $128$ use [Laibe and Price (2011), equation 24](https://arxiv.org/pdf/1106.1736#page=4)
in the $\exp(st+ikz)$ convention,

$$
s^3+2Ks^2+k^2(s+K)=0,\qquad
\hat q=(1,v,h,hv),\quad v=is/k,\quad h=K/(s+K).
$$

The real root $r$ lies between $-2K$ and $-K$. For large $K$ compute
$\mathrm{Re}(s)=k^2(r+K)/(2r^2)$ to avoid cancellation in $-(r+2K)/2$.
The reference phase speed is $-\mathrm{Im}(s)/k$ and the decay rate is
$-\mathrm{Re}(s)$. The stiff root is checked against the equal-density
mixture sound speed $1/\sqrt{2}$ from
[Laibe and Price (2014), equation 101](https://users.monash.edu.au/~dprice/pubs/dust/LaibePrice-onefluid.pdf#page=8)
and the leading decay rate $k^2/(8K)$ from the cubic.

Fit each phase on its own leaves. Divide the sum of the two complex
axial momentum coefficients by its initial analytic value $Av(1+h)$.
This ratio $q$ measures the linear barycentric velocity mode because the
constant total density cancels. Report $-\arg(q)/(kt)$ and
$-\log|q|/t$ as the effective phase speed and damping. The phase is
unambiguous over the sampled interval. The two rates include all
transport, remap and source errors over the elapsed time. The heat
reference integrates $K(v_g-v_d)^2$ for the analytic linear mode
over just the segment advanced.

The three controls run to $T=1/16$ with base width and step count
$(6,12)$, $(6,24)$ and $(12,24)$. The first pair isolates step size
at fixed width. The last pair isolates mesh spacing at fixed step size.
Initially gas and dust refine different blocks. A dust block near
the density trough makes coarsening observable even for strong drag.
Dust tags above $1+0.85A|h|$ and gas uses a relative jump threshold
$0.72k\gamma A/N$ at base width $N$. Dust retags at
$T/2$ and gas at $2T/3$. The two-owner writer saves the pending dust
remap and the endpoint. The one-owner test compares both checkpoints
against a fresh run, then replays from $T/2$ and checks the final layouts,
clock, pending phase and all coefficients bit for bit. Rates always use
the original time origin, including after restart.

The finest spacing in the larger run is $1/24$. At $K=128$ the
stopping length $c_st_s=1/256$ remains much smaller. [Laibe and Price
(2012)](https://arxiv.org/abs/1111.3090) describe excess damping from
underresolving this length in two-fluid particle calculations. Here
it motivates a separate damping measurement. The present DG and FV
meshes and split implicit source have their own errors.

### MrCharlie CPU measurements

The last column is the largest relative complex error over the four
fields at the endpoint. The rates include both independent remaps.

| $K$ | Base width | Steps | Speed | Damping | Worst field error |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | Exact | | 0.808387 | 1.06942 | |
| 4 | 6 | 12 | 0.829636 | 1.09689 | 6.248% |
| 4 | 6 | 24 | 0.829181 | 1.09567 | 6.172% |
| 4 | 12 | 24 | 0.814672 | 1.09616 | 1.273% |
| 128 | Exact | | 0.707187 | 0.03855 | |
| 128 | 6 | 12 | 0.729272 | 0.81426 | 7.247% |
| 128 | 6 | 24 | 0.729970 | 0.87749 | 7.675% |
| 128 | 12 | 24 | 0.711871 | 0.22863 | 1.345% |

For $K=4$, refining the mesh at fixed step size reduced the absolute
midpoint damping error from 0.04129 to 0.00591, while the endpoint
error increased from 0.02625 to 0.02674. The initial check for monotone
endpoint damping improvement failed. The benchmark reports that comparison
and checks the maximum absolute damping error over both sample times,
the field errors at both times and the endpoint speed error separately.

At $K=128$, halving the step on the smaller mesh increased the
damping rate. Spatial refinement at fixed step reduced the damping
from 22.76 to 5.93 times the physical rate. The finer run still
deposited $5.869\times10^{-11}$ of drag heat versus
$2.404\times10^{-11}$ predicted. The mixture speed is close to
the analytic value, but the stiff dissipation remains unresolved.
These short runs measure finite-interval errors and do not establish
asymptotic convergence.

All six two-owner trajectories matched their one-owner controls.
Restoring the pending checkpoint onto one and three owners reproduced
every final coefficient exactly. At $K=128$ and width 12 the writer
migrated 512 gas cells and 256 dust cells. The three-owner continuation
migrated 1,024 and 704 respectively. Both directions of remote
coarse-fine coupling were active on both distributed runs.

| Operation | Two-owner writer, bytes / packets | Three-owner replay, bytes / packets |
| --- | ---: | ---: |
| Gas transport | 146,992,640 / 384 | 170,519,136 / 552 |
| Dust transport | 1,251,456 / 48 | 1,509,504 / 72 |
| Drag | 797,440 / 96 | 1,141,248 / 120 |
| Regrid | 434,768 / 9 | 835,392 / 26 |
| Checkpoint data | 4,259,840 / 232 | 1,171,456 / 68 |

The replay covers just the second half. As for the $K=1$ wave,
the table excludes verification reads, reductions and HPX framing.
Metadata adds 352 and 2,000 bytes respectively. The fit uses the same
14 scalars per contributing owner with no field gather.

## Separating stiff-wave errors

Run `ctest -R 'AmrDistributed.DustSlipSplit' --output-on-failure`
in the configured build. These six tests use the same $K=128$ mode,
$T=1/16$ and retag times as above. One control holds both initial
meshes fixed, retaining the offset refined patches and remote drag.
The benchmark changes no solver operations.

[Laibe and Price (2011), equation 24](https://arxiv.org/pdf/1106.1736#page=4)
provides the unsplit linear reference. [Krapp et al. (2024)](https://doi.org/10.3847/1538-4365/ad14f9)
couple explicit hydrodynamics and implicit drag and test sound damping.
Here we measure the existing split update. We found no published
equivalent of the following accounting on separately remapped DG and
FV meshes.

For each accepted interval $h$, let $q$ contain the complex density
perturbation and axial momentum of gas followed by those of dust,
all divided by $A$. Exact linear transport $T_h$ mixes the gas pair
with diagonal $\cos(kh)$ and off-diagonal $-i\sin(kh)$. It subtracts
$ikh\,m_d$ from dust density and leaves dust momentum $m_d$ unchanged.
Drag leaves both densities and the momentum sum unchanged. It multiplies
the momentum difference by either $\exp(-2Kh)$ or $1/(1+2Kh)$.
Applying drag after transport gives the exact-source Lie control and
the backward Euler control $M_h=D_hT_h$, respectively. Both start at
the analytic state at the beginning of the segment.

Let $p,g,a,b$ be the fitted vectors before regridding, after regridding,
just before drag and just after drag. Set $g=p$ on ordinary steps.
The identity

$$
 b=M_hp+M_h(g-p)+D_h(a-T_hg)+(b-D_ha)
$$

separates the grid, transport and source contributions. Propagate
each accumulated contribution by $M_h$ before adding its new term.
Propagate the initial fit error the same way. On restart this includes
the error at the pending checkpoint. The backward Euler control plus
these four terms must reproduce all four independently fitted complex
endpoint coefficients within $10^{-12}$ in amplitude units.

Each owner uses the global two-column fit matrix from patch geometry
and only its own field moments. Linearity allows a single extra exchange
at the end, with 32 doubles (256 logical bytes) per non-console owner.
There are no additional per-step messages or field copies.

### Matched MrCharlie controls

Damping rates use the initial analytic momentum sum and full elapsed
time. The unsplit rate is 0.0385531.

| Base width | Steps | Mesh | Lie | Backward Euler | Measured |
| ---: | ---: | --- | ---: | ---: | ---: |
| 12 | 24 | Adaptive | 0.038756 | 0.039282 | 0.228629 |
| 12 | 36 | Adaptive | 0.038669 | 0.039040 | 0.232275 |
| 12 | 36 | Fixed | 0.038669 | 0.039040 | 0.167722 |
| 18 | 36 | Adaptive | 0.038669 | 0.039040 | 0.131485 |

The next table reports signed in-phase amplitude deficits in parts per
million. For each error vector take the negative real part of its
momentum sum divided by the exact endpoint momentum sum. These terms
add linearly before rounding. The splitting column compares Lie to the
unsplit mode. Integration compares backward Euler to Lie. The initial
projection contributes less than 0.005 ppm in each fresh run.

| Width / steps | Mesh | Splitting | Integration | Grid | Transport | Source | Total |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 12 / 24 | Adaptive | 12.7 | 32.9 | 5815.2 | 269.7 | 5680.7 | 11811.2 |
| 12 / 36 | Adaptive | 7.3 | 23.2 | 5813.6 | 324.6 | 5867.7 | 12036.4 |
| 12 / 36 | Fixed | 7.3 | 23.2 | 0 | 315.5 | 7695.0 | 8040.9 |
| 18 / 36 | Adaptive | 7.3 | 23.2 | 2564.3 | -42.0 | 3239.0 | 5791.7 |

The grid column measures the direct jump on remap. Holding the grids
fixed also changes subsequent errors. In particular the source term
grows on the fixed meshes. The source and transport terms include
spatial projection, nonlinear effects and any departure from the ideal
linear maps. Global momentum conservation does not guarantee that the
fitted fundamental is unchanged across drag on different meshes.

Shortening the step at width 12 reduced the two ideal time errors but
increased the measured deficit. Refinement at fixed step reduced both
the grid and source terms. Even at width 18 the finest spacing $1/36$
exceeds $1/256$, the measured damping is 3.41 times the analytic rate
and drag heat is $4.616\times10^{-11}$ versus $2.404\times10^{-11}$.
These controls do not establish a remedy for the remaining dissipation.

The width 18 two-owner writer moved 1,728 gas and 1,944 dust cells
and counted 124,416 gas-finer and 80,352 dust-finer remote overlaps.
The same traffic conventions as above give the following counts,
plus 352 metadata bytes and the separate 256-byte diagnostic row.

| Operation | Logical bytes | Packets |
| --- | ---: | ---: |
| Gas transport | 497,880,768 | 576 |
| Dust transport | 6,219,648 | 72 |
| Drag | 8,996,832 | 144 |
| Regrid | 1,546,616 | 10 |
| Checkpoint data | 14,688,000 | 873 |

All four fresh one-owner endpoints matched the two-owner fields bit
for bit. All three adaptive cases also matched after restarting on one
owner just before the dust remap. The largest reconstruction residual
was $1.58\times10^{-15}$ or less. At width 18 the writer's mass errors
were below $3\times10^{-17}$ and the total momentum error below
$7\times10^{-20}$. After accounting for dust kinetic losses of
$4.56\times10^{-15}$ in transport and $1.48\times10^{-16}$ during
remapping, the absolute energy residual was below $2\times10^{-17}$.

## Conservative dust projection on the stiff wave

Run `ctest -R 'AmrDistributed.DustSlipRemap' --output-on-failure`
with the two-owner launcher configured. These private controls use
$K=128$, width 12, block width 4 and 24 steps to $T=1/16$. All start
on the same offset gas and dust meshes. One holds them fixed. The two
adaptive trajectories retag dust after step 12 and gas after step 16.
They must produce identical ordered leaf boxes and levels. Both use
the native DG gas projection, FV dust restriction, transport and drag.
Only the treatment of newly refined dust parents changes.

[Stone et al. (2020)](https://doi.org/10.3847/1538-4365/ab929b) use
slope-limited linear prolongation for cell-centered quantities.
[Price and Laibe (2020)](https://arxiv.org/abs/2005.06562) reconstruct
velocities at particle pair barycenters to reduce spurious drag.
Here we test just the refinement operation. The drag algorithm
continues to use each mesh’s cell averages.

The native path injects the parent average. The experiment adds
opposite offsets to its two axial halves. For density and axial momentum
independently these are one quarter of the monotonized central slope.
The other two momenta are copied. The child averages reproduce each
conserved parent field. Stencils use the unchanged coarse patch and
require both neighbors in that patch, even for locally adjacent blocks.
Parents at axial patch boundaries retain the constant transfer.
This is specific to a one-level, aligned 2:1 mesh and a wave along $z$.

The benchmark predicts the proposed layout from the same sparse block
marks. A donor sends two doubles per eligible remote parent in one batch
per destination. All owners check the predicted layout, ownership,
injected averages and proposed child values during the joint regrid
vote. The writer deliberately vetoes on the last owner. Every owner
checks its original mesh revisions and compares both fields, clock and
phase with the saved pending state. The retry reuses the staged slopes.
Only the accepted mesh receives the prechecked additions. The ordinary
one-owner run skips this veto. Both adaptive restarts use the same
pending native checkpoint, before either field has regridded.

### Energy accounting

[Schmidt et al. (2014)](https://arxiv.org/abs/1309.3996) account for
the difference between resolved and unresolved kinetic energy when
changing resolution. For a parent of volume $V$ with conserved fields
$(\rho,\mathbf m)$ and child offsets $\pm(r,\mathbf d)$, the predicted
increase in resolved dust kinetic energy is

$$
G=V\frac{\rho\left|\mathbf d-(\mathbf m/\rho)r\right|^2}
              {2(\rho-r)(\rho+r)}.
$$

Each owner compares this variance to the independently measured kinetic
jump after native remap, within $10^{-21}$. The reported energy residual
is $\Delta E+L_\mathrm{FV}+L_\mathrm{collapse}-G$, with both losses
checked separately. The pressureless dust model has no unresolved
energy reservoir to fund $G$. This diagnostic cannot establish a
total-energy-conserving correction for production.

### MrCharlie results

| Geometry and dust transfer | Damping | Phase speed | Worst field error | Drag heat |
| --- | ---: | ---: | ---: | ---: |
| Analytic | 0.038553 | 0.707187 | | $2.404\times10^{-11}$ |
| Fixed initial meshes | 0.164258 | 0.709048 | 1.2305% | $5.445\times10^{-11}$ |
| Adaptive, constant | 0.228629 | 0.711871 | 1.3455% | $5.869\times10^{-11}$ |
| Adaptive, limited linear | 0.201830 | 0.711279 | 1.1290% | $6.047\times10^{-11}$ |

Relative to the native adaptive transfer, linear reconstruction reduced
the excess damping by 14.1% and the worst complex field error by 16.1%.
The grid contribution to the in-phase deficit fell from 5,815 to
2,507 ppm. The source contribution rose from 5,681 to 7,324 ppm.
The measured kinetic increase matched the predicted $7.9663\times10^{-12}$,
about 33% of the analytic drag heat. Drag heat rose by 3.0% and damping
remained 5.24 times the analytic rate. These results support keeping the
experiment private. They do not show that the increased wave amplitude
would survive energy compensation.

Both adaptive writers moved 512 gas and 256 dust cells. Remote overlaps
included 22,528 gas-finer and 8,960 dust-finer cells. The native regrids
cost 434,768 logical bytes in nine packets in each run. To keep the
experiment outside the solver, the test repeated the block-mark exchange
(144 bytes, two packets) and sent 84 of 512 slope pairs remotely
(1,344 bytes, one packet). These counts exclude the deliberate failed
attempt, checkpoint comparisons and HPX framing. A separate seven-double
row per non-console owner reports the projection statistics. The static
control had zero remap traffic and 12,288 remote overlaps each way.

All three one-owner trajectories reproduced the two-owner endpoint
layouts, pending state, time and coefficients bit for bit. Both transfers
also reproduced their corresponding endpoints on one owner after reading
the same two-owner checkpoint. The projected writer and projected
restart rejected a candidate before retrying. The projected writer's
absolute mass errors were below $3\times10^{-17}$, momentum error below
$2\times10^{-19}$ and variance-adjusted energy residual below
$10^{-17}$.

## Single-grain drag over a gas cell

The constant dust remap above needs no energy credit. Can we keep that
remap and reduce the damping caused by comparing velocities at different
resolutions? [Price and Laibe (2020)](https://arxiv.org/abs/2005.06562)
reconstruct both velocities at a pair barycentre in SPH.
[Stoyanovskaya et al. (2018), §5.2](https://arxiv.org/pdf/1811.06506#page=7)
use cell averages in an implicit, locally momentum-conserving drag solve.
[Laibe and Price (2012), §2.4.2](https://arxiv.org/pdf/1111.3090#page=6)
discuss using the gas smoothing length to evaluate drag. We test the
analogous choice of a gas cell as the interaction volume on AMR.
When dust is finer, all its leaves in that cell get the same velocity
increment. This preserves their mass-weighted velocity variance. Gas
and dust still use their native remaps, with constant dust injection.

For gas and dust masses per gas cell volume $g,d$, let $\mathbf w$ be the
dust mass-mean velocity minus the gas cell velocity. Freeze the
Epstein coefficient times $\sqrt{P/\rho_g}$ at
$\kappa$. Backward Euler leaves the fraction
$\beta=1/[1+\Delta t\,\kappa(g+d)]$ of the mean slip. Gas gains
$d(1-\beta)\mathbf w/(g+d)$ in velocity and dust loses
$g(1-\beta)\mathbf w/(g+d)$. The impulses cancel. Gas receives heat per
unit volume

$$
Q = \frac{g d}{2(g+d)}(1-\beta^2)|\mathbf w|^2.
$$

This is the kinetic energy lost by the two means. Internal shear can
represent real relative motion. The method leaves that component
undamped and can therefore miss physical heating. The heat comparison
below applies to the tested waves only.

Pass `dust::DragSampling::gasVolume` as the last argument of
`AdaptiveRun::advance` on each interval, including after a restart.
This private choice requires one grain size. Equal or finer gas cells
and the default leaf sampling keep the existing solve. The transfer
uses the same staged owner buffers. The choice shares the existing
clock agreement, so inconsistent owners reject the step before transport.

The three `AmrDistributed.DustSlipMean` tests in `cmake/amr_dust_drag.cmake`
use the two-owner writer as a fixture for the one-owner replay and
the two-to-one pending-regrid restart. They also check shear with zero
and finite drift, both refinement directions, a multigrain rejection, mismatched
owner choices and a late owner veto followed by retry.

### Adaptive DUSTYWAVE on two Sagan owners

For $K=128$, $\Delta t=1/(16N_\mathrm{steps})$ and $t=1/16$, the
analytic damping is 0.03855314, the phase speed is 0.70718668 and
the heat is $2.40377\times10^{-11}$. All rows have one gas and one dust
regrid. Each pair uses identical initial data, mesh changes and clocks.

| Width | Steps | Sampling | Damping | Phase speed | Worst field error | Drag heat |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 6 | 12 | Leaf | 0.814262 | 0.729272 | 7.247% | 1.49413e-10 |
| 6 | 12 | Gas volume | 0.763534 | 0.726613 | 6.955% | 1.36718e-10 |
| 12 | 24 | Leaf | 0.228629 | 0.711871 | 1.345% | 5.86901e-11 |
| 12 | 24 | Gas volume | 0.216730 | 0.711307 | 1.318% | 5.53021e-11 |

Excess damping fell 6.54% and 6.26%, respectively. At width 12 the
damping is still 5.62 times the analytic rate. Dust coarsening
dissipated more resolved kinetic energy (4.45e-13 versus 4.47e-16).
This loss is tracked separately from drag heat. The test rejects any
increase of combined kinetic energy during drag and compares both
individual and cumulative heat against leaf sampling at every step.
The one-owner runs and pending restarts reproduce both endpoint
meshes and coefficients exactly.

At width 12 both two-owner runs moved 512 gas and 256 dust cells and
handled 22,528 remote gas-finer and 8,960 remote dust-finer overlaps.
The drag exchange cost 797,440 logical bytes in 96 packets either way.
The test appends two doubles per step to the existing budget row
(384 bytes per non-console owner for the full run). This diagnostic
cost is separate from solver traffic.

A preliminary variant averaged over the coarser cell in **both**
directions. It achieved 0.135277 damping at width 12, but accumulated
up to 8.04e-13 extra drag heat relative to the baseline when measuring
from the midpoint. We rejected that variant.

## Two grain sizes on independent meshes

[Benítez-Llambay, Krapp and Pessah (2019)](https://arxiv.org/abs/1811.07925)
test momentum exchange between several fluids against damped acoustic
modes. [Stoyanovskaya et al. (2021)](https://arxiv.org/abs/2104.02356)
use cell-based implicit drag for several dust fractions in SPH. Here we
test a separate question. How much damping comes from relaxing velocity
differences **within each bin** below the resolution of the gas?

Use the build and HPX launcher above. The private CTest fixture runs
the two-owner writer before the replay, restart and order checks.

```sh
ctest --test-dir "$work/build" --no-tests=error --output-on-failure \
  -R '^AmrDistributed\.DustSlipBins'
```

| `OCTOII_SLIP` | `OCTOII_TEST_SITES` | Check |
| --- | ---: | --- |
| BinsWrite | 2 | Write leaf and mean checkpoints, veto and retry dust migration |
| BinsOne | 1 | Repeat both runs from time zero and compare both checkpoints bitwise |
| BinsResume | 1 | Restore directly into reversed slots, reject a changed radius and finish after the pending regrid |
| BinsOrder | 2 | Trace the first step, evolve reversed inputs in physical order and compare every coefficient at both checkpoints |
| BinsRaw | 2 | Keep the reversed caller slots through production drag and compare bitwise after undoing the permutation at steps 12 and 24 |

The writer saves `bins_{leaf,mean}_{pending,end}.h5` in that directory.
At equilibrium, gas density, total dust density and sound speed are
unity. The two dust fractions $f_j$ are 3/8 and 5/8, with linearized Epstein rates
$K_j=64$ and $256$. For initial gas density amplitude $10^{-4}$ and
$k=2\pi$, use the right-moving acoustic solution

$$
s^2\left(1+\sum_j f_j r_j\right)+k^2=0,\qquad
r_j=\frac{K_j}{s+K_j},\qquad v_g=\frac{i s}{k}.
$$

For unit gas density perturbation the gas momentum amplitude is $v_g$.
The dust amplitudes are $f_j r_j$ in density and $f_j r_j v_g$ in
momentum. Fit the six complex fields to their cell-averaged Fourier
basis. Infer damping and speed from the total momentum mode. Integrate
$\frac{1}{2}10^{-8}\exp(2\Re(s)t)\sum_j f_j K_j|v_g(1-r_j)|^2$
over the measured interval for the leading-order heat reference.

Start with displaced refined blocks on two $12^3$ base meshes with
$4^3$ cells per block. Advance 24 equal steps through $t=1/16$.
Regrid dust after step 12 and gas after step 16. The first checkpoint
precedes the dust regrid. The endpoint leaves the next dust regrid
pending. Both methods use the same transport, time steps and layouts.

### Private per-bin mean control

For a whole 2:1 group with one coarse gas cell and eight finer dust
cells, the native solve freezes the same gas state for all eight
members of a bin. Their velocity differences decay by a common factor.
For each bin, sum its native momentum change, divide by its mass and
add that velocity increment to all eight pre-drag velocities. This
retains the native impulse and preserves the pre-drag dispersion.
Subtract the measured difference between the two dust kinetic energies
from the gas heat and update the entropy tracer. Reject any overdraw
beyond roundoff. Equal resolution and finer gas keep the native solve.

The correction runs after the native step commits. A failed correction
ends the experiment. The veto tests native remap rollback only. The
control requires positive densities, two bins and whole groups. It
can suppress physical heat from unresolved slip and uses additional
storage and communication. The solver's single-grain restriction on
`DragSampling::gasVolume` is unchanged.

### MrCharlie two-owner results

| Sampling | Damping | Phase speed | Largest relative field error | Drag heat |
| --- | ---: | ---: | ---: | ---: |
| Linear reference | 0.0409145 | 0.707309 | — | 2.55063e-11 |
| Native leaf | 0.252657 | 0.711511 | 1.447% | 6.08016e-11 |
| Per-bin mean | 0.240982 | 0.710959 | 1.387% | 5.74771e-11 |

The mean control reduced excess damping by 5.51% and cumulative drag
heat by 5.47%. It still damped the wave about 5.89 times as fast as
the linear reference. Every drag step reduced combined gas and dust
kinetic energy and produced positive heat. The largest absolute
stepwise imbalance between those two changes was $2.51\times10^{-18}$.

The cost appears in coarsening and communication. The kinetic loss
when dust cells collapsed rose from $4.14\times10^{-15}$ to
$4.45\times10^{-13}$. The FV transport loss fell from
$6.75\times10^{-15}$ to $6.55\times10^{-15}$. With those losses
accounted for separately, the magnitude of the total energy residual
was below $3.1\times10^{-17}$ and the momentum drift was below
$5.2\times10^{-20}$. Both grain masses and the gas mass passed the
$10^{-12}$ relative check.

Both runs moved 512 gas and 256 dust cells, with 24,576 remote
gas-finer and 8,960 remote dust-finer interactions. Native drag used
1,485,568 logical bytes in 96 packets and the two accepted regrids
used 463,704 bytes in 9 packets. The control sent an additional
8,960 bytes in 16 packets, one double per remote coarse gas cell
per step grouped by peer. The largest owner retained 192,000 bytes
of active pre-drag momenta and thermal values. This storage figure
excludes vector slack, the overlap plan and exchange buffers. Traffic
counts cover nonempty peer payloads and exclude HPX framing,
collectives, diagnostics, rejected work and checkpoint I/O.

The one-owner run reproduced the two-owner fields and clock bitwise
at both checkpoints. Restarting the pending two-owner checkpoint on
one owner with the requested grains reversed also reproduced the
endpoint after matching physical slots. A changed radius was rejected. A veto on the last owner during dust
migration left the pending state unchanged and the retry succeeded.
Over the second half, drag heat fell from 3.34277e-11 to 3.24325e-11.
The diagnostic sums depend on grouping by owner, so bitwise comparisons
apply to the evolved fields and clocks.

### Grain-order sensitivity

[Springel et al. (2021), pp. 41–42](https://arxiv.org/pdf/2010.03567#page=41)
discuss the importance of summation order when reproducing distributed
simulations. The [production drag kernel](../../docs/DUST.md#simultaneous-drag-across-sizes)
now fixes the order of reductions without moving conserved records.
The two-owner `BinsRaw` run keeps both the grain definitions and the
populations in reverse order. It compares each output with its original
physical counterpart in the writer's checkpoints. This includes the
gas modes, dust densities and momenta, clocks, mesh geometry and owner
assignments. It retains the $10^{-12}$ absolute check as well as
requiring bitwise equality.

`BinsOrder` also traces the first step with and without a benchmark
swap. Its full run uses the original decreasing-radius swap as a
control. The printed `canonical` flag identifies this swap. For
`BinsResume` the caller keeps the reversed table. The reader moves
each population into its requested slot before any regrid or step.
The test compares both the pending and final states with the writer's
checkpoints after undoing only the output permutation. It also checks
that a changed radius leaves the live state intact.

In the two-owner MrCharlie run, reversing the caller slots without
a benchmark swap gave zero differences after the first native drag
update and after the per-bin correction. Both runs matched the
forward fields bitwise at steps 12 and 24. The checks below retain
the error measurements from the earlier input-ordered solver.

#### Historical results before fixing production drag

On two MrCharlie owners the unsorted inputs agreed bitwise at
initialization and after the first gas and dust transport. The first
difference appeared after the native drag update. Gas cell averages
differed by at most $3.38813\times10^{-21}$, higher modes by
$3.15544\times10^{-30}$ and dust momenta by $7.88861\times10^{-31}$.
Dust densities agreed. The per-bin correction left those four maxima
unchanged on that step.

The native solve accumulated weighted velocities and dissipation
in input order. A separate control started from bitwise identical
native outputs and reversed only the order of the two bin contributions
to each leaf's energy debit. All four field differences were zero
after this control. That isolates the first difference to native drag.
The experiment does not identify which later steps amplify it.

With decreasing radius order, the reversed inputs reproduced the
forward clock, meshes and every coefficient bitwise at steps 12 and 24
for both sampling rules. The one-owner replay and two-to-one restart
also passed. The printed `reverse` flag on the wave fit describes
internal storage. The permutation rows report whether the reversed
caller table was mapped into that storage. The benchmark swap preserved the
forward damping, heat and conservation results above.

Only the first-step diagnostic keeps two runs alive side by side.
To compare inputs to drag without communicating from the observer,
it saves one local transported state until the other observer returns.
The maximum snapshot payload was 958,464 bytes per owner, separate
from the solver and the mean control's storage above.

#### Historical unsorted control

The same two-owner wave with the radii and populations reversed
passed the fit, conservation and work checks for both methods. But
after undoing the permutation, **both failed** the $10^{-12}$ absolute
endpoint coefficient check. The maxima below compare each method
with its own forward checkpoint.

| Sampling | Gas means | Higher gas modes | Dust density | Dust momentum |
| --- | ---: | ---: | ---: | ---: |
| Native leaf | 2.39e-9 | 1.78e-8 | 3.84e-10 | 7.92e-10 |
| Per-bin mean | 8.53e-8 | 1.06e-7 | 2.10e-9 | 1.66e-8 |

Reversed damping was 0.25265699 and 0.24098171, respectively. The
reduction in damping persists. The mean control had the larger
endpoint differences in this experiment.
