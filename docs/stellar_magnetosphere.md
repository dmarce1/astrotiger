# A live stellar boundary for GRFFE

The exterior is the existing three-dimensional [GRFFE solver](../FFE.md).
Each stellar control volume evolves angular momentum, energy and toroidal
magnetic flux. A loss at the interface changes the recovered stellar velocity
and hence the electric boundary condition at the next SSPRK stage. In
`prescribed` mode that entire interior update is disabled. The exterior then
sees an external power supply and a measured torque.

This is a **torsional** reduction of ideal Valencia GRMHD. The meridional
velocity is constrained to zero. Mass per cell, stellar shape, poloidal
field and stationary circular metric are fixed. Rings can rotate at
different speeds. Only the axial torque enters the stellar update. A tilted
external field is evolved in 3D, but only its azimuthally integrated stress
and mean normal flux couple to the axisymmetric interior. This cannot
predict precession, mass loss, magnetosonic modes or a tilted equilibrium.

## Prior work

* [Paschalidis & Shapiro, §IV.B](https://arxiv.org/pdf/1310.3274#page=8)
  use a common induction equation with prescribed interior motion.
  [Carrasco et al., Eqs. 12–19](https://arxiv.org/pdf/1805.04123#page=4)
  distinguish prescribed normal field and electric data from freely
  evolving tangential magnetic field. Here a single boundary curl advances
  the common flux. There is no magnetic reset after a step.
* [Liu & Shapiro](https://arxiv.org/abs/astro-ph/0312038) evolve rotation
  and magnetic winding on a fixed relativistic background. [Cerdá-Durán
  et al.](https://academic.oup.com/mnras/article/397/3/1607/1077886) discuss
  the missing magnetic traction at a free stellar surface.
  [Palenzuela](https://arxiv.org/abs/1212.0130) uses a resistive transition
  between matter and a magnetosphere. I found no exact precedent for the
  combination here of a sharp, torque-loaded torsional surface, nonlinear
  Valencia recovery and the existing GRFFE boundary stencil.
* The energy and angular-momentum accounting follows the currents of
  [Clough, Eqs. 7–19](https://arxiv.org/pdf/2104.13420#page=3).
  [Gralla & Jacobson, §7.3](https://arxiv.org/pdf/1401.6159#page=18)
  derive the work relation for steady axisymmetric fields. The local
  conductor identity below does not require a steady exterior.
* For the normal-incidence check compare the impedance calculation in
  [Qu & Bransgrove, Eqs. 24–32](https://arxiv.org/pdf/2508.12567#page=6).
  Their magnetoelastic model motivates a linear test. We omit elasticity.

## Reproduce

This is a standalone C++23 / GTest build. There are no inter-locality
messages or HPX actions. The example leaves all volume sites ideal. On Sagan use an assigned
serial slot with the project guard and both sibling locks. Inside that slot
respect the separate build and test grants. Set `config=Debug` for the
UBSan checks.

```sh
export TMPDIR=/var/tmp
config=Release
build=/var/tmp/stellar-magnetosphere-$config
cmake -S tests/stellar_magnetosphere -B "$build" -DCMAKE_BUILD_TYPE="$config" \
  -DCMAKE_CXX_COMPILER=g++-15 \
  -DCMAKE_CXX_FLAGS_DEBUG="-Og -g1 -fsanitize=undefined -fno-sanitize-recover=undefined"
cmake --build "$build" -j1
ctest --test-dir "$build" -j1 --output-on-failure
"$build"/check_surface --gtest_filter=Surface.*
"$build"/stellar_magnetosphere wind prescribed
"$build"/stellar_magnetosphere wind live
"$build"/stellar_magnetosphere dipole live
"$build"/stellar_magnetosphere tilted live
"$build"/stellar_magnetosphere magnetic live
```

Positional arguments after model and mode are end time, stellar shells,
exterior radial nodes, exterior polar rings, azimuths (even), fraction of
the smaller CFL bound, outer coordinate radius, initial angular frequency,
initial density floor and exterior rings per stellar ring. Defaults for the
flat fixtures are `0.1 12 25 12 12 1 2 0.1 0 1`. Angles are radians.
Both solvers use $G=c=\mu_0=1$ and fields scaled by $1/\sqrt{4\pi}$
relative to Gaussian units. Fluxes are signed outwards per unit coordinate
time. The printed surface and outer transfers are time integrals.

* `wind` is an annulus $0.5<r<1$ with free inner traction and Michel
  exterior $B_r=0.25/r^2$. It tests wave loading without a monopole
  singularity inside the domain. The initial analytic outward torque is
  $8\pi(0.25)^2\Omega/3$. There is no initial toroidal field inside.
* `dipole` and `tilted` have unit radius and magnetic moment 0.05
  at 0 and 45 degrees. The regular Ferraro potential joins the dipole at
  the surface. The synthetic fluid has $\rho=1$ and $p=0.1$.
* `magnetic` uses [the rotating magnetic equilibrium](rotating_grmhd.md)
  with $M_\odot=1$, $p=100\rho^2$, current-law coefficient 0.005 and
  $\Omega=0.01509$. Defaults change to time 0.5 and outer radius 36.
  The surface is bracketed by the first vacuum point. Use its lapse,
  frame dragging, spatial lengths, density, pressure and poloidal field.
  The stellar samples give $A_\phi=(x^2+y^2)a$ for the exterior curl.
  The initial force-free drift is tapered as in the existing dipole solver.
  The electrovacuum electric field of the equilibrium generally fails the
  force-free constraint, so this transition launches a transient.

## Fluxes and evolution

Use the local Eulerian triad of `ffe::gr::Point`, with azimuthal length
$C=\sqrt{\gamma_{\phi\phi}}$, lapse $\alpha$ and physical shift
$\beta=C\beta^\phi$. On the oblate surface the area flux density
is $bC(B_{\hat r}-\mathrm{tilt} B_{\hat\theta})$.
With $v=(C\Omega+\beta)/\alpha$ the imposed Eulerian electric field is
$(v B_{\hat\theta},-v B_{\hat r},0)$. Equivalently, the coordinate
tangential one-form satisfies
$E_\theta=-\Omega\sqrt\gamma B^s,\ E_\phi=0$.
The unrestricted tangential magnetic field supplies the traction.

Each stage computes `ffe::gr::outward` on the same input trace used by
the exterior. Defining $S_{\hat\phi}=(E\times B)_{\hat\phi}$,
the stationary and axial Killing densities are
$K=\alpha U-\beta S_{\hat\phi}$ and $J=C S_{\hat\phi}$.
Here $U$ includes rest energy for the interior. For a poloidal face with
signed magnetic flux $\Phi$, the integrated outward fluxes are

$$
F_J=-\Phi\alpha C B_{\hat\phi},\qquad
F_K=\Omega F_J,\qquad F_{B^\phi}=-\Phi(\Omega-\Omega_0).
$$

Subtracting the constant initial rotation in the winding equation uses
zero discrete magnetic divergence. Interior face fluxes come from two
linearized shear characteristics matched in angular velocity and magnetic
traction with impedance
$C^2\sqrt{DW^3+2pW^2+B_p^2}$, using the derivative of $S_{\hat\phi}$
with respect to $v$ at fixed $D=\rho W$ and $p/\rho^2$. Each face is evaluated once. A single
surface sum enters the star with negative sign and the exterior budget
with positive sign. The stage integration weights are $1/6,1/6,2/3$.
The existing GRFFE scheme advances fields by Maxwell curls. Its energy
and angular momentum are quadratic diagnostics and need not close exactly.

The star stores integrated changes to avoid subtracting two large rest
energies when measuring weak work. In a cell of proper volume $V$,
$\delta U=(\delta K+\beta^\phi\delta J)/(V\alpha)$ and
$\delta S_{\hat\phi}=\delta J/(VC)$. At zero meridional speed
$S_{\hat\phi}=(\rho hW^2+B_p^2)v$ and the toroidal field adds only
$B_{\hat\phi}^2/2$ to $U$. Subtract this contribution before invoking
`grmhd::Point` in the transverse-field triad. Recover
$\Omega=\alpha v/C-\beta^\phi$. The evolution uses gamma 2.
The diagnostic `thermal_excess` integrates $p-(p_0/\rho_0^2)\rho^2$
over proper volume. It measures numerical entropy production in this ideal
model. There is no resistive or return-current heating.

## Optional volume current

For an exterior alone use `Magnetosphere::stepVolume<true>(dt, patches)`.
For either stellar mode use `System::step<true>(dt, patches)`. Construct
[patches](../include/gap_feedback_volume.hpp) against `system.exterior()`
after placing the star at its final address. Take the smaller of the two
`maxStep()` bounds. Test `system.mode()` before interpreting any surface
integral as a stellar loss. Omit the template argument when the budgets
are unnecessary.

The two boundary layers remain owned by the exterior and the conductor.
Each stage first checks the patch binding, advances the stellar surface
using the input fields and computes both exterior curls. At active volume
sites the patch alone advances the fields. This preserves its parallel
electric field. Elsewhere the ideal current and projection still apply.
The patch backend advances physical time only once per step. The returned
`Budget::removed` includes only ideal repairs. Account separately for
the patch's `result.exteriorWork`, which includes voltage synchronization.
The patch does not include a transverse particle angular momentum flux.
The stages update both solvers in place. If a stage fails, discard or
restore the entire star, exterior and patch state together before retry.
The test voltage backend verifies field placement and call count. It
models neither pair creation nor heating.

[Soudais et al., §3](https://arxiv.org/html/2406.14512v1#S3) use kinetic
currents in active domains. [Ketcheson et al., §2](https://arxiv.org/pdf/1301.4006#page=6)
explain conservation when partitioning fluxes in Runge–Kutta methods.
I found no exact precedent for combining these patch and stellar updates.

## Independent checks

Sum magnetic flux, torque and work over fine subfaces using the angular
weights of the exterior solver. Copy the coarse angular velocity to each
subface. Averaging the fields first would discard correlations in the
stress. This is the same conservation principle as the [coarse and fine
flux correction in MHD](https://doi.org/10.1088/0004-637X/745/2/139).
Use a common timestep. The radial face flux is the angular difference of
the sampled potential on every shell using the exterior polar stencil.
The polar flux is its complementary difference, accumulated from the north
pole. The wind has constant flux along each radial column. Maximum magnetic
defect refers to the integrated net outward magnetic flux of one stellar
cell. The normal jump compares the independently evolved exterior trace
with that prescribed by the interior potential on each coarse ring. The
tangential jump checks the conductor relation at every exterior point.
These tests cover static, integer resolution ratios. They do not exercise
dynamic refinement or subcycling.

For $Q=K,J$ the live residual is

$$
R_Q=\Delta Q_\star+\Delta Q_\mathrm{field}
    +\int F_Q^\mathrm{outer}\,dt+Q_\mathrm{removed}.
$$

For prescribed rotation substitute the negative surface integral for
$\Delta Q_\star$. The field integrals use the radial endpoint half weights,
physical volume and frame dragging. The signed changes from force-free
projection and electric limiting include both the energy and Poynting
momentum of each repair with the subsequent SSPRK blend attenuation.
The remaining residual includes discretization and boundary errors.
The general storage budget is a convergence test. At short times the
surface can be a small difference between much larger terms, so compare
signed residuals with both the surface transfer and the total field scale.
No post hoc correction is applied. The optional initial floor preserves
$p/\rho^2$ and the Eulerian velocity. The initial changes to both
conserved quantities are recorded separately before the first budget
snapshot. No atmosphere, floor reset or mass source operates during the
evolution. The two metric Lie derivatives vanish for the stationary,
axisymmetric geometry even with an oblique field.

A small-amplitude Michel wave loads initially untwisted matter. In the
local planar limit the characteristic impedances are $Z_i=B_n^2/v_A$,
$Z_o=B_n^2$, with $v_A=|B_n|/\sqrt{\rho h+B_n^2}$. The initial stellar
velocity $v_0$ splits into equal incident and reflected characteristics
at zero traction. The exterior carries only the outgoing characteristic.
Continuity of traction and velocity gives $v_*=v_0/(1+v_A)$. Consequently
$2v_*/v_0-1$ estimates the reflected **velocity amplitude** relative to the
incident wave. The magnetic amplitude has the opposite sign. In the local
linear model its square is the energy fraction. Evaluate it from the
evolved surface speed at short time, before the inner boundary can return
a signal. Finite curvature and startup transients limit this comparison.

### Resolution of the startup transient

The original comparison required a monotone decrease of both thermal
excess and the sum of absolute relative endpoint residuals on every
doubling. It failed in both builds. From 12 to 24 radial intervals the
sum rose from 0.007588 to 0.01341 and thermal excess rose from
$2.617\times10^{-8}$ to $2.939\times10^{-8}$. Retain these samples.
For the weak wind, $B_n=0.5$, $\rho h=1.2$ and $\Delta r=0.25/n$ on
both sides. The Alfvén disturbance has crossed only 1.59 and 3.19 cells
by $t=0.08$ on those grids. A single endpoint can also coincide with
a zero of a signed residual.

Following the [NASA grid convergence tutorial](https://www.grc.nasa.gov/www/wind/valid/tutorial/spatconv.html),
compare successive refinements at a fixed physical time. For this test
we choose at least six crossed cells by the end and three at the start
of the measurement window, giving $n=48,96,192$. This is a sampling
criterion. Establishing asymptotic order would require further study. For each of $Q=K,J$ use

$$
e_Q=\frac{\sqrt{\int_{0.04}^{0.08} R_Q(t)^2\,dt/0.04}}
                {|\int_0^{0.08} F_Q^\mathrm{surface}\,dt|}.
$$

Use trapezoidal integration at each accepted step. Require each norm
and thermal excess to decrease across these three grids, and the
difference in mean torques to shrink on successive doublings. Retain
the absolute velocity-amplitude tolerance 0.06 at 48 intervals.
The tilted and magnetic dipoles have separate budget tables in the
test output. Keep the shell count fixed and refine the tilted exterior
radially, the axisymmetric equilibrium radially and in latitude.

### Measured checks

The standalone GCC 15.2 Release and Debug (UBSan) suites both passed
31 tests, including the pre-existing force-free cases. The four example
invocations in the standalone CMake file also passed in each build.
All tested stages use the same surface traction. The live checks compare
the star's accumulated changes to the opposite surface transfers with
relative tolerance $10^{-12}$ plus $10^{-24}$ absolute. They also check
the work identity, normal and tangential matching, divergence and
$E\cdot B$. This interface check alone says nothing about the accuracy
of the field storage integral.

The weak wind has $\Omega=0.002$, six polar rings, six azimuths and
$2n$ interior shells. The reported amplitude is the velocity estimate
above at $t=0.08$.

| $n$ | Amplitude | Mean torque | $e_K$ | $e_J$ | Thermal excess |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 12 | 0.359885 | 0.00327391 | 0.022054 | 0.017749 | 2.617e-8 |
| 24 | 0.295821 | 0.00305598 | 0.004070 | 0.004015 | 2.939e-8 |
| 48 | 0.392126 | 0.00294696 | 0.002884 | 0.001861 | 2.486e-8 |
| 96 | 0.399838 | 0.00294365 | 0.001164 | 0.000721 | 1.911e-8 |
| 192 | 0.400988 | 0.00294427 | 0.000606 | 0.000286 | 1.416e-8 |

The planar limit is 0.41320. On the finest grid the estimate changes
from 0.405989 at $t=0.04$ to 0.400988 at $t=0.08$. No isolated incident
pulse was injected. In the independent angular control, the initial
torque error falls from 4.64e-5 through 2.74e-6 to 1.69e-7 at 6, 12
and 24 rings. At fixed spatial resolution the successive differences
in the time-integrated torque fall from 3.59e-8 to 4.49e-9 on halving
the timestep. Doubling the exterior width at fixed spacing leaves this
short-time transfer unchanged to $10^{-13}$.

For the live dipoles, $T_Q$ denotes outward surface transfer through
the end time. The signed residual includes storage, outer flux and
force-free corrections. The tilted case uses $t=0.1$ and 12 azimuths.
The equilibrium uses $t=0.5$ and eight azimuths.

| Model | Radial nodes | Rings | $T_K$ | $R_K$ | $T_J$ | $R_J$ |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Tilted | 13 | 12 | 2.011e-6 | 8.467e-6 | 2.011e-5 | -5.106e-6 |
| Tilted | 25 | 12 | 2.158e-6 | -3.004e-6 | 2.159e-5 | -6.642e-7 |
| Tilted | 49 | 12 | 2.187e-6 | -7.637e-7 | 2.188e-5 | -1.646e-7 |
| Magnetic | 17 | 10 | 1.240e-11 | 1.746e-11 | 8.220e-10 | -3.849e-12 |
| Magnetic | 33 | 20 | 1.539e-11 | 1.739e-11 | 1.020e-9 | 5.516e-11 |
| Magnetic | 65 | 40 | 1.725e-11 | 9.356e-12 | 1.143e-9 | 1.105e-10 |

**The exterior energy budget remains poorly resolved.** The default
magnetic example (25 radial nodes, 12 rings, 12 azimuths) loses
1.4292e-11 of stellar energy and 9.4712e-10 of stellar angular momentum.
The maximum change in angular velocity is 2.399e-9. The field gains
6.298e-12 of energy, 2.663e-11 escapes and 1.178e-15 is removed.
The resulting energy residual is 1.864e-11, larger than the surface
transfer. Even on the finest magnetic grid above, the energy residual
is 54% of the transfer and the angular residual has grown in magnitude
under refinement. The finest tilted energy residual is still 35% in
magnitude. The rings respond to the computed stress, but these short
transients cannot establish converged magnetospheric luminosities.

## Separate evolving-geometry verification

[Paschalidis & Shapiro, §III.C, Eqs. 50–58](https://arxiv.org/pdf/1310.3274#page=5)
derive the Eulerian current on general slices. Given unweighted spatial
curls, $B_i j^i=B\cdot\mathrm{curl}\,B-E\cdot\mathrm{curl}\,E-2K_{ij}E^i B^j$.
The last term cancels the change of the metric in $E\cdot B$. This is a
different input convention from the stationary exterior's curls with
lapse and shift included. Never add this term to the stationary update.

The pointwise geometry adapter converts densitized Maxwell fields into
Eulerian energy, Poynting momentum and Maxwell stress for the FO-CCZ4
source. The GRMHD side includes this stress already. In the homogeneous
magnetic [Bianchi I problem studied by Jacobs](https://thesis.caltech.edu/4107/),
$\sqrt\gamma B^z$ is constant. Start from flat spatial data with isotropic
expansion $K=-\sqrt{12\pi}|B|$. Evolve the FO right-hand side with the
field source, checking the Hamiltonian constraint and
$\Delta(\sqrt\gamma U)=\int\alpha\sqrt\gamma K_{ij}S^{ij}\,dt$
under timestep refinement. In the 8, 16 and 32 step runs the absolute Hamiltonian residual
fell from 6.83e-8 to 8.49e-9 to 1.06e-9, while the energy defect fell
from 7.21e-10 to 8.90e-11 to 1.11e-11. No spatial currents or outgoing waves occur
in this control. The off-diagonal curvature test exercises the current
independently.

The stellar run still assumes a circular stationary spacetime. Coupling
the 3D exterior on a moving mesh to nonaxisymmetric FO fields, evolving
meridional fluid variables, measuring gravitational-wave fluxes at large
radius, and matching the full ADER-DG AMR hierarchy remain separate
steps. The calculations here do not establish a secular spin-down law.
