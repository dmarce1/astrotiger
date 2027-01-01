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
  -DCMAKE_CXX_FLAGS_DEBUG="-O1 -g1 -fsanitize=undefined -fno-sanitize-recover=all"
cmake --build "$build" -j1
ctest --test-dir "$build" -j1 --output-on-failure
"$build"/check_surface --gtest_filter=Surface.*
"$build"/stellar_magnetosphere wind prescribed
"$build"/stellar_magnetosphere wind live
"$build"/stellar_magnetosphere dipole live
"$build"/stellar_magnetosphere tilted live
"$build"/stellar_magnetosphere magnetic live
"$build"/stellar_magnetosphere magnetic live_inertia 0.5 12 65 40 8 1
"$build"/stellar_magnetosphere tilted live_inertia 0.1 12 49 12 12 1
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

### Optional electric reaction of the conductor

Use `live_inertia` or set `setup.surfaceInertia = true` on a live
`stellar::Setup`. Prescribed rotation ignores this switch. The original `live`
mode leaves it off. With the switch on, couple the field at the innermost
exterior node to the stellar surface. The node has half weight in the
radial quadrature. Enforcing its electric field after each stage supplies
an extra electromagnetic impulse. Applying only the nodal stress to the
star leaves that impulse unbalanced. For a related scalar wave problem
with boundary storage, see [Umeda, Wakasugi & Yoshikawa,
§3](https://arxiv.org/pdf/2104.00398#page=7). The following ring
calculation is specific to this stationary metric and stellar recovery.

Let $\mathcal B^a,\mathcal D^a$ denote densitized contravariant magnetic
and electric components and $h_a,e_a$ the covectors in the two curls.
At the conductor, the difference $q$ between the enforced electric rate
and Ampère's law adds field torque and power per unit coordinate angle

$$
T=V_e C(q\times B)_\phi,\qquad
P=V_e\mathcal E\cdot q=\Omega T,\qquad V_e=\sqrt{\gamma}/2.
$$

The ideal current drops out of both expressions. Differentiate the
conductor condition, use the discrete Faraday curl for the poloidal
field and sum over longitude. The centered azimuthal difference is
skew and the metric and angular speed are constant around a ring.
The corresponding azimuthal terms therefore vanish in the ring sum.
For radial index spacing one, the remaining contribution per subface
before multiplying by $d\theta\,d\phi$ is

$$
L+\mathcal I_e\dot\Omega
=\tfrac12\left[
  \mathcal B^s_0(h_{\phi0}-h_{\phi1})+\mathcal D^s_0e_{\phi1}
  -\mathcal B^\theta_0\partial_\theta h_{\phi0}\right]
 +\frac{V_e C^2}{\alpha}|B_p|^2\dot\Omega .
$$

Indices 0 and 1 denote the surface and its first exterior neighbor.
Each uses its own lapse and azimuthal length. The polar derivative uses
the same half-turn across a pole as the evolution. Form the products
before summing all fine subfaces of a stellar ring. Call the integrated
coefficients $L_r$ and $I_r$.

Use provisional stellar rates **after** the nodal traction and winding
update. For the last stellar volume $V_s$, differentiating the gamma-two
Valencia recovery at fixed density $D$ and poloidal field gives

$$
\begin{aligned}
I_s &= V_s C_s^2(DW^3+2pW^2+|B_{p,s}|^2)/\alpha_s,\\
H &= \dot K-\Omega\dot J-\alpha_s C_s B_{\hat\phi}\dot F,\quad
F= V_s B_{\hat\phi}/C_s,\\
R &= \dot J-2vW^2 C_s H/\alpha_s .
\end{aligned}
$$

Subtracting a torque $T_r$ and power $\Omega T_r$ leaves $H$ unchanged.
The coupled stage therefore needs a single scalar solve per ring,

$$
\dot\Omega=(R-L_r)/(I_s+I_r),\qquad T_r=L_r+I_r\dot\Omega .
$$

Subtract $T_r$ from the stellar angular momentum rate and $\Omega T_r$
from its Killing energy rate, using the input angular speed. The usual
conservative update and primitive recovery then determine the new speed.
No measured residual enters the update. The field storage is already in
the exterior quadrature. The reaction can be appreciable during startup
and represents the grid’s boundary storage.


In a tracked step, `Budget::surface` includes `Budget::reaction`.
Subtract the latter to recover the integrated nodal traction. Use
`Budget::escaped` for the original outer nodal integral and
`Budget::outgoing` for the characteristic flux. Use only one of these
outer fluxes in a balance. The example labels the corresponding signed
residuals `residual` and `numerical_residual`.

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

### How to interpret the energy balance

[Paschalidis & Shapiro, Appendix B](https://arxiv.org/pdf/1310.3274#page=18)
derive energy conservation from the other continuum force-free equations.
[McKinney, §§2.4–2.5](https://academic.oup.com/mnras/article/367/4/1797/1747717)
discusses the distinction between a redundant energy equation and the
losses from enforcing a drift limit. [Mahlmann & Aloy, §4.1](https://arxiv.org/pdf/2109.13936#page=10)
separate several sources of numerical dissipation. [Carrasco et al.,
§II](https://arxiv.org/pdf/1805.04123#page=3) use summation-by-parts
derivatives with characteristic penalties to handle a rotating conducting
boundary. Their stability estimate allows boundary terms. It does not
guarantee exact conservation of a sampled Killing current.

For a related stellar coupling, [Burnaz, Most & Bransgrove, §II](https://arxiv.org/html/2508.18033v1#S2)
drive an exterior with previously computed crust motions. [Qu &
Bransgrove, §4.3](https://arxiv.org/pdf/2508.12567#page=8) approximate
the exterior reaction by a radiation force. I found no exact precedent for
the complete live torsional feedback and discrete balance used here.

The optional **auditStep** trace keeps this raw residual. It accumulates
four signed changes independently, with positive signs for additions
to the exterior. It uses the ideal volume solver only. The ordinary
steppers do no extra work for this audit.

* **Conductor** measures the electric increment required to enforce the
  stellar velocity instead of using the unconstrained Ampère curl. For an
  electric increment $\delta E$ the linear responses per proper volume
  are $\mathcal E\cdot\delta E$ and $C(\delta E\times B)_\phi$,
  where $\mathcal E=\alpha E+\beta\times B$. At the conductor the ideal
  current has zero work and axial torque. This term measures a change
  in the field stored in the half-weight endpoint.
* **Penalty** uses the same linear responses to the outer incoming
  characteristic penalty in the electric equation. Either boundary
  term can have either sign. As an independent check, evaluate the flux
  $F^*$ with the incoming characteristic set to zero in the magnetic
  trace, $B_\theta^*=-E_\phi$ and $B_\phi^*=E_\theta$. The metric shift
  stays in both fluxes. On the spherical outer boundary the radial
  half weight cancels the factor of two in the penalty, giving
  $\int F^* dt+Q_\mathrm{penalty}=\int F^\mathrm{outer} dt$.
  This changes neither stored fields nor the raw surface measurement.
* **Poles** measures the two polar endpoints of the centered derivative.
  In the polar sum, interior neighbor pairs cancel. Each reflected
  neighbor at a pole couples $k$ and $k+N_\phi/2$ with the same sign.
  The radial summation by parts uses half weights at the endpoints
  and the azimuthal derivative is skew on a periodic ring.
* **Time** follows the quadratic identity of [Ketcheson, §1.1](https://arxiv.org/pdf/1905.09847#page=3).
  For an SSP stage $Y=aU_0+w(X+d)$ before the force-free projection,
  $a=1-w$, the change beyond the blended first variation of either
  quadratic density is
  $w[Q(d)-a Q(U_0-X-d)]$. At the conductor use the electric increment
  implied by its output and the same blend. Post-blend increments at
  the three stages carry the remaining weights $1/6,2/3,1$.
  The electric projections remain in the original signed repair budget.

The example computes `unexplained` by adding the applied reaction to
the raw residual, then subtracting the four independently measured terms.
The added reaction restores the nodal traction convention for this
identity. It never alters either reported residual.
A small unexplained remainder alone cannot validate the surface torque
or the outgoing luminosity.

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

### Original controls without the reaction

The original standalone GCC 15.2 Release and Debug (UBSan) suites both passed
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

### Live reaction compared with the original trajectory

The two builds (GCC 15.2 Release and Debug with UBSan) now pass
36 tests each and six examples each. The 56 balance rows for 14 paired
runs agree at printed precision. Checks cover the minimum three radial
nodes, both trace lengths, all three stages, tracking on and off, a
3:1 polar ratio, prescribed rotation, and voltage patches adjacent to
the two boundaries. The full decomposition uses ideal volume cells.
The measurements below use 12 stellar shells, a 1:1 polar ratio and
the same end times, azimuth counts and initial conditions as above.

**Stellar response at full CFL.** The magnetic case uses 65 × 40 exterior
radial nodes and rings, the tilted case 49 × 12. Positive mean torque
here means spin-down and equals $-\Delta J_\star/t$. The integrated
reaction is already included in the loss from the star.

| Case | Mode | $-\Delta K_\star$ | $-\Delta J_\star$ | Mean torque | Reaction work | Reaction impulse |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Magnetic | Original | 1.72546e-11 | 1.14345e-9 | 2.28689e-9 | 0 | 0 |
| Magnetic | Reaction | 1.95270e-11 | 1.29404e-9 | 2.58807e-9 | 2.27241e-12 | 1.50590e-10 |
| Tilted | Original | 2.18716e-6 | 2.18751e-5 | 2.18751e-4 | 0 | 0 |
| Tilted | Reaction | 2.18088e-6 | 2.18122e-5 | 2.18122e-4 | -6.26043e-9 | -6.26361e-8 |

**Signed exterior balance after enabling the reaction.** Keep the raw
outer nodal flux in $R$. Replace only this flux by the independently
evaluated characteristic flux in $R^*$. For example, on the magnetic
grid this accounting choice alone reduces the original energy residual
from $9.356\times10^{-12}$ to $2.371\times10^{-12}$. The changed
stellar evolution then reduces $R_K^*$ to $9.822\times10^{-14}$.

| Case | $Q$ | Field change | Outgoing | Removed | $R$ | $R^*$ |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Magnetic | $K$ | -8.69605e-12 | 2.69773e-11 | 1.34399e-12 | 7.08339e-12 | 9.82226e-14 |
| Magnetic | $J$ | 1.20908e-9 | 8.22037e-11 | 2.23127e-12 | -4.00783e-11 | -5.17675e-13 |
| Tilted | $K$ | -3.16236e-5 | 3.23713e-5 | 1.41120e-6 | -7.57392e-7 | -2.20074e-8 |
| Tilted | $J$ | 1.13020e-5 | 1.03929e-5 | 9.68716e-8 | -1.01849e-7 | -2.03836e-8 |

**Spatial and temporal checks.** Each entry is $100R_Q^*/T_Q$ with the
signed characteristic residual and the actual surface transfer in that
run. Both modes use the same definition. The fractional CFL rows use
the Release example with the indicated grid and timestep fraction.

| Model | Nodes × rings | CFL fraction | $K$ original | $K$ reaction | $J$ original | $J$ reaction |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| Magnetic | 17 × 10 | 1 | 23.245 | 14.552 | 7.643 | 0.051 |
| Magnetic | 33 × 20 | 1 | 13.686 | 2.478 | 10.903 | -0.031 |
| Magnetic | 65 × 40 | 1 | 13.739 | 0.503 | 13.125 | -0.040 |
| Magnetic | 65 × 40 | 0.5 | 13.541 | 0.329 | 13.147 | -0.020 |
| Magnetic | 65 × 40 | 0.25 | 13.519 | 0.309 | 13.158 | -0.010 |
| Tilted | 49 × 12 | 1 | -1.293 | -1.009 | -0.380 | -0.093 |
| Tilted | 49 × 12 | 0.5 | -6.053 | -5.783 | -0.322 | -0.035 |
| Tilted | 49 × 12 | 0.25 | -6.733 | -6.465 | -0.297 | -0.011 |
| Tilted | 49 × 24 | 1 | 0.445 | 0.858 | -0.486 | -0.077 |
| Tilted | 49 × 24 | 0.5 | -1.807 | -1.403 | -0.444 | -0.035 |
| Tilted | 49 × 24 | 0.25 | -2.186 | -1.784 | -0.426 | -0.016 |
| Tilted | 49 × 48 | 1 | 0.203 | 0.646 | -0.490 | -0.051 |
| Tilted | 49 × 48 | 0.5 | -0.636 | -0.197 | -0.464 | -0.024 |
| Tilted | 49 × 48 | 0.25 | -0.819 | -0.381 | -0.452 | -0.012 |

The magnetic energy trend improves across the grids. The angular
residual changes sign and lacks a monotone spatial trend. For the tilted
field, reducing the timestep alone exposes the polar discretization error.
At 49 × 12 with the reaction, the full-step polar and time contributions
to energy are $-1.470\times10^{-7}$ and $+1.250\times10^{-7}$. Their
partial cancellation makes that result look more accurate. At 24 and 48
rings the reaction even increases the magnitude of the full-step energy
residual. The quarter-step sequence has a smaller residual on each
successive polar grid. These are short startup measurements on a fixed
geometry. They do not demonstrate convergence of the global luminosity.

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
