# Force-free electrodynamics

For **three-dimensional oblique dipoles on a fixed rotating-star metric**,
see [the GR and oblique runner](#three-dimensional-fixed-backgrounds-and-oblique-dipoles).

The `ffe_pulsar` executable evolves an axisymmetric, flat-spacetime magnetosphere
from a static field through the spin-up of a perfectly conducting sphere. Choose
a radial monopole to check wave propagation, power and torque against an exact
solution, or a centered aligned dipole to follow the transient opening of field
lines. All three components of both fields evolve. The stellar rotation is
prescribed. There is no spin feedback, plasma inertia, pair creation, emission,
obliquity, AMR, or metric evolution in `ffe_pulsar`.

## Running

Use the usual OctoII CMake configuration with testing enabled. On Sagan keep
the build and compiler temporaries in /var/tmp. Set `b` to an existing build directory.
These commands use serial builds and tests.

~~~sh
export TMPDIR=/var/tmp
cmake --build "$b" --parallel 1 --target ffe_tests ffe_pulsar
ctest --test-dir "$b" -j1 -R '^(ForceFree|FfePulsar)[.]' --output-on-failure
"$b/ffe_pulsar" monopole > wind.csv
"$b/ffe_pulsar" dipole 129 32 5 6 0.25 1 1 1 > dipole.csv
"$b/ffe_pulsar" dipole 129 32 5 6 0.25 1 1 1 --fields > fields.csv
~~~

~~~text
ffe_pulsar [monopole|dipole [Nr Ntheta Rout end_time Omega ramp_time Rstar Bpole]] [--fields]
~~~

Defaults are the monopole and the eight numbers in the example. Use at least
three radial nodes including both boundaries and four polar cell centers.
Use positive radii with $R_{\rm out}>R_*$, positive end and ramp times, nonzero
signed polar field and $|\Omega|R_*<1$. The sphere rotates about the positive
$z$ axis for positive $\Omega$. The instantaneous angular frequency is
$\omega(t)=\Omega x^3(10-15x+6x^2)$ with $x$ clamped to $[0,1]$ after dividing
time by the ramp time. The final light cylinder has cylindrical radius
$1/|\Omega|$ for nonzero spin.

The default CSV has 21 evenly spaced samples, including the initial state.
The `--fields` option writes the final state instead, one row per node in
radial-major order with colatitude in radians. Components are physical
orthonormal $(r,\theta,\phi)$ components. The public interface is in
[ffe_magnetosphere.hpp](../include/ffe_magnetosphere.hpp). A single step with accounting looks like this.

~~~cpp
ffe::Magnetosphere grid({ffe::Topology::monopole, 1, 1, 0.25, 1}, 5, 129, 32);
auto const budget = grid.step<true>(grid.maxStep());
auto const outer = grid.flux(128);
auto const diagnostics = grid.diagnostics();
~~~

Use `step(dt)` to omit flux and correction accounting. The independent
[periodicStep](../include/ffe.hpp) advances a Cartesian periodic line using the same
closure and stage repairs. Supply admissible data with uniform $B_x$, equal
disjoint state and work spans and $0<\Delta t\leq\Delta x/2$.

## Equations and numerical method

As in [GRMHD](../include/grmhd.hpp), $G=c=1$ and the fields are Gaussian fields
divided by $\sqrt{4\pi}$. Energy density is $(E^2+B^2)/2$ and Poynting flux
is $\mathbf E\times\mathbf B$. With $\rho_e=\nabla\cdot\mathbf E$ the equations are

$$
\partial_t\mathbf B=-\nabla\times\mathbf E,\qquad
\partial_t\mathbf E=\nabla\times\mathbf B-\mathbf J,\qquad
\mathbf J=\frac{\rho_e\mathbf E\times\mathbf B+
(\mathbf B\cdot\nabla\times\mathbf B-\mathbf E\cdot\nabla\times\mathbf E)\mathbf B}{B^2}.
$$

The drift term cancels the electric force. The parallel term preserves
$\mathbf E\cdot\mathbf B=0$ in the continuum. Charge is recomputed from the
electric field, so corrections also change the inferred charge. There is no
separately evolved charge variable.

[Spitkovsky (2006)](https://arxiv.org/abs/astro-ph/0603147) evolved pulsar
magnetospheres with staggered fields and a current-sheet prescription.
[Parfrey, Beloborodov & Hui (2012), §§3.7–3.8](https://arxiv.org/pdf/1110.6669#page=8)
used collocated fields, full current, projection, a conducting boundary and
a static vacuum field split. We use the latter physical prescription with
second-order centered finite differences, first-order one-sided radial
endpoint rows, polar reflection and SSPRK(3,3). One work grid and a single
polar row suffice. The time step is bounded by
$0.4/(1/\Delta r+1/(R_*\Delta\theta))$.

The evolved magnetic variable is $\delta\mathbf B=\mathbf B-\mathbf B_0$.
Both backgrounds have zero curl and divergence in the shell. The monopole
has $B_{0r}=B_p(R_*/r)^2$. For the dipole the two poloidal components are
$B_p(R_*/r)^3(\cos\theta,\sin\theta/2)$. Only $\delta\mathbf B$ is differenced.
For example,

$$
\partial_t(r^2\sin\theta\,\delta B_r)=-D_\theta(r\sin\theta\,E_\phi),
\qquad
\partial_t(r\sin\theta\,\delta B_\theta)=D_r(r\sin\theta\,E_\phi).
$$

The two differences commute including boundary rows, so the compatible
divergence of the perturbation stays at roundoff. `max_divB` measures the
maximum absolute value of this discrete divergence plus the exact zero
divergence of the seed. Differencing exported total fields directly adds the
truncation error of the analytic seed.

At every stage $E_\phi=0$ and $E_\theta=-\omega R_*\sin\theta\, B_r$ on the
surface. The first condition freezes the normal flux. Tangential magnetic
fields evolve freely. We use $E_r=\omega R_*\sin\theta\,B_\theta$, the
ideal conducting continuation even at a point tangent to the surface. At the
outer edge we penalize incoming transverse **vacuum** characteristics
$(E_\theta-\delta B_\phi,E_\phi+\delta B_\theta)$ in the electric update
with coefficient $-2/\Delta r$. This preserves the magnetic curl update.
Oblique and Alfvén disturbances can reflect. Vary the domain size before
interpreting a late-time solution.

## Current sheets and energy accounting

In each stage, first remove the projection of $\mathbf E$ onto $\mathbf B$.
Then rescale $\mathbf E_\perp$ if $E_\perp^2>(1-10^{-10}) B^2$. At $B^2=0$
the closure is singular. Use zero current there, zero the electric field on
repair and count the null. These nodes violate strict magnetic dominance.
Rescaling can occur anywhere the limit is exceeded. Its occurrence alone
does not identify a physical sheet.

The CSV reports maximum $|\mathbf E\cdot\mathbf B|/B^2$, maximum $E^2/B^2$
(both excluding nulls), minimum $B^2-E^2$ and the current number of null nodes.
**caps** and **null_stages** count cumulative stage interventions. The three
cumulative electric energy losses are

* **parallel_loss** from $(\mathbf E\cdot\mathbf B)^2/(2B^2)$,
* **dominance_loss** from $\max(0,E_\perp^2-(1-10^{-10}) B^2)/2$,
* **null_loss** from $E^2/2$ at a magnetic null.

They use cell volumes with trapezoidal radial endpoints, midpoint polar
angles and post-blend SSPRK weights $(1/6,2/3,1)$. These weights propagate
a correction through the remaining convex blends. Boundary powers use the
usual derivative weights $(1/6,1/6,2/3)$. Both **power** and **torque** are
positive for outward transport of energy and positive axial angular momentum,
respectively. The latter integrates
$-r\sin\theta(B_r B_\phi + E_r E_\phi)$ over a sphere. The star loses angular
momentum at the negative of this rate.

**residual** is the current shell energy minus its initial value, minus
**injected** at the star, plus **escaped** at the outer surface and all three
losses. The residual includes discretization, the boundary treatment and
time integration. This budget does not treat the algebraic corrections as
a physical resistivity or partition them into particle heat or radiation.
[Mahlmann et al.](https://arxiv.org/abs/2007.06599) discuss numerical versus
physical dissipation. The centered method can ring at discontinuities.
[Pfeiffer & MacFadyen](https://arxiv.org/abs/1307.7782) show why the
unaugmented equations lack strong hyperbolicity away from the constraints.
Control of the discrete constraints here does not establish general
long-time stability or a converged reconnection rate.

## Analytic checks

The [tests](../tests/test_ffe.cpp) propagate a fast wave and a nonlinear charged
Alfvén wave on a periodic line. In the latter, for $a=0.6$, $b=0.8$ and
$f=0.2\sin(2\pi(x-at))$, the fields are
$\mathbf E=(-bf,af,0)$ and $\mathbf B=(a,b,f)$. The exact current is
$\rho_e(a,b,0)$ with $\rho_e=-b\partial_x f$. This is a rotated traveling
solution of the type in
[Gralla & Zimmerman (2016), Eqs. 19–21](https://arxiv.org/pdf/1603.09693#page=4).
A reversing sheet separately exercises dominance loss. An aligned dipole
checks the static vacuum split, surface conditions, outgoing transient and
nontrivial evolution of the poloidal field.

The time-dependent Michel solution in
[Gralla & Jacobson (2014), §§5.1–5.2](https://arxiv.org/pdf/1401.6159#page=10)
gives a quantitative rotating-conductor test. For $q=B_pR_*^2$ and retarded
time $u=t-(r-R_*)$,

$$
B_r=q/r^2,\qquad E_\theta=B_\phi=-q\,\omega(u)\sin\theta/r,\qquad
L=\frac{8\pi}{3}q^2\omega(u)^2,\qquad
\dot J_{\rm out}=\frac{8\pi}{3}q^2\omega(u).
$$

The field is initially static. Only the surface rotates. The analytic answer
is used for comparison, never as an exterior source. The monopole is an
exterior test with nonzero net flux, with no magnetic source in the domain.
The driver writes **michel_outer** only for this case.

For a *dipole*, the [Spitkovsky (2006), Eq. 3](https://arxiv.org/pdf/astro-ph/0603147#page=3)
spin-down fit converts to approximately
$4\pi\mu^2\Omega^4(1+\sin^2\chi)$ with $\mu=B_pR_*^3/2$ in the code's units.
The default dipole run covers a fraction of a rotation. No settled dipolar
luminosity or obliquity dependence is established by these checks.

## Measured checks

On Sagan with GCC 15.2, C++23, native CPU instructions, fast math disabled
and FP contraction off, all ten focused CTests passed in Debug
(`-O0` with undefined-behavior and float-cast-overflow sanitizers) and
Release (`-O3` with `NDEBUG`). The two builds produced identical numerical
summaries and CSVs for the 65 by 24 monopole and dipole smoke runs and a
33 by 16 dipole field dump. This validation covers the two FFE targets.

| Error | 32 | 64 | 128 |
| --- | ---: | ---: | ---: |
| Fast wave RMS | 0.00322288 | 0.000807024 | 0.000201837 |
| Charged Alfvén RMS | 0.00193410 | 0.000484236 | 0.000121103 |
| Spin-up wind mean absolute | 0.00315648 | 0.000787357 | 0.000191569 |

The wave columns count periodic points. RMS is the square root of the
mean sum of squared component errors at $t=0.4$. For the wind the columns
count radial intervals on $[1,3]$ with 12 polar centers. The errors are
averages over radial nodes and the two fields $rE_\theta,rB_\phi$ at
$\theta=3\pi/8$, $t=1.5$. All three sequences show second-order convergence.

The separate Michel energy test uses 24 polar centers, $R_*=1.25$,
$R_{\rm out}=3.25$, $B_p=-0.6$, $\Omega=-0.4$, unit ramp time and $t=4$.
The light cylinder is at 2.5. Exact luminosity is 1.17809724510 and exact
outward axial torque is −2.94524311274.

| Radial nodes | Step / grid limit | Outer power | Outer torque | Projection loss | Energy residual |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 81 | 1 | 1.17827422503 | −2.94555230241 | 2.65559e−9 | −3.27051e−4 |
| 81 | 0.5 | 1.17826883442 | −2.94554338180 | 1.32831e−9 | −3.25528e−4 |
| 161 | 1 | 1.17806499411 | −2.94520364010 | 1.78557e−10 | −8.01532e−5 |

The original absolute $10^{-9}$ loss target **failed at 81 nodes**. Halving
only the time step roughly halves the accumulated correction while barely
changing the energy residual. Refining the radial grid and time step together reduces projection loss
by a factor of 14.9 and the absolute residual by a factor of 4.08 relative
to the original run. The test enforces the absolute target at 161 nodes,
decreasing loss under both refinements, and power, torque, balance and
constraint limits on all three runs. There were no caps or null repairs
in these Michel tests. The target is a numerical accuracy check for this
specific field normalization, grid and interval.

The default aligned dipole transient at $t=6$ had 12,696
dominance interventions, cumulative dominance loss 0.001331 and maximum
absolute discrete magnetic divergence $2.06\times 10^{-15}$ or less. These
are diagnostics of the numerical sheet treatment. No physical sheet
dissipation rate has been measured.

## Three-dimensional fixed backgrounds and oblique dipoles

Use `ffe_oblique` for time-dependent aligned, inclined or orthogonal fields
on a stationary rotating-star metric or on a unit sphere in flat space. The
field equations are three-dimensional, including azimuthal derivatives.
The star and metric remain fixed. There is no electromagnetic feedback on
the spin, equilibrium or spacetime. The original `ffe_pulsar` path retains
its axisymmetric flat-space spin-up and monopole checks.

~~~sh
export TMPDIR=/var/tmp
cmake --build "$b" --parallel 1 --target ffe_oblique ffe_gr_tests
ctest --test-dir "$b" -j1 -R '^(GrFfe|FfeOblique)[.]' --output-on-failure
"$b/ffe_oblique" gr 45 > inclined.csv
"$b/ffe_oblique" gr 90 33 12 16 80 30 0.01509 1 --fields > orthogonal.csv
"$b/ffe_oblique" flat 0 > aligned.csv
~~~

~~~text
ffe_oblique [gr|flat [tilt_degrees [Nr Ntheta Nphi Rout end_time Omega mu]]] [--fields]
~~~

| Input | GR default | Flat default |
| --- | ---: | ---: |
| Inclination to the spin axis | 45° | 45° |
| Radial nodes, polar centers, azimuth points | 33, 12, 16 | 33, 12, 16 |
| Outer coordinate radius | 80 | 8 |
| Coordinate duration | 30 | 3 |
| Signed angular velocity | 0.01509 | 0.15 |
| Signed magnetic moment | 1 | 1 |

Choose $0\le\chi\le180$ degrees, $N_r\ge3$, $N_\theta\ge6$ and even
$N_\phi\ge6$. The grid includes both radial endpoints and excludes the polar
axes. The outer radius must exceed the stellar equator. The GR runner builds
the [uniformly rotating star](../include/rotating_star.hpp) at the requested
$\Omega$ with its default $\Gamma=2$ EOS, central density and equilibrium
resolution. Units are $G=c=M_\odot=1$. Use a spin supported by the equilibrium
solver. The default corresponds to the first rotating model tested in
[test_rotating_star.cpp](../tests/test_rotating_star.cpp). Mass, angular
momentum, equator, pole, circumferential radius and iteration residual are
written to standard error. For an existing model, pass it directly to
`ffe::gr::rotatingMesh` and use its coordinate angular velocity for the
conductor. For example, given a `tov::RotatingStar` named `star` the initialization is

~~~cpp
ffe::gr::Grid const grid{33, 12, 16, 80};
ffe::gr::Dipole const dipole{1, std::numbers::pi / 3, 0};
ffe::gr::Magnetosphere shell(ffe::gr::rotatingMesh(grid, star), omega, dipole);
auto const budget = shell.step<true>(shell.mesh().maxStep());
~~~

The last two dipole parameters in C++ are inclination and initial phase in
radians. The CLI starts at phase zero. Positive phase turns the magnetic axis
from $+x$ towards $+y$. The field dump contains the coordinate radius at each
node, angles in radians, lapse, contravariant $\beta^\phi$ and Eulerian fields
in the orthonormal spherical triad. In each layer longitude varies fastest.

### Geometry and field initialization

[Ruiz et al. (2014), §§II–III](https://arxiv.org/pdf/1402.5412#page=5) used
rotating equilibrium data and a vector potential for pulsar fields.
[Pétri (2016)](https://arxiv.org/abs/1511.01337) evolved inclined dipoles in
a slow-rotation spacetime. [Carrasco, Palenzuela & Reula (2018), §II](https://arxiv.org/pdf/1805.04123#page=4)
treated a rotating conducting boundary in a Kerr exterior.
[Pétri (2022)](https://arxiv.org/abs/2112.07950) studied the effect of
spheroidal shapes in flat space. Here the [mesh adapter](../include/ffe_metric.hpp)
uses `RotatingStar::sample` for both the actual surface and the spacetime.
No fitted Kerr spin, exterior Schwarzschild approximation or ellipsoidal
surface ansatz is required for the stellar run.

The stationary line element in quasi-isotropic coordinates is

$$
ds^2=-\alpha^2 dt^2+A^2(dr^2+r^2d\theta^2)
+C^2r^2\sin^2\theta(d\phi+\beta^\phi dt)^2.
$$

At $y=0,x=r\sin\theta>0$, use $\alpha=\exp(\mathrm{logAlpha})$,
$\beta^\phi=\beta^y/x$, $A^2=\tilde\gamma_{xx}/\Phi^2$,
$C^2=\tilde\gamma_{yy}/\Phi^2$ and $\Phi=\exp(\mathrm{logPhi})$ in the
FO-CCZ4 state. Bisection of the connected positive-density region gives
$R(\theta)$. Map the radial index $s$ to
$r=R+(R_{\rm out}-R)s/(N_r-1)$. The coframe is
$(a\,ds+\lambda b\,d\theta,b\,d\theta,c\,d\phi)$ with
$a=A\partial_s r$, $b=Ar$, $c=Cr\sin\theta$ and
$\lambda=(\partial_\theta r)_s/r$. The spatial volume factor is $abc$.
Only a two-dimensional meridional table is retained. The evolution uses
two field grids and one angular plane for the middle Runge–Kutta stage.

For $\psi=\phi-\phi_0$, initialize the spatial one-form

$$
A_s=0,\quad A_\theta=-\frac{\mu}{r}\sin\chi\sin\psi,\quad
A_\phi=\frac{\mu}{r}\sin\theta
(\cos\chi\sin\theta-\sin\chi\cos\theta\cos\psi).
$$

Its discrete curl supplies $\sqrt\gamma B^i$. This prescribes the
asymptotic dipole moment in the rationalized units above. The corresponding
flat polar field is $2\mu/R^3$. This seed is generally time-dependent even
for zero stellar spin on a curved background. It is not an exact GR vacuum
dipole. Initial $\mathbf E=-\mathbf v\times\mathbf B$ uses the surface speed
formula below tapered by $(R/r)^2$ into the exterior. The star rotates at
constant coordinate rate from the outset.

### Stationary GRFFE update

Following [Komissarov (2011), Eqs. 52–58](https://arxiv.org/pdf/1108.3511#page=4),
let $\mathbf D,\mathbf B$ be Eulerian fields (the stored electric field is
called `e` in `Fields`), and define
$\mathcal E=\alpha\mathbf D+\boldsymbol\beta\times\mathbf B$,
$\mathcal H=\alpha\mathbf B-\boldsymbol\beta\times\mathbf D$.
The [solver](../include/ffe_gr.hpp) advances

$$
\partial_t\mathbf B=-\mathrm{curl}\,\mathcal E,\quad
\partial_t\mathbf D=\mathrm{curl}\,\mathcal H-\mathbf J_{\rm tr},\quad
\rho_e=\mathrm{div}\,\mathbf D,
$$

$$
\mathbf J_{\rm tr} =
\frac{\rho_e\,\mathcal E\times\mathbf B+
(\mathbf B\cdot\mathrm{curl}\,\mathcal H-\mathbf D\cdot\mathrm{curl}\,\mathcal E)\mathbf B}{B^2}.
$$

This current already includes transport by the shift. The stationary spatial
metric permits taking the time derivative of $\mathbf D\cdot\mathbf B$ at
fixed metric. Lapse and shift gradients enter through the curls of the two
covectors. The separate extrinsic-curvature term of the Eulerian formulation
in [Paschalidis & Shapiro (2013), Eqs. 50–59](https://arxiv.org/pdf/1310.3274#page=5)
must not be added again.

The code takes the coordinate curl of the covariant components and converts
the resulting vector density to the local triad. Divergences use the same
differences on $\sqrt\gamma V^i$. Radial endpoints use one-sided rows,
longitude is periodic, and polar neighbors across the axis are half a turn
away. Covariant $s,\phi$ and densitized contravariant $\theta$ components
have even parity there. Centered polar and azimuthal differences have
denominators $\sin(2\Delta\theta)$ and $2\sin(\Delta\phi)$ respectively.
They differentiate the $2\theta$ and first longitude harmonics exactly
and approximate other smooth modes to second order. The compatible
divergence of a discrete curl vanishes to roundoff. The CFL bound uses 0.35
divided by the largest sum of local directional light-speed bounds including
surface slope, lapse, shift and the angular difference factors. Near-pole
resolution can restrict this explicit time step.

On the conductor the signed physical azimuthal velocity is
$v^{\hat\phi}=c(\Omega+\beta^\phi)/\alpha$, where $c$ here is the azimuthal
coframe scale. Enforce $\mathbf D=-\mathbf v\times\mathbf B$ each stage.
This gives $\mathcal E_\phi=0$ and
$\mathcal E_\theta=-\Omega\sqrt\gamma B^s$ on the fitted surface. The
normal flux $\sqrt\gamma B^s=bc(B^{\hat r}-\lambda B^{\hat\theta})$
therefore advects at coordinate rate $\Omega$ through Faraday's law. No
magnetic component is overwritten. An incoming transverse vacuum penalty
acts only on the electric equation at the spherical outer boundary. It can
reflect oblique and Alfvén modes and perturb the initial exterior field.

The diagnostic CSV uses stationary Killing energy
$\int\sqrt\gamma[\alpha(D^2+B^2)/2-\boldsymbol\beta\cdot(\mathbf D\times\mathbf B)]\,d^3x$.
Integrating $\mathcal E_\theta\mathcal H_\phi-\mathcal E_\phi\mathcal H_\theta$
gives the outward energy rate through a layer. The outward angular momentum
rate integrates $-\sqrt\gamma(D^s\mathcal E_\phi+B^s\mathcal H_\phi)$.
The surface rates obey $L_*=\Omega\dot J_{\rm out}$. The **local** columns
track proper-volume electric energy removed in the three repairs described
above. `killing_loss` includes lapse and the change in shift-weighted
Poynting momentum. Only this latter loss enters the energy residual.

### Validation scope

[Tests](../tests/test_ffe_gr.cpp) compare the sampled surface to density values
on either side, reconstruct metric factors on the orthogonal meridian and
check magnetic-flux advection, constraints, torque and energy on a rotating
star. A separate curved control uses the stationary Michel wind in
Schwarzschild spacetime, including a rotating coordinate system. For
areal radius $r_a$ and inertial frequency $\Omega_I$ the exact fields are
$B^{\hat r}=q/r_a^2$,
$D^{\hat\theta}=B^{\hat\phi}=-q\Omega_I\sin\theta/(\alpha r_a)$
([Gralla & Jacobson, §5](https://arxiv.org/pdf/1401.6159#page=10)).
A constant $\beta^\phi$ changes the coordinate frequency to
$\Omega=\Omega_I-\beta^\phi$. The torque remains
$(8\pi/3)q^2\Omega_I$ and the coordinate power is $\Omega$ times that torque.

The defaults cover a startup transient. A signal emitted at the star cannot
reach the outer boundary by the default end time. Early outer flux includes
the initial field and boundary adjustment. No exact oblique solution was
found for this numerical stellar metric. These checks do not establish
settled spin-down versus inclination, reconnection rates, or long-term
stability. For those studies vary distance to the outer boundary, duration,
angular and radial resolution and sheet treatment independently.

### Measured three-dimensional checks

With the same Sagan compiler and floating-point settings as the flat tests,
all 19 FFE tests passed in Debug with UBSan and in Release. The numerical
summaries, 60° flat and GR time series and 90° GR field dumps agreed byte
for byte between builds.

* With $q=0.8$ and $\Omega_I=0.06$, the Schwarzschild wind gave outward
  torque 0.321693804 in both frames. Coordinate power was 0.0193016283 at
  zero shift and 0.0112592831 at $\beta^\phi=0.025$. Both agreed with the
  continuum rates to within 0.0017% at 16 polar centers.
* On the rotating star ($\Omega=0.01509$, 128 radial intervals and 6
  angular harmonics for the equilibrium), the 60° test used a $19\times10\times12$ exterior grid through $t=12$. The first longitude harmonic of
  the surface normal flux had a phase error of $4.22\times10^{-13}$ rad
  and an amplitude ratio of 0.999999999818 at polar index 3. The maximum
  discrete $|\mathrm{div}\,\mathbf B|$ was $3.11\times10^{-18}$ and maximum
  $|\mathbf D\cdot\mathbf B|/B^2$ was $1.15\times10^{-16}$ or less. The
  energy residual was 0.0179% of the initial Killing energy.
* For a static orthogonal dipole in flat spacetime, the six-component field
  RMS error at $r=2$, $t=0.15$ over the middle half of the polar centers
  fell from 0.00191506 to 0.000470602 to 0.000116819 on $(n+1)\times n\times n$
  grids with $n=8,16,32$. This measures second-order convergence in the
  smooth interior.

A separate Release run used the default 45° GR problem through one
rotation, `ffe_oblique gr 45 33 12 16 80 416.3807360622655 0.01509 1`.
The equilibrium had $M=1.46602$, $J=0.684975$, equatorial coordinate
radius 8.55929, polar radius 7.70319 and circumferential radius 10.1052.
Over 21 samples the largest discrete magnetic divergence was
$2.02\times10^{-17}$ or less, the largest $|\mathbf D\cdot\mathbf B|/B^2$
was below $2.25\times10^{-16}$ and $B^2-D^2$ stayed positive. No stage
encountered a magnetic null. There were 1,924,538 stage-level dominance
corrections. Cumulative Killing energy removed was 1.95% of the initial
energy and the signed balance residual after including that loss was
−1.06%. Final outward power was $1.72\times10^{-6}$ at the star and
$9.98\times10^{-7}$ at the outer boundary. These instantaneous values
include the startup transient and numerical losses on a coarse grid.
