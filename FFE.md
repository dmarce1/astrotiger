# Force-free electrodynamics

The `ffe_pulsar` executable evolves an axisymmetric, flat-spacetime magnetosphere
from a static field through the spin-up of a perfectly conducting sphere. Choose
a radial monopole to check wave propagation, power and torque against an exact
solution, or a centered aligned dipole to follow the transient opening of field
lines. All three components of both fields evolve. The stellar rotation is
prescribed. There is no spin feedback, plasma inertia, pair creation, emission,
obliquity, AMR, or metric evolution in this solver.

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
[ffe_magnetosphere.hpp](include/ffe_magnetosphere.hpp). A single step with accounting looks like this.

~~~cpp
ffe::Magnetosphere grid({ffe::Topology::monopole, 1, 1, 0.25, 1}, 5, 129, 32);
auto const budget = grid.step<true>(grid.maxStep());
auto const outer = grid.flux(128);
auto const diagnostics = grid.diagnostics();
~~~

Use `step(dt)` to omit flux and correction accounting. The independent
[periodicStep](include/ffe.hpp) advances a Cartesian periodic line using the same
closure and stage repairs. Supply admissible data with uniform $B_x$, equal
disjoint state and work spans and $0<\Delta t\leq\Delta x/2$.

## Equations and numerical method

As in [GRMHD](include/grmhd.hpp), $G=c=1$ and the fields are Gaussian fields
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

The [tests](tests/test_ffe.cpp) propagate a fast wave and a nonlinear charged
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

## Fixed-background GR assessment

[RotatingStar](include/rotating_star.hpp) supplies the Cartesian quasi-isotropic
FO-CCZ4 geometry and Eulerian velocity through `sample`. The metric in
[fo_ccz4::Metric](include/fo_ccz4_metric.hpp) is conformal. As in
[GRMHD](src/grmhd.cpp), the physical spatial metric is
$\gamma_{ij}=\tilde\gamma_{ij}/\phi^2$ and
$\sqrt{\gamma}=\sqrt{\det\tilde\gamma}/\phi^3$ with $\phi=\exp(\mathrm{logPhi})$.
The lapse is $\exp(\mathrm{logAlpha})$. A fixed-background extension would need
the shift, a coordinate transformation to the chosen grid, the actual oblate
surface, densitized Eulerian electromagnetic fields and metric-aware curls.
The pressure-confined seed in [tov.hpp](include/tov.hpp) cannot supply a
crossing exterior field.

[Paschalidis & Shapiro (2013), Eqs. 50–59](https://arxiv.org/pdf/1310.3274#page=5)
give the curved-space current including $-2K_{ij}E^i B^j$ in the parallel
numerator. A stationary rotating metric can have nonzero extrinsic curvature.
[Carrasco et al. (2018), §II.C](https://arxiv.org/pdf/1805.04123#page=4)
give the corresponding conducting boundary with
$v^i=(\Omega\partial_\phi^i+\beta^i)/\alpha$ and characteristic treatment.
This is an interface assessment only. No GRFFE evolution or stellar coupling
is enabled.
