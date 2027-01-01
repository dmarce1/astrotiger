# Rotating GRMHD initial data

The `rotating_grmhd` example initializes the existing Cartesian Valencia GRMHD
and FO-CCZ4 state. Use it for initial data and short diagnostic runs.
**Long evolutions on the coarse grids tested here are unstable.** The
default update fails on the first full CFL step. With hydro balancing
the three-rotation runs finish with severe mass and angular momentum drift.

The example uses a uniform, open box with two Lobatto points per direction
per cell. The default freezes the metric and evolves without equilibrium
subtraction. Pass `--dynamic` to evolve FO-CCZ4 too. The cold stellar
EOS is $P=100\rho^2$ or BSk24 (`--bsk24`, thermal index 1.75). Units are
$G=c=M_\odot=\mu_0=1$. Fields absorb $1/\sqrt{4\pi}$ relative to Gaussian
units. The signed spin is about $+z$ in asymptotic coordinate time.

The standalone example needs a C++23 compiler and an installed GoogleTest.
For the full project, build `rotating_grmhd` and `rotating_grmhd_tests` in an
existing build with `BUILD_TESTING=ON` and use the same CTest filter.
On Sagan, use an assigned CPU slot and keep the build and temporary
files under `/var/tmp`.

```sh
export TMPDIR=/var/tmp
build=$(mktemp -d /var/tmp/rotating_grmhd.XXXXXXXX)
cmake -S tests/rotating_grmhd -B "$build" -DCMAKE_BUILD_TYPE=Release
cmake --build "$build" -j1
ctest --test-dir "$build" -R '^(RotatingGRMHD|RotatingStar)\.' --output-on-failure
"$build"/rotating_grmhd --omega=0.01509 --current=0.005 --cells=8 --time=0.01
"$build"/rotating_grmhd --seed --moment=0.005 --floor=1e-9
"$build"/rotating_grmhd --balance-hydro --seed --cells=4 --time=1
"$build"/rotating_grmhd --bsk24 --dynamic --cells=8 --time=0.01
```

Choose `--radial` and `--modes` independently of the even Cartesian
`--cells`. Set `--rho` for central rest density, `--length` for box width,
`--floor` for atmospheric density and `--time=0` for initialization only.
Use `--report-steps=1500` to print cumulative drift every 1500 steps in
addition to the final report. The default prints only the final report.

## Two initial conditions

* `tov::DipoleSeed` wraps a [rotating hydro star](rotating_star.md). With
  $s^2=x^2+y^2$, $A_i=a(-y,x,0)$, take $a=\mu(5-3r^2/R^2)/(2R^3)$
  inside the polar coordinate radius $R$ and $a=\mu/r^3$ outside.
  The two branches share their value and derivative. The whole oblate surface
  sees the dipole. This is the [Ferraro test field in Bocquet et al.,
  Eqs. 29–30](https://arxiv.org/pdf/gr-qc/9503044#page=6) applied to curved
  coordinates. The metric and fluid ignore field forces. Treat this as
  perturbed data, even for arbitrarily weak fields. The seed supplies the
  ideal electric field in matter and zero in vacuum. It solves no exterior
  electric boundary problem.
* `tov::MagneticStar` iterates a stationary aligned Einstein–Maxwell–Euler
  model. `sample({x,y,z})` returns all 58 FO variables, matter, contravariant
  Eulerian $E^i,B^i$, $a$ and $A_t$. The magnetic moment is an output.
  `equilibrium()` reports signed orthonormal fields on the axis, Komar mass
  and angular momentum including exterior electromagnetic stress, baryon
  mass and the same radii as the hydrodynamic solver.

Both sample the analytic curl of the interpolated potential,
$\sqrt\gamma B^i=(-x a_z,-y a_z,2a+x a_x+y a_y)$.
For the uniform DG initial state, `tov::initializeMagnetic` instead takes
the discrete curl of the interpolated potential with the element's strong
derivative matrices. The mixed derivatives commute, and a shared face has
identical tangential derivatives of its single potential trace. This gives
discrete zero divergence and continuous normal densitized field to roundoff
at initialization. It uses one element of scratch. The same two conditions
motivate [Rossmanith's DG constrained transport](https://arxiv.org/abs/1310.4251).
The subsequent Valencia evolution uses its existing hyperbolic cleaning.
It can develop divergence after the first step.

## Coupled equations and boundary conditions

Use $d\ell_4^2=-N^2dt^2+A^2(ds^2+dz^2)+B^2s^2(d\phi-\omega dt)^2$,
where $s$ denotes cylindrical radius and $B$ without an index is a metric
factor. In the following, $\nabla=(\partial_s,\partial_z)$,
$D=\ln(B/N)$, $G=B^2/N^2$, $d=\Omega-\omega$, $\Psi=A_\phi=s^2 a$,
$W=\nabla A_t+\omega\nabla\Psi$, and
$\Delta_k=\partial_s^2+(k-2)\partial_s/s+\partial_z^2$.

[Bocquet et al. (1995), Eqs. 6–17 and §3.1](https://arxiv.org/pdf/gr-qc/9503044#page=3)
coupled the poloidal field to a uniformly rotating perfect conductor.
We choose constant $f$ (`--current`), $j^\phi-\Omega j^t=(e+p)f$ and
$H+\ln N-\ln\Gamma-f\Psi=H_c+\ln N_c$. The first zero of $H=\ln h$
bounds the connected star. Inside, $A_t=C-\Omega\Psi$.
Eliminating $j^t$ between Gauss and Ampère gives

$$
(1-Gd^2s^2)\Delta_5 a =
 -A^2B^2(e+p)f + \nabla D\cdot\nabla\Psi/s^2
 +G\{d^2[2\partial_s\Psi/s+\nabla D\cdot\nabla\Psi]
 -2d\nabla\omega\cdot\nabla\Psi\}.
$$

In electrovacuum $j^\mu=0$ and

$$
\Delta_5 a = \nabla D\cdot\nabla\Psi/s^2+G\nabla\omega\cdot W,
\qquad
\Delta_3 A_t = -\omega(s^2\Delta_5a + 2\partial_s\Psi/s)
 -\nabla D\cdot W-\nabla\omega\cdot\nabla\Psi .
$$

The compactified radius, angular quadratures and radial tridiagonal solves
are shared with the four unmagnetized metric equations. The solver extends
the exterior electric source through the interior to obtain a particular
solution. Only its exterior is used. At each iteration, cancel its electric
monopole with a decaying harmonic and solve a small dense system for $C$
and the remaining even exterior harmonics $r^{-\ell-1}P_\ell(\cos\theta)$
by matching $A_t$ on the computed surface. The field is regular at the
origin with $a\sim\mu/r^3$ at infinity. No magnetic sheet current is imposed.
The tangential electric field matches, while the normal jump represents
surface charge. The harmonic fit has a finite truncation error away from
its matching latitudes. This follows the bulk equilibrium prescription of Bocquet
et al. It omits a mechanical model for the surface charge layer, as discussed
by [Pili et al., §5](https://arxiv.org/pdf/1705.03795#page=17).

The rationalized electromagnetic energy $u=(E^2+|\mathbf B|^2)/2$ adds
$2u$ to $E_{\rm total}+\mathrm{tr}\,S$, $u$ to $S^\phi_\phi$, zero
to $S^s_s+S^z_z$, and $-W\cdot\nabla\Psi/(A^2N)$ to $S_\phi$.
See [Cardall et al., Eqs. 3–32](https://arxiv.org/pdf/astro-ph/0011148#page=4).
The code iterates the full four metric potentials and two Maxwell potentials.
No conformal-flatness assumption is made. The update norm is an unmixed
fixed-point change. Independent residuals below assess spatial error.

The magnetic moment follows [Bocquet et al., Eq. 18](https://arxiv.org/pdf/gr-qc/9503044#page=4)
and [Cardall et al., Eq. 41](https://arxiv.org/pdf/astro-ph/0011148#page=8).
The asymptotic polar field is $2\mu/r^3$. Let $n$ count radial intervals,
$L_\star$ be the TOV seed's isotropic radius, and
$z_*=nL_\star/(L_\star+r)$. The last two finite nodes have $z_*=1,2$.
Write $a_1,a_2$ for the angle-independent flux coefficient at those nodes.
For $0\le z_*\le1$ evaluate
$
a_0=z_*^3[a_1+(z_*-1)(a_2/8-a_1)],
\qquad
\mu=(nL_\star)^3(2a_1-a_2/8).
$
The harmonic of angular degree $2k>0$ uses $z_*^{3+2k}$ times its value
at $z_*=1$. Use these derivatives also on the inner side of the last
finite node. This is a finite-difference extrapolation of the leading
coefficient. For the models in the residual study,
the change in $\mu$ from 96/5 to 384/12 is 0.012% for the polytrope and
0.28% for BSk24, relative to the finer result. Estimating the moment
from just the outermost finite node gave 2.58% and 2.87%, respectively.

For rapidly rotating magnetic models with $|\Omega|L_\star>0.18$,
the gradual increase in both spin and current uses three times as many
continuation stages. Each stage allows up to 1000 updates instead of
300. The tolerance stays at $10^{-6}$ during continuation and
$2\times10^{-11}$ at the final stage. Near mass shedding, the connected
surface can cease to close or become too narrow to bracket on the radial
mesh. Convergence is not guaranteed.

## Evolution boundary

`tov::magneticState` maps the interior to the existing ideal GRMHD primitives.
In vacuum the driver keeps the magnetic field and adds gas at Eulerian rest
with a pressure floor $100\rho_{\rm floor}^2$, cutoff 1.01 and maximum
$B_iB^i/\rho=1$. The resulting ideal exterior has zero electric field
initially. This change perturbs the electrovac model. The driver reports
coordinate-volume RMS constraint and divergence norms, baryon mass,
$J=\int (xS_y-yS_x)\sqrt\gamma\,d^3x$, and central trace-averaged density.
Deltas are signed absolute changes from the projected initial grid.
`floorMass` counts changes during evolution. Atmospheric mass and truncation
at the box boundary affect the grid integrals. There is no coupled force-free
magnetosphere, surface torque feedback, mesh refinement or stability claim.

## Hydro reference control

Pass `--balance-hydro` to subtract the discretized operator of the
unmagnetized rotating star using the existing `stepBalanced` method.
[Gaburro et al.](https://arxiv.org/abs/2108.02960) balance relativistic
finite volumes about a known stationary solution. [Dumbser et al.](https://arxiv.org/abs/2307.06629)
use discrete subtraction in a DG scheme with subcell limiting.

The reference uses the same central density, spin, EOS and radial and
angular resolutions as the live star. For the seed, reuse its hydro
solution. For an aligned model with a positive end time, solve a separate
hydro star once. Evaluate the reference at the Lobatto points of one
element at a time. The standard projection and atmosphere apply to the
reference too. Its field and cleaning scalar vanish. This removes the
hydro background residual while keeping the full induction equation,
magnetic stress and live face fluctuations. The magnetic initial data,
CFL, recovery, limiter, floors and acceptance criteria are unchanged.
The live discrete curl can have different tangential traces, so treating
it as a continuous stationary reference would violate the assumptions of
the balanced method.

The driver also reports the initial values and signed changes in
$E=\int(D+\tau)\sqrt{\gamma}\,d^3x$ and
$E_{\rm mag}=\frac12\int B_i B^i\sqrt{\gamma}\,d^3x$ with labels
`E0`, `dE`, `Emag0` and `dEmag`. The first includes rest mass and field
energy. These are spatial Eulerian integrals on an open domain. Neither
represents the Komar mass. `floorTau` tracks the change in the integral
of $\tau$ from atmosphere corrections during evolution.

## Reference conversion

[Bocquet et al., Table 1, second Pol2 row](https://arxiv.org/pdf/gr-qc/9503044#page=10)
uses $H_c=0.483$ and zero spin. For $e=\rho+K\rho^2$,
$K e_c=(\exp(2H_c)-1)/4$. The printed $e_c/(\rho_{\rm nuc}c^2)=4.07$
is consistent with $K\rho_{\rm nuc}=0.1$ in geometrized units. The normalization
is inferred from the tabulated pairs, using
$\rho_{\rm nuc}=1.66\times10^{17}\,\mathrm{kg/m^3}$.
With their constants let $L=GM_\odot/c^2$, $D=M_\odot/L^3$ and
$B_0=c\sqrt{\mu_0D}$ in SI. The inferred $K_{\rm ref}=0.1D/\rho_{\rm nuc}$
is about 372.10. Rescale lengths and masses by
$\lambda=\sqrt{100/K_{\rm ref}}$, angular momenta by $\lambda^2$,
spin by $L/(c\lambda)$, fields in tesla by $1/(B_0\lambda)$, and
moments in $\mathrm{A\,m^2}$ by $10^{-7}\lambda^2/(B_0 L^3)$.
Set $\rho_c=(\exp H_c - 1)/200$. Adjust only the current to reproduce
the printed central field. The comparison is limited by rounding and
the inferred EOS normalization.

| Pol2, static | $B_c$ | $B_p$ | $\mu$ | $M$ | $M_b$ | $R_{\rm circ}$ |
|---|---:|---:|---:|---:|---:|---:|
| Converted reference | 0.00872996 | 0.00143190 | 0.199845 | 1.649565 | 1.807161 | 7.698738 |
| 256 intervals, 10 modes | 0.00872995 | 0.00142929 | 0.198686 | 1.649363 | 1.807071 | 7.697074 |

At $f=0.27870201$ the polar-to-equatorial coordinate radius ratio is
0.94746. The largest discrepancy in the five unfitted quantities is 0.58%
in the moment. This includes the conversion uncertainty. In these units
the field on the distant axis tends to $2\mu/r^3$. The code estimates
$\mu$ from the outermost two finite nodes and the analytic tail.
To reproduce the equilibrium with the driver, pass `--omega=0 --rho=0.003104649525`
`--current=0.27870201 --radial=256 --modes=10 --time=0`.

### Rapid rotation

[Bocquet et al., Table 2, third Pol2 row](https://arxiv.org/pdf/gr-qc/9503044#page=15)
gives $H_c=0.400$ ($\rho_c=0.002459123488$) and, after conversion,
$\Omega=0.036961366$. Linearly interpolating the central fields of two
256/10 trials at currents 0.30 and 0.36 gave $f=0.30507$. The mass,
angular momentum, radius, moment and polar field were independent checks.

| Pol2, rotating | $B_c$ | $B_p$ | $\mu$ | $M$ | $M_b$ | $J/M^2$ | $R_{\rm circ}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| Converted reference | 0.00967686 | 0.00260975 | 0.397691 | 1.949204 | 2.130645 | 0.589 | 10.28605 |
| 256 intervals, 10 modes | 0.00967216 | 0.00261507 | 0.397525 | 1.949350 | 2.132300 | 0.589587 | 10.28577 |

Here $J=2.24041$, $r_{\rm pole}/r_{\rm eq}=0.58969$. The maximum unmixed
update reached $1.97\times10^{-11}$ after 2124 iterations across all stages.
Use `--omega=0.036961366 --rho=0.002459123488 --current=0.30507`
`--radial=256 --modes=10 --time=0`.

Both interpolation trials hit the original 300-update budget during
continuation. Increasing the cap to 1000 allowed both to converge.
A different trial at $f=0.34$ on 384/12 still failed the final tolerance
with an update of $7.97\times10^{-11}$. This comparison tests a single
rapid model and does not establish convergence near the mass-shedding limit.

## Raw residuals

The `RotatingGRMHD.UnsubtractedResiduals` test uses $\Omega=0.01509$,
$f=0.08$, and the default central density of each EOS. It takes centered
differences of the **continuous stellar samples**, independently of the
elliptic iteration. Interior probes at $(1.5,0,2)$ and $(3.5,0,1)$
check the Hamiltonian constraint, maximum absolute momentum component,
Valencia momentum flux divergence minus its source, and
$\sqrt{-g}[j^\phi-\Omega j^t-(e+p)f]$ reconstructed from the Maxwell
fluxes. Vacuum probes at $(12,0,4)$ and $(3,0,14)$ check the larger of
the two absolute densitized current components. Magnetic divergence uses
$\partial_i(\sqrt\gamma B^i)$ at all four points. Values are absolute
component maxima over the indicated probes, away from the density and
electric-field transitions. This jointly refines the stellar solve and
the difference stencil. It does not estimate global errors at the surface.

| EOS | Intervals / modes | Spacing | H | Mom | Euler | divB | Current law | Vacuum |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Polytrope | 96 / 5 | 0.1 | 1.10e-5 | 1.80e-6 | 4.82e-8 | 1.00e-7 | 1.30e-7 | 5.65e-10 |
| Polytrope | 384 / 12 | 0.025 | 6.88e-7 | 1.13e-7 | 3.02e-9 | 6.44e-9 | 8.16e-9 | 6.11e-11 |
| BSk24 | 96 / 5 | 0.1 | 2.44e-5 | 3.02e-6 | 3.39e-8 | 7.40e-8 | 1.78e-7 | 4.73e-10 |
| BSk24 | 384 / 12 | 0.025 | 1.39e-6 | 1.95e-7 | 2.11e-9 | 4.18e-9 | 1.10e-8 | 3.51e-11 |

The same stars give these volume integrals and radii. The shape is
the polar-to-equatorial coordinate radius ratio.

| EOS | Intervals / modes | M | Mb | J | Circumferential radius | Shape | Moment |
|---|---:|---:|---:|---:|---:|---:|---:|
| Polytrope | 96 / 5 | 1.470755 | 1.583444 | 0.690977 | 10.11593 | 0.892073 | 0.099857 |
| Polytrope | 384 / 12 | 1.471213 | 1.583994 | 0.691634 | 10.11919 | 0.891923 | 0.099845 |
| BSk24 | 96 / 5 | 1.461995 | 1.607943 | 0.618263 | 8.85152 | 0.916531 | 0.087056 |
| BSk24 | 384 / 12 | 1.461421 | 1.607064 | 0.617083 | 8.85138 | 0.917241 | 0.086814 |

## Evolution checks

Start with 192 intervals, 8 modes and a box of side 24. Use the defaults
unless marked. The table covers a single step to $t=0.01$ with the metric
held fixed except in the dynamic row. The high floor is $10^{-8}$.
The seed uses $\mu=0.005$. The other rows use $f=0.005$.
All use $\Omega=0.01509$.

| Cells per side | ΔMb | ΔJ | Δρc | divB at start | divB at end | H at start | H at end | Mom at start | Mom at end |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | -7.35e-10 | 7.13e-5 | -3.41e-6 | 1.82e-22 | 1.61e-9 | 8.04e-3 | 8.01e-3 | 3.75e-4 | 3.74e-4 |
| 8 | -3.35e-10 | 7.97e-5 | -2.60e-6 | 6.85e-22 | 3.71e-9 | 3.88e-3 | 3.86e-3 | 2.37e-4 | 2.36e-4 |
| 16 | -1.80e-10 | 4.02e-5 | -1.49e-6 | 2.13e-21 | 4.78e-9 | 2.01e-3 | 1.99e-3 | 1.24e-4 | 1.23e-4 |
| 8, high floor | -3.35e-9 | 7.97e-5 | -2.60e-6 | 6.85e-22 | 3.71e-9 | 3.88e-3 | 3.86e-3 | 2.37e-4 | 2.36e-4 |
| 8, dynamic | -3.35e-10 | 7.97e-5 | -2.60e-6 | 9.44e-22 | 3.71e-9 | 3.88e-3 | 3.86e-3 | 2.37e-4 | 2.36e-4 |
| 8, BSk24 | -4.91e-10 | 2.66e-4 | -9.19e-11 | 6.43e-22 | 4.09e-9 | 4.90e-3 | 4.87e-3 | 3.09e-4 | 3.07e-4 |
| 8, seed | -3.35e-10 | 7.97e-5 | -2.60e-6 | 4.04e-22 | 1.91e-9 | 3.88e-3 | 3.86e-3 | 2.37e-4 | 2.36e-4 |

The initial DG constraint norms decrease with increasing Cartesian
resolution. Changes in mass track the atmosphere correction on this
short interval. The one-step magnetic divergence increases slightly on
the finer grids, despite roundoff initial divergence. The discrete curl
only constrains the initial state. The central density drift falls under
refinement. Angular momentum drift is nonmonotone.

### Recovery and longer runs

The one-step results cover $2.40\times10^{-5}$ rotations. Each driver
step takes the smaller of the CFL step at 0.15 and the remaining run
time. At the default floor of $10^{-9}$, both grids pass with
`--time=0.01` and stop **in the first step** with `--time=0.02` or
a full CFL step. This holds for the default current and for
`--current=0`. The seed also fails at 0.02 on both grids.
The zero-current case reports
`Inadmissible SRHD conserved state`. Here the grids have 4 or 8 cells
per side, with just 1.43 or 2.85 cells per equatorial radius.
The initial full CFL steps are approximately 0.115 and 0.0574.

The original three-rotation trials used
`--cells=4 --time=1249.1422081867966 --report-steps=1500`. The default
current, the seed and the default current with `--floor=1e-8` all stopped
with `No physical GRMHD primitive state in the recovery bracket`. A
repeat with `--report-steps=1` located each failure in the first step.
The following diagnostic uses the same recovery code with just the
inputs added to the exception message.

For a $\Gamma=2$ gas the conserved state must satisfy $D>0$, $q>0$ and
$\Psi>0$ from [Wu & Tang, Theorem 2.1](https://arxiv.org/pdf/1603.06660#page=6).
Here $\Psi$ denotes their admissibility function, distinct from the stellar
flux potential. Use the undensitized Eulerian inputs to recovery in the
local spatial metric. Set $E=D+\tau$ including the electromagnetic energy,
$q=E-\sqrt{D^2+S_i S^i}$ and normalize energies and momenta by
$U=\max(D,\tau)$ and fields by $\sqrt{U}$. The table uses 70-digit
arithmetic on the recorded binary64 inputs. All four have $D/U=1$.

| Cells per side | Field | Floor | $q/U$ | $\Psi/U^{3/2}$ |
|---|---|---:|---:|---:|
| 4 | Aligned | 1e-9 | −8.38731e-4 | Already fails $q$ |
| 4 | Seed | 1e-9 | −8.97912e-4 | Already fails $q$ |
| 4 | Aligned | 1e-8 | 6.58561e-6 | −3.32896e-2 |
| 8 | Aligned | 1e-9 | −3.00915e-6 | Already fails $q$ |

These four states have no physical primitive solution. This identifies
the problem at recovery, but does not isolate the earlier update that
generated the state. Raising the atmosphere floor alone leaves large
errors. On the $8^3$ grid, `--floor=1e-8 --time=5` took 88 steps with
$\Delta M_b=-0.000608$, $\Delta J=+0.01486$ and a 47.1% central
density decrease. On the $4^3$ grid, the $10^{-7}$ and $10^{-6}$
floor trials timed out after about 0.66 rotations. Baryon mass had
increased by 70.4 and 71.2 respectively from initial values near 1.6.
The measured atmosphere corrections in those trials were smaller than
0.00022 in magnitude. No three-rotation stability claim follows.

### Hydro-balanced evolution

For matched raw and balanced runs the reported initial integrals and
constraint norms agreed at print precision. On the $4^3$ grid, the
zero-current and zero-moment limits gave $E=1.73721753062$ and zero
magnetic energy. Doubling the seed moment from 0.0025 to 0.005 raised
$E_{\rm mag}$ from $1.30570624\times10^{-7}$ to $5.22282497\times10^{-7}$
and $E$ from 1.73721766198 to 1.73721805605.

With `--balance-hydro --time=1` the zero-current control had zero change
in all reported integrals, central density and divergence on both grids.
The following magnetic runs used 9 and 18 steps respectively. The $t=5$
rows used `--floor=1e-8` and took 44 and 88 steps.

| $t$ | Cells per side | Field | ΔMb | ΔJ | Δρc | ΔE | ΔEmag | divB |
|---|---:|---|---:|---:|---:|---:|---:|---:|
| 1 | 4 | Seed | −1.49e-10 | −9.09e-8 | −1.53e-12 | −6.14e-8 | −1.25e-7 | 6.01e-8 |
| 1 | 4 | Aligned | 3.07e-7 | −1.68e-6 | −2.79e-9 | 2.35e-7 | −3.48e-7 | 1.03e-7 |
| 1 | 8 | Seed | −1.09e-9 | −7.72e-8 | −3.62e-12 | −4.04e-8 | −1.07e-7 | 8.41e-8 |
| 1 | 8 | Aligned | 2.89e-7 | 6.41e-7 | 4.12e-11 | 2.55e-7 | −4.18e-7 | 1.71e-7 |
| 5 | 4 | Seed | −1.71e-8 | −3.21e-7 | −1.61e-11 | −2.44e-7 | −3.21e-7 | 7.76e-8 |
| 5 | 4 | Aligned | −7.30e-6 | −1.46e-5 | −1.05e-8 | −8.24e-6 | −8.47e-7 | 1.24e-7 |
| 5 | 8 | Seed | −5.72e-8 | −3.13e-7 | −7.16e-11 | −2.27e-7 | −3.03e-7 | 8.46e-8 |
| 5 | 8 | Aligned | −8.33e-6 | −8.91e-6 | −1.77e-9 | −8.93e-6 | −1.14e-6 | 1.51e-7 |

At $t=1$ the aligned models already lost 27.5% and 19.7% of their
initial magnetic energies. At $t=5$ the aligned $8^3$ run lost 53.6%
with balancing and 53.4% without it, both starting at
$2.12082\times10^{-6}$. The much smaller central density drift with
balancing does not imply accurate magnetic evolution.

**Both three-rotation checks failed on physical grounds.** Each run with
`--balance-hydro --cells=4 --time=1249.1422081867966 --report-steps=250`
finished 10874 steps. The table gives signed changes for the integrals
and density, final RMS norms and accumulated atmosphere corrections.
Use `--seed` for the first column and the default current for the second.

| Quantity | Seed | Aligned |
|---|---:|---:|
| ΔMb | +3.38787 | +2.52178 |
| ΔJ | −1.94057 | −0.788472 |
| Δρc | +1.67120e-4 | +9.59028e-5 |
| ΔE | +36.2993 | +13.6221 |
| ΔEmag | +1.00150 | +0.628975 |
| divB | 7.69102e-5 | 5.77926e-5 |
| H | 0.0877080 | 0.0334263 |
| Mom | 0.00839256 | 0.00456932 |
| floorMass | −6.66797 | −6.70148 |
| floorTau | −1133.05 | −1137.35 |

Each run began with $M_b\simeq1.6034$, $J\simeq0.5411$ and
$\rho_c=0.00128$. The baryon mass more than doubled, the angular
momentum reversed sign, and the magnetic energy grew by more than
five orders of magnitude. These grids show instability with large
atmosphere corrections. Use the driver for initialization and short
diagnostic comparisons only.

### Test scope

On Sagan, all seven top-level Release CTest entries for this example
passed, including the six equilibrium and initialization tests in
`RotatingGRMHD.Equilibria` and six driver checks. The seven existing
hydro tests also passed against the same Release library. The standalone
Debug build passed all eight CTest entries, including that hydro suite.
Both used GCC 15, C++23, `-march=native`, `-fno-fast-math -ffp-contract=off`
and GoogleTest 1.17.0. Release used `-O3 -DNDEBUG`. Debug used
`-Og -g1` and the undefined-behavior sanitizer with fatal errors.
The recovery probes and longer runs are separate from CTest.

## Diagnosing the instability

### Why the first raw step fails

At each node define the densitized energy margin
$q/D=(D+\tau-\sqrt{D^2+\gamma^{ij}S_iS_j})/D$. A negative value
precludes a physical gamma-law state at zero field. At nonzero field the
same test alone cannot certify recoverability. See [Wu, §II](https://arxiv.org/abs/1610.06274)
for the metric dependence and [Wu & Tang](https://arxiv.org/abs/1603.06660)
for the additional magnetic conditions.

A diagnostic build saved the initial state and repeated the first subcell
volume update without changing the live code's recovery policy. In the
$4^3$ zero-current calculation, the first failing node lay in cell 1,
local node 3 (zero-based). The CFL step was $0.114882315718$. Its $D$
rose from $1.37734\times10^{-9}$ to $1.52270\times10^{-7}$, above the
atmosphere reset threshold.

| Contribution to the update | Resulting $q/D$ |
|---|---:|
| Initial state | $+1.00000\times10^{-7}$ |
| Geometric source only | $-1.91581\times10^{-7}$ |
| Internal subcell HLL flux only | $-9.50383\times10^{-4}$ |
| Source and internal HLL flux | $-9.50756\times10^{-4}$ |
| Including inter-element faces | $-9.50756\times10^{-4}$ |
| Cell average in the receiving metric | $-1.09062\times10^{-3}$ |

The adjacent interior state has $q/D=+6.49805\times10^{-4}$ locally
and $-1.10298\times10^{-3}$ in the receiving metric. HLL mixes the
densitized conservative components across a steep metric and matter
gradient. The source term also pushes the original dilute state outside
the physical domain. Its contribution to the combined defect is small.
The limiter cannot rescue this node by rescaling to the cell average in
that metric. A longer primitive search would still see unphysical input.

The same probe gave the following margins at the first node where
recovery still failed after attempting the ordinary atmosphere policy.
The last two columns count nodes in the full grid. A negative margin for
the adjacent state in the receiving metric occurred in all six traces.
At $8^3$ for the aligned star the exterior face correction within the DG
update made the deficit about ten times larger. The correction acts at
an element interface and need not involve the box boundary.

| Cells | Field | HLL alone | Volume | After faces | Failed resets | Inadmissible local mean |
|---|---|---:|---:|---:|---:|---:|
| 4 | Zero | −9.504e-4 | −9.508e-4 | −9.508e-4 | 64 | 24 |
| 4 | Seed | −8.970e-4 | −8.974e-4 | −8.979e-4 | 64 | 24 |
| 4 | Aligned | −8.372e-4 | −8.376e-4 | −8.387e-4 | 64 | 24 |
| 8 | Zero | −1.958e-4 | −1.960e-4 | −1.960e-4 | 32 | 16 |
| 8 | Seed | −1.083e-4 | −1.085e-4 | −1.097e-4 | 32 | 16 |
| 8 | Aligned | −9.491e-8 | −2.895e-7 | −3.009e-6 | 32 | 16 |

### Projected stellar balance

For a stationary aligned star in a fixed metric, store the unperturbed
projected fluid vector at each Lobatto trace **after** initialization,
including the discrete curl, EOS and atmosphere. This costs nine doubles
per node. Geometry stays in the live element. For each predictor and
corrector use the discrete residual difference

$$
R_{\mathrm{volume}}(U) - R_{\mathrm{volume}}(U_*)
\quad\text{and}\quad
\mathcal D^\pm(U_L,U_R) - \mathcal D^\pm(U_{*L},U_{*R}).
$$

Both volumes follow the same local DG or subcell choice, including any
fallback. The face terms use full paired HLL fluctuations. At a common
point the tangential magnetic traces of the discrete curl can differ,
even though the normal component is continuous. Sampling one analytic
field at that point would lose the equilibrium jump. See [Pareschi & Rey,
§3](https://arxiv.org/pdf/1602.02711#page=5) for residual subtraction
and [Dumbser et al., Eqs. 52–57 and 64–69](https://arxiv.org/pdf/2307.06629#page=13)
for treating jumps in the discrete equilibrium.

The subtraction holds the specified background, including the chosen
ideal-MHD atmosphere. The exterior of the continuum equilibrium is
electrovacuum. The subtraction can therefore compensate a real physical
mismatch there. Exact preservation by itself tests a discrete identity.
To test the response, apply
$P\leftarrow P[1+\epsilon(\rho/\rho_c)^2]$ to the live initial gas
after building the stationary reference. The forcing and perturbations
continue to evolve. [Gaburro et al., §4.3.2](https://arxiv.org/pdf/2108.02960#page=15)
give a related pressure test for a spherical star. The hydro dipole seed
has no matching aligned equilibrium. Its physical imbalance must remain
in the live evolution.

Select `--balance-star` for this reference, `--pulse=0.001` for a
positive central pressure pulse and `--cfl=0.075` to halve the default
CFL of 0.15. Raw evolution remains the default. Stellar balance rejects
`--seed`, `--dynamic` and `--balance-hydro`. A negative pulse would
put cold BSk24 matter below its cold curve and is rejected for this EOS.

### Failed controls

I tested an exterior gas reservoir in a separate build. At the box faces
it supplied a rest atmosphere using the same EOS, magnetization limit
and floor, copied the field and set exterior cleaning to zero. Compare
[Deppe et al., §3.8](https://arxiv.org/pdf/2406.19038#page=12), whose
outflow condition keeps outward and tangential velocities. The reservoir
can reflect waves. Its HLL flux does not prohibit inflow. For the
standard copy condition, signed `netBoundary` is the change in baryon
mass minus the integrated atmosphere change. This includes roundoff
and any subtracted reference flux. There is no volume mass source.
It is not a measurement of angular momentum transport.

The exterior change alone failed. With only the hydro reference,
a seed and an aligned star lost 0.652 and 0.871 in baryon mass at the
last recorded times 137.86 and 91.91, respectively. An analytic
magnetized reference lost 0.803 at 91.91. All three runs then failed
GRMHD recovery. All values are from the last saved rows of a rejected
diagnostic batch.

Even after subtracting the projected stationary face jumps, the
original limiter and copy boundary with a positive 0.001 pulse at
$4^3$ gave $\Delta M_b=+2.62107$, atmosphere change $-8.83130$,
$\Delta J=-1.36812$ and $\Delta E_{\rm mag}=+0.507921$ at three
rotations. Substituting the reservoir with pulses $+0.001$, $-0.001$,
$+0.0005$ gave $\Delta M_b=-0.772$, $-0.590$, $-0.669$ by the last
saved times 86.16, 57.44, 86.16. All three subsequently failed
recovery. These were failed stability controls, despite the exact
stationary results without forcing. The reservoir is omitted here.

### Static exterior experiment

For small perturbations of the aligned model on a fixed metric, add
`--fixed-exterior` to `--balance-star`. This **prescribes the exterior
gas**. The field and hyperbolic cleaning variable evolve. Cells containing only exterior nodes
cannot launch a wind. Rejected mixed cells can temporarily retain live gas,
but the material surface cannot move freely. The
result is unsuitable for mass loss, a live magnetosphere or quantitative
oscillation damping. In particular, the free-surface condition for a
polar perturbation would be vanishing Lagrangian pressure perturbation
([Sotani & Kokkotas, §3.3](https://arxiv.org/pdf/0902.1490#page=5)).

[Sur et al., §2](https://arxiv.org/pdf/2108.11858#page=3) reset gas
variables at low density while leaving the magnetic field unrestricted.
[Berger & Giuliani](https://arxiv.org/abs/2308.16332) distribute updates
over neighborhoods of cut cells. Here the mask is fixed after initializing
the eight Lobatto nodes of each element, and redistribution is confined
to that element. I found no direct rotating GRMHD precedent or positivity
proof for this combination.

1. At initialization mark a node exterior only if its conserved state
   agrees with the EOS atmosphere at rest in its own metric, including
   the magnetic contribution and existing magnetization ceiling.
2. After each corrector, retain the computed magnetic field and cleaning
   variable. At marked nodes propose the same rest state with those live
   fields. In a purely exterior element impose it and integrate the signed
   changes in $D,\tau,xS_y-yS_x$ as `exteriorMass`, `exteriorTau`, `exteriorJ`.
   This exchange includes any change in the density needed to satisfy
   the magnetization ceiling.
3. In a mixed element define $R=\sum_{a\in A}(U_a-U_a^{\rm rest})$ on
   marked nodes for $U=(S_x,S_y,S_z,D,\tau)$. Set them to rest and add
   $D_i R/\sum_{j\notin A}D_j$ to each remaining node. All quadrature
   weights are $h^3/8$, so each integral is preserved up to roundoff.
   Require admissible stellar nodes both before and after the proposal.
   Reject the entire change on failure, increment `rejected` and pass the
   untouched element to the standard limiter. Even an accepted transfer
   can exert torque. `transferJ` measures this signed change separately.
4. Run the original limiter and atmosphere policy. They retain their
   ordinary recovery checks and error paths. The mass accounting now
   reads $\Delta M_b = $ `floorMass` + `exteriorMass` + `netBoundary`,
   with roundoff in the last term. The angular terms measure individual
   corrections. The full angular momentum balance also includes the
   limiter, fluxes and geometric sources.

For example, run both pulse signs for three rotations of the polytrope.

```sh
for pulse in 0.001 -0.001; do
  ./rotating_grmhd --balance-star --fixed-exterior --cells=4 \
    --pulse="$pulse" --time=1249.1422081867966 --report-steps=100
done
```

#### Recovering the failure

The following comparisons used GCC 15, optimized double precision,
no fast math or contraction, $\Omega=0.01509$, $f=0.005$, $L=24$,
CFL 0.15 and density floor $10^{-9}$ unless noted. The reference
energy is the Eulerian magnetic part $\int B_i B^i \sqrt{\gamma}
\,d^3x/2$ without electric energy. The divergence norm uses element
derivatives of the densitized field. It omits face jumps.

An earlier trial redistributed **only inadmissible** atmospheric nodes
in mixed cells, with the usual exterior elsewhere. At $4^3$ the positive
pulse passed $t=56$ but failed recovery on step 500. The negative pulse
completed three rotations with $\Delta M_b=0.0115753$, atmosphere change
$-0.003964$, net inflow $0.01554$, $\Delta J=-0.002043$ and a magnetic
energy increase of $0.005679$ from $1.268\times10^{-6}$. At $8^3$ both
signs failed on steps 511 and 509. All three failures occurred in purely
exterior elements where $D$ was already 1.24, 1.16 and 1.08 times the
local rest value. Recovery was required before applying a dilute reset.
At $8^3$ both zero-field controls reached $t=56$ without rescaling.
The 60 common saved records of these magnetized pulse tests agreed
exactly across the old and refactored ADER-DG volume implementations.

At $8^3$, $t=28.72$, the positive pulse increased magnetic energy by
$1.6094\times10^{-7}$ (7.59%). The contributions from initially stellar,
mixed and exterior elements were $8.970$, $3.404$ and $3.721$ in units
of $10^{-8}$. The summed change across limiter and atmosphere corrections
was **negative**, $-4.898\times10^{-9}$. The toroidal part increased only
$8.65\times10^{-11}$ and the maximum speed on initially exterior nodes
was 0.227. The negative pulse gave $-2.76\times10^{-9}$ total and a
maximum speed of 0.000183. These measurements isolate a strong asymmetry
in the induction update. They do not establish physical winding.

A second trial treated every marked node in mixed cells, retaining a live
gas in purely exterior cells. It failed recovery after $t=34.465$ in
case 15 of a 24-case batch. The remaining cases were skipped. Prescribing
the gas in purely exterior elements as well gives the opt-in model above.

#### Effect of resolution, timestep and density floor

At $t=56$, the fixed exterior gave the following signed changes with
opposite 0.1% central pressure perturbations. The magnetic response at
$8^3$ is nearly antisymmetric. The $4^3$ grid has no completely interior
element. At this resolution the negative pulse causes some mixed-cell
transfers to fail their admissibility checks, leaving them to the
original limiter.

| Cells per axis | Pulse | CFL | Floor | $\Delta M_b$ | $\Delta J$ | $\Delta E_{\rm mag}$ | Rejected |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | + | .15 | 1e-9 | −2.00e-15 | −4.608e-5 | −4.520e-10 | 0 |
| 4 | − | .15 | 1e-9 | −7.194e-6 | +1.854e-5 | −7.836e-10 | 1112 |
| 8 | + | .15 | 1e-9 | −1.33e-15 | −4.355e-5 | +6.245e-11 | 0 |
| 8 | − | .15 | 1e-9 | −2.22e-15 | +4.358e-5 | −6.279e-11 | 0 |
| 4 | + | .075 | 1e-9 | +4.44e-15 | −4.605e-5 | −4.520e-10 | 0 |
| 4 | − | .075 | 1e-9 | −3.622e-6 | +1.983e-5 | −7.348e-10 | 2240 |
| 4 | + | .15 | 1e-10 | +3.55e-10 | −4.608e-5 | −4.520e-10 | 0 |
| 4 | − | .15 | 1e-10 | −7.134e-6 | +1.854e-5 | −7.790e-10 | 1096 |
| 4 | + | .15 | 1e-8 | −1.33e-15 | −4.608e-5 | −4.520e-10 | 0 |
| 4 | − | .15 | 1e-8 | −7.103e-6 | +1.858e-5 | −4.291e-10 | 1240 |

Halving the timestep nearly halves the negative-pulse mass loss despite
doubling the rejection count. Changing the density floor by a factor of
100 changes this mass loss by under 1%, but the magnetic response is
sensitive to the higher floor. With BSk24 the $4^3$ positive pulse at
$t=5$ gave $\Delta M_b=2.22\times10^{-15}$, $\Delta J=1.53\times10^{-6}$
and $\Delta E_{\rm mag}=-1.69\times10^{-11}$. This is a short hybrid
EOS check only.

#### Three rotations under the prescribed exterior

All changes below are relative to the initially pulsed state. The
diagnostic build additionally integrated the outer-face mass flux
directly using predictor quadrature, and measured changes before and
after limiting. The stationary background has zero net boundary mass
flux by symmetry. The CLI reports the residual of the mass budget as
`netBoundary`. The initial magnetic energies on the two grids are
$1.26761\times10^{-6}$ and $2.12082\times10^{-6}$.

| Cells | Pulse | $\Delta M_b$ | $\Delta J$ | $\Delta E_{\rm mag}$ | RMS $\nabla\cdot B$ | RMS $H$ | RMS $M_i$ |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | + | +8.24e-14 | −2.010e-6 | −1.797e-11 | 1.86e-13 | .0080411 | .00037544 |
| 4 | − | −7.194e-6 | +2.245e-6 | −1.623e-9 | 1.72e-11 | .0080410 | .00037544 |
| 8 | + | +6.37e-14 | −1.167e-5 | +6.915e-12 | 1.16e-13 | .0038795 | .00023744 |
| 8 | − | −4.17e-14 | +1.167e-5 | −6.976e-12 | 1.17e-13 | .0038795 | .00023744 |

| Cells | Pulse | Exterior mass | Net boundary | Exterior $\tau$ | Exterior $J$ | Transfer $J$ | Rejected |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | + | 0 | +8.24e-14 | +8.88e-10 | −1.10e-9 | +3.16e-5 | 0 |
| 4 | − | −7.80e-6 | +6.09e-7 | −1.97e-7 | −1.10e-5 | −1.01e-4 | 1112 |
| 8 | + | 0 | +6.37e-14 | +2.74e-11 | +1.75e-10 | −5.41e-6 | 0 |
| 8 | − | 0 | −4.17e-14 | −2.78e-11 | −1.76e-10 | +5.39e-6 | 0 |

The ordinary floor contributed zero net mass and energy in these runs.
The independent outer-face integral agrees with the mass residual within
$8.6\times10^{-14}$. The largest weighted per-element redistribution defect was
$9.37\times10^{-18}$. The coarse negative case loses mass to the exterior while
some material enters through the box boundary. A small final $\Delta J$
can also conceal substantial opposing torque contributions.

Sampling every 100 steps and at the final time gives these maxima.
The jump is the absolute difference of densitized normal field traces
on paired element faces. The last column is the trapezoidal integral of
$|\rho_c(t)-\rho_c(0)|$ on the same samples.

| Cells | Pulse | Peak $\lvert\Delta\rho_c\rvert$ | Peak $\lvert\Delta E_{\rm mag}\rvert$ | Peak RMS divergence | Max jump | Integrated density change |
|---:|---:|---:|---:|---:|---:|---:|
| 4 | + | 5.53e-8 | 7.12e-10 | 6.26e-10 | 1.25e-8 | 3.03e-6 |
| 4 | − | 1.11e-7 | 1.62e-9 | 6.22e-9 | 1.69e-7 | 6.02e-6 |
| 8 | + | 4.84e-8 | 9.02e-11 | 1.23e-10 | 2.89e-9 | 2.88e-6 |
| 8 | − | 4.84e-8 | 9.08e-11 | 1.24e-10 | 2.91e-9 | 2.88e-6 |

The response is strongly damped. In the positive $8^3$ case the final
central density shift was only $-3.8\times10^{-15}$ despite an initial
response of order $10^{-8}$. The magnetic field stays bounded over this
test interval. The larger final angular momentum change at higher
resolution and the imposed exterior both limit interpretation. Two such
coarse meshes cannot demonstrate convergence or physical stability of a
free stellar surface.

#### Regression coverage

The diagnostic runs used the same initial density and floor treatment
as the driver. After integrating the DG metric guard, I checked the
Release driver against 259 saved times from the two $4^3$ long runs,
the six CFL and floor checks and the short BSk24 pulse. The printed
mass, angular momentum, total and magnetic energy changes, central
density change, divergence, both constraint norms, boundary and floor
terms agreed exactly. On $8^3$ the driver reproduced the two $t=56$
endpoints. The $8^3$ three-rotation results above are from the
instrumented calculation.

With no pulse the $4^3$ driver kept all reported changes at zero over
three rotations, including all 109 saved samples. With the field switched
off at $t=56$, the positive and negative pulses gave $\Delta M_b$ of
$-2.89\times10^{-15}$ and $-7.22\times10^{-6}$, with zero magnetic
energy throughout. The coarse negative-pulse mass loss therefore persists
without a magnetic field. The raw $4^3$ zero, seed and aligned controls
still pass at $0.01$ and fail on their first step at $0.02$.

The standalone tests cover two stationary current sheets, an applied
source, dynamic-metric rejection, conservation and rollback in a mixed
cell, and the known mass and energy reaction to a uniform source in
a purely exterior box. Release and Debug with AddressSanitizer and
UndefinedBehaviorSanitizer passed the 15 registered tests and 42
additional box, Valencia and GRMHD checks.
