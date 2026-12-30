# Rotating GRMHD initial data

The `rotating_grmhd` example initializes the existing Cartesian Valencia GRMHD
and FO-CCZ4 state. It uses a uniform, open box with two Lobatto points per
direction per cell and evolves without equilibrium subtraction. The default
freezes the metric. Pass `--dynamic` to evolve FO-CCZ4 too. The cold stellar
EOS is $P=100\rho^2$ or BSk24 (`--bsk24`, thermal index 1.75). Units are
$G=c=M_\odot=\mu_0=1$. Fields absorb $1/\sqrt{4\pi}$ relative to Gaussian
units. The signed spin is about $+z$ in asymptotic coordinate time.

```sh
cmake --build build --target rotating_grmhd rotating_grmhd_tests
ctest --test-dir build -R '^(RotatingGRMHD|RotatingStar)\.' --output-on-failure
build/rotating_grmhd --omega=0.01509 --current=0.005 --cells=8 --time=0.01
build/rotating_grmhd --seed --moment=0.005 --floor=1e-9
build/rotating_grmhd --bsk24 --dynamic --cells=8 --time=0.01
```

For just the local solver, driver and tests, configure a standalone build
using `cmake -S tests/rotating_grmhd -B build-star -DCMAKE_BUILD_TYPE=Release`
with C++23 and an installed GTest. Build and run CTest in that directory.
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

### Longer runs

The one-step results cover $2.40\times10^{-5}$ rotations. A separate
test targeted three rotations with
`--cells=4 --time=1249.1422081867966 --report-steps=1500`. The default
current, the seed, and the default current with `--floor=1e-8` all
stopped early with `No physical GRMHD primitive state in the recovery bracket`.
The equatorial coordinate radius spans only 1.43 cells on that grid.
These runs do not identify whether the conserved state was inadmissible
or the recovery algorithm failed to find a solution.

### Test scope

The standalone CTest run includes seven hydro regression tests, six
magnetic tests and three driver checks. All five CTest entries passed
with GCC 13 in Release (`-O3 -DNDEBUG`) and Debug (`-Og -g1`, fatal
undefined-behavior sanitizer), using C++23, `-march=native`,
`-fno-fast-math -ffp-contract=off` and GoogleTest 1.17.0. The longer
runs above are separate from CTest.
