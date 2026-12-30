# Uniformly rotating relativistic stars

```sh
./build/octoII --run.problem=grhd_rotating_star --hydro.starOmega=0.02084 --output.interval=1
./build/octoII --run.problem=grhd_rotating_star --hydro.eos=bsk24 --hydro.starOmega=0.015
```

The angular velocity is signed, about the Cartesian $z$ axis, in radians
per unit of asymptotic coordinate time with $G=c=M_\odot=1$.
The default is 0.01509. The run uses the TOV box, mesh, time, atmosphere
and thermal-index defaults. The box must extend past the equator.
The initial data have no atmosphere until the existing Valencia limiter
applies its floors. The driver uses the rotating equilibrium as its
well-balanced reference and evolves both matter and FO-CCZ4 geometry.
The history in `grhd_rotating_star.csv` uses the TOV history columns.
The terminal reports the initial Komar mass, angular momentum, coordinate
surface radii and equatorial circumference divided by $2\pi$. Baryon
mass and the mesh constraint norms include the numerical atmosphere.

To sample the continuous interpolant, construct `tov::RotatingStar` from
[`rotating_star.hpp`](../include/rotating_star.hpp) once and call
`sample({x,y,z})` relative to the center. The result contains all 58
FO-CCZ4 fields, the rest density, pressure, total rest-frame energy
density and contravariant Eulerian velocity. The optional five-argument
constructor takes angular velocity, EOS, central rest density, radial
interval count and even mode count. Defaults are 384 intervals, 10 modes
and the canonical density of the selected TOV model. The solver accepts
32 to 8192 intervals and 2 to 24 modes. A finer grid is particularly
useful at a steep crust or close to mass shedding.

## Equations and discretization

[KEH and RNS](https://link.springer.com/article/10.12942/lrr-1998-8)
iterate the gravitational potentials and enthalpy, commonly prescribing
a coordinate axis ratio. Here the inputs are central enthalpy and spin.
The four elliptic equations are those of Bonazzola, Gourgoulhon, Salgado
and Marck as written in [Gourgoulhon, §§3.2 and 3.5](https://arxiv.org/pdf/1003.5015#page=36).
The metric in quasi-isotropic cylindrical coordinates is

$$
ds^2=-N^2dt^2+A^2(d\varpi^2+dz^2)+B^2\varpi^2(d\phi-\omega dt)^2.
$$

At each iteration $U=B\varpi(\Omega-\omega)/N$ and
$\log h=\log h_c+\log(N_c/N)-\frac12\log(1-U^2)$
give the matter from the same cold EOS as the TOV calculation.
Only the first zero of $\log h$ bounds
the connected fluid on a ray. The code advances the prescribed spin in
stages from a spherical seed. Failure to close the surface before the
light cylinder or to converge raises an exception. This solver targets
uniformly rotating spheroids below mass shedding. It does not trace a
Kepler limit or determine dynamical stability.

After factoring out $\varpi$ in the vector equations, the operators on
$\log N,\omega,NB-1,\log(NA)$ reduce to flat Laplacians in
$d=3,5,4,2$ dimensions respectively. Each source is projected on even
zonal harmonics with twice as many angles as retained modes per quadrant.
Odd dimensions use [Fejér's first rule, Eq. 5.1.40](https://jasoncantarella.com/downloads/Dahlquist-Bjorck-chapter-5.pdf#page=19)
in $\cos\theta$, even dimensions use weighted midpoint sums in $\theta$.
For the compactified radius $x=r/(r+r_{\rm TOV})$ each harmonic satisfies

$$
[x(1-x)]^2 u''+x(1-x)(d-1-2x)u'-\ell(\ell+d-2)u=r^2 S_\ell.
$$

Centered second differences give a tridiagonal system with a regular
center and flat infinity.
For frame dragging the linear solve uses $u=\omega/(1-x)^2$,
which vanishes linearly at infinity for the monopole. The final radial
interval evaluates $\omega$ in factored cubic form to retain the
[asymptotic behavior](https://link.springer.com/article/10.12942/lrr-2003-3)
$\omega\sim 2J/r^3$ even where $x$ rounds to one.

For the two-dimensional equation the
nonconstant cosine modes of $\log(NA)$ are evaluated relative to the
axis. Elementary flatness sets $\log(NA)_{\rm axis}=\log(NB)_{\rm axis}$.
Subtracting $\log(NB)$ **at the sampling angle** gives $\log(A/B)$.
I found no direct precedent for this particular way of fixing the
two-dimensional constant mode.
The reported iteration residual is the largest unmixed coefficient
change, with dragging scaled by the seed radius. It measures convergence
of the fixed point at that resolution. The field equations and integral
quantities have separate discretization errors.

Cubic Hermite interpolation in $x$ and differentiation of the angular
recurrence give the first-order fields. For $\chi=(-y,x,0)$,
$\beta^i=-\omega\chi^i$ and $v^i=(\Omega-\omega)\chi^i/N$ in the star.
Stationarity gives $K_{ij}=-B^2(\chi^i\partial_j\omega+
\chi^j\partial_i\omega)/(2N)$ in the Cartesian basis.
`fo_ccz4::fromAdm` constructs the conformal connection, extrinsic
curvature and derivative variables. Vacuum has zero fluid fields and
retains the exterior gravitational field.

## Verification

```sh
ctest --test-dir build -R '^(RotatingStar\.|Problems\.RotatingStar_)' --output-on-failure
```

The spherical tests solve the elliptic equations at $\Omega=0$ and
compare the fluid and all 58 geometry components against the independent
TOV integrator for both EOSs. At nonzero spin the tests also compare
Komar mass and angular momentum from the matter volume with the
vacuum fluxes on a sphere of coordinate radius 15. The constraints,
metric stationarity and stationary Valencia flux balance use Cartesian
finite differences **before** any well-balanced residual subtraction.
A zero drift in the balanced evolution alone would not test equilibrium.

The BU models use the rounded angular velocities in
[Stergioulas, Apostolatos & Font (2004), Table 1](https://arxiv.org/pdf/astro-ph/0312648#page=5).
N10sr uses $K e_c=0.4$ and length unit $\sqrt{K}$ in
[Nozawa et al. (1998), Table 2](https://arxiv.org/pdf/gr-qc/9804048#page=8).
Here $K=100$, $R_e$ is the circumferential equatorial radius, and
$r_p/r_e$ uses the coordinate surface radii.

| Model | $\Omega$ | $M$ | $R_e$ | $r_e$ | $r_p/r_e$ |
|---|---:|---:|---:|---:|---:|
| BU2 | 0.01509 | 1.46602 | 10.1052 | 8.55929 | 0.89998 |
| BU4 | 0.02084 | 1.54332 | 10.7767 | 9.13321 | 0.79996 |
| BU6 | 0.02452 | 1.62738 | 11.6946 | 9.94955 | 0.69987 |
| N10sr | 0.01260 | 1.65261 | 7.81381 | — | 0.97188 |

These are computed values at 384 radial intervals and 12 even modes
(10 for N10sr). N10sr gives $J=0.42345$. For the BU models the tests
compare $M$ and $R_e$ with the more precise values from
[Iosif, Table 2](https://www.astro.auth.gr/documents/diplomas_MSc/Iosif_Msc_Thesis_summary_en.pdf#page=5)
at the same nominal axis ratios. BU2 has $\Omega=0.01508$ in that table.
The tolerances allow for the last quoted digit of the imposed spin.

There is a **0.24% discrepancy** in the BU2 coordinate radius with
the tabulated RNS value 8.58. Refining to 768 intervals and 16 modes
gives 8.55944. [Bucciantini & Del Zanna, Table 1](https://www.aanda.org/articles/aa/pdf/2011/04/aa15945-10.pdf#page=11)
report 8.58 for RNS and 8.56 for XNS in the conformally flat approximation.
We use the 0.02 spread plus 0.005 for rounding as the comparison bound
on this one coordinate quantity. The spread is not a numerical error
estimate. The same mass, circumferential radius, axis ratio and Komar
tests apply throughout the sequence.

### Pointwise convergence

At $\Omega=0.02084$ the tests sample $(1.2,-2.8,0.7)$, $(5,4,1)$
and $(-10,3,4)$ in the initial data. The table gives the largest
absolute component over those points for the Hamiltonian constraint,
momentum constraint and stationary Euler residual (all five equations).
The Cartesian difference step is $7.68/n$ for $n$ radial intervals.

| EOS | Intervals | Modes | Hamiltonian | Momentum | Euler |
|---|---:|---:|---:|---:|---:|
| Polytrope | 96 | 5 | 1.22e-5 | 2.47e-6 | 1.91e-8 |
| Polytrope | 192 | 8 | 3.89e-6 | 6.27e-7 | 4.81e-9 |
| Polytrope | 384 | 12 | 7.58e-7 | 1.55e-7 | 1.20e-9 |
| Polytrope | 768 | 16 | 2.31e-7 | 3.92e-8 | 3.00e-10 |
| BSk24 | 96 | 5 | 1.99e-3 | 1.79e-4 | 1.37e-7 |
| BSk24 | 192 | 8 | 2.11e-4 | 2.64e-5 | 2.68e-8 |
| BSk24 | 384 | 12 | 1.42e-4 | 1.08e-5 | 1.42e-9 |
| BSk24 | 768 | 16 | 7.86e-6 | 4.23e-7 | 2.97e-9 |

The BSk24 residuals are less regular under refinement. In particular
the Euler residual rises on the last refinement. These point samples
do not establish a global order of accuracy through the stellar surface.
The mesh norms reported by the driver include the atmosphere and the DG
projection and have different error contributions.
