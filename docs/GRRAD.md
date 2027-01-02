# General relativistic radiation

Build `grrad` for a local CPU example and `grrad_tests` for the core numerical checks. The full Compton and pair adapter tests share the existing collision objects in `octoII_tests`.
The local C++ interfaces consume the same FO-CCZ4 geometry and densitized gas
variables as Valencia. They do not require an HPX locality or own the mesh.
All lengths, temperatures, inverse lengths and time intervals must be in a
consistent code system with $G=c=1$. A reduced light speed would change the
null cone and is not used here.

```sh
cmake --build build --target grrad grrad_tests
./build/grrad m1 64 0.1 m1.csv
./build/grrad p3 32 0.05 p3.csv
./build/grrad groups_m4 16 0.04 groups.csv
./build/grrad fld 64 0.1 fld.csv
./build/grrad packet 128 1 ray.csv
ctest --test-dir build -R '^GrRad' --output-on-failure
```

Arguments are the mode, cell count, final coordinate time and optional CSV.
The driver uses a unit periodic box, a sinusoidal lapse and a varying proper
cell width. This prescribed geometry exercises the sources without claiming
to solve the Einstein constraints. The library also accepts nonzero shifts,
off-diagonal spatial metrics and time-dependent geometry.

| Mode | Evolved fields and matter model |
| --- | --- |
| `m0` | Trapped radiation with prescribed fluid velocity and comoving isotropic pressure |
| `m1` | Levermore closure. Valencia gas transport and implicit absorption, emission and coherent scattering |
| `m2`, `m3`, `m4` | Gray entropy closure, Valencia gas and explicit projected interactions |
| `p0` | Isotropic in the Eulerian frame, with zero flux in that frame |
| `p1` through `p8` | Real spherical harmonics, Valencia gas and explicit projected interactions |
| `groups_` followed by a moment mode | Three collisionless Eulerian bands with gravitational and angular transport. See the spectral interface for collisions |
| `fld` | Flux-limited diffusion in a stationary fluid, conservative in the timelike Killing energy |
| `mcfld` | Diffusive reservoir coupled to a moving packet layer across a planar interface |
| `packet` | A single null ray. The output compares the Eulerian photon frequency with its conserved Killing energy |

The moment profiles report Eulerian orthonormal components. `band` is zero-based.
The summary energy is the integral of Eulerian energy over proper volume
(except in packet mode). In curved spacetime this integral generally varies
even without interactions. The examples use first-order periodic finite
volumes. They are small integration cases, not replacements for existing
benchmark input files.

## Frame, closure and source conventions

The metric signature is $(-,+,+,+)$, with
$K_{ij}=-\mathcal L_n\gamma_{ij}/2$. The lower triangular factor $L$ of
$\gamma=LL^T$ maps an orthonormal vector to a coordinate covector. See
[grrad.hpp](../include/grrad.hpp) for the four conversions. The FO-CCZ4
conversion uses the physical determinant even at unprojected stages.
`boost(m,v)` is an active boost, so the fluid sees `boost(m,-v)`. Velocities
in `Material` are local components. Valencia primitives have coordinate
components. Use `frame.toLocal` when crossing this boundary.

The first four conserved variables in each band are
$\sqrt\gamma(E,F_i)$. The energy flux in direction $k$ is
$\sqrt\gamma(\alpha F^k-\beta^k E)$ and the momentum flux is
$\sqrt\gamma(\alpha P^k{}_i-\beta^k F_i)$. The geometric rates are

$$
\begin{aligned}
 S_E&=\sqrt\gamma(\alpha K_{ij}P^{ij}-F^i\partial_i\alpha),\\
 S_i&=\sqrt\gamma(-E\partial_i\alpha+F_j\partial_i\beta^j+
           \tfrac12\alpha P^{jk}\partial_i\gamma_{jk}).
\end{aligned}
$$

These are the conservative equations used by
[Radice et al.](https://academic.oup.com/mnras/article/512/1/1499/6542449).
Radiation contributes its actual anisotropic stress to the FO-CCZ4 sources
through `addMatter`. The stress trace of massless radiation is $E$.

`Transport::pack` and `unpack` convert between this layout and the local
angular basis. Higher fields are the densitized orthonormal moments. The
linear expansion uses OctoII's Cartesian real-harmonic normalization.
The nonlinear basis contains the independent monomials through rank $N$,
eliminating $n_z^2=1-n_x^2-n_y^2$. Orient a slab along x and use a one-cell
extent on both transverse axes to preserve all three angular components.
Slab $P_l$ coefficients about x are integrals against $P_l(n_x)$, not the
Cartesian harmonic slots. The entropy solve uses positive fixed quadrature
and the gray exponent $-4$ as in
[Monreal and Frank](https://arxiv.org/abs/0812.3063). Use more latitudes
for beamed fields. A single delta beam can be evaluated off the angular
grid. Finite angular quadrature can exclude other near-boundary states.
PN is a signed expansion and does not guarantee positive intensity.

Let $\ell^i=(L^{-T}n)^i$ with $n$ a unit direction in the triad, and $p_i$
the coordinate photon momentum. Hamilton's equations for
$-p_t=\alpha\nu-\beta^ip_i$ give

$$
 \dot x^i=\alpha\ell^i-\beta^i,\qquad
 Q=\frac{\dot\nu}{\nu}=\alpha K_{ij}\ell^i\ell^j-\ell^i\partial_i\alpha.
$$

Differentiate $p=\nu L n$ along the ray using the ADM metric evolution
to obtain $\dot n$. The angular contribution for any higher basis
function $m(n)$ is the integral of
$\sqrt\gamma I(m Q+\nabla_n m\cdot\dot n)$.
This retains bending as well as redshift on time-dependent slices.
See [White et al.](https://arxiv.org/abs/2302.04283) and
[Zhu et al., Eqs. 30–46](https://arxiv.org/abs/2608.22020).
The analytic first four balances avoid cancellation between the derivatives
of the frame and the angular projection.

## Integrating a step

* Construct one [Transport](../include/grrad_transport.hpp) per worker. The
  constructor takes the angular degree, a Boolean selecting PN, and the
  number of polar ordinates. Use `isotropic`, `beam`, `pack`, or `packSlab`
  to initialize each band. `packSlab` accepts axial powers for Mn and
  Legendre moments about the local x-axis for PN. The reverse projection
  discards non-axisymmetric information.
* `evaluate` gives the source and all three physical fluxes at a point.
  `advance` takes a periodic finite-volume step. X varies fastest among the
  cells. Group index then field index vary faster. Pass the stage geometry
  or broadcast a uniform metric. A [Rusanov flux](https://docs.mfem.org/html/classmfem_1_1RusanovFlux.html)
  uses a shared coordinate light-cone bound for systems. For the linear
  scalar laws M0 and P0 it uses the maximum of $|\alpha F^i/E-\beta^i|$,
  avoiding dissipation at rest in zero shift. The code checks the spatial and spectral
  transport CFL. Explicit interactions, geometric sources and realizability
  can require a smaller step. Discard trial output on failure.
* [Nodal](../include/grrad_dg.hpp) supplies the spatial residual at the stage
  time on elements with one to four Lobatto nodes along each axis. The
  strong form scatters the differentiation columns and the two endpoint
  corrections while the local closure is available. One node gives the
  finite-volume formula. See [Teukolsky (2016)](https://arxiv.org/abs/1510.01190).
  The caller owns time integration and any limiting. Curved spacetime
  refers to the metric, and the coordinate cells themselves are Cartesian.
* `advanceCoupled` advances the gray moment field, Valencia gas and
  optionally FO-CCZ4 together. With `fixedMetric=false` the gravity step
  uses the first-order path fluctuations, stress of both components, and
  algebraic projection. Supply consistent initial spacetime data. The
  scalar approximations lack an independent dipole, so they require a
  prescribed fluid and do not provide a closed momentum evolution.
* `exchange` supports either Valencia GRHD or GRMHD at fixed metric.
  The implicit M1 solve eliminates the gas variables by conservation,
  recovers physical primitives at each trial and rejects a failed solve
  without changing either input. The thermal law in this interface uses
  $T=p/\rho$ and $B=aT^4$. The scalar opacities are per proper length.
  The comoving gain into radiation is $(\kappa_a(B-J),-(\kappa_a+\kappa_s)H)$.
  Transform this four-vector back, multiply by $\alpha\sqrt\gamma$ and
  subtract the same four increments from the gas. For higher moments the
  explicit extinction includes the Doppler factor $W(1-v\cdot n)$, while
  isotropic emission and coherent scattering are quadrature integrals in
  the material frame. See [Sądowski et al.](https://arxiv.org/abs/1212.5050).
* [Spectral transport](GRRAD_SPECTRUM.md) uses the positive and
  negative projections of $Q$ separately for upwinding. The same edge
  contribution is removed from one group and added to the next. The
  moment-integrated $mQ$ source remains. Apply the frequency-dependent
  collision step separately in the local orthonormal frame. Gas and
  spectral data must use the same units and the full relativistic
  collision kernel. For M1–M4, `advanceSpectral` combines these steps for
  a gamma-law fluid without pairs. A gray calculation has no frequency
  boundary flux.
* [Diffusion and packets](GRRAD_DIFFUSION.md) use proper distances
  and the fluid tetrad. The dedicated [implicit diffusion solver](../include/grrad_fld.hpp)
  is for stationary material, zero shift and static orthogonal coordinates.
  Its backward Euler step freezes the limiter and advances
  $Y=\alpha^4 J$ in the conservative equation for
  $\sqrt\gamma\,Y/\alpha^3$. Paired face contributions give a symmetric
  positive system solved by diagonally preconditioned conjugate gradients.
  For general motion and geometry, supply the spacetime gradient of $J$,
  the fluid acceleration and the spatially projected velocity gradient to
  the comoving diffusion routines. The flux limiter bounds the comoving
  flux, while the underlying diffusion approximation remains parabolic.
  See [Coughlin and Begelman](https://arxiv.org/abs/1410.2892),
  [Rahman et al.](https://arxiv.org/abs/1901.10523) and
  [Foucart](https://arxiv.org/abs/1708.08452). The moving hybrid interface
  is an adaptation of OctoII's half-range current matching.

## Verification and scope

`GrRadDiffusion.CircularPhotonOrbitsInCartesianKerrSchild` uses the analytic
equatorial photon orbits of [Cardoso et al., Eqs. (79)–(81)](https://arxiv.org/pdf/0812.1806#page=7).
For spin 0 and 0.8 it checks both directions, the initial coordinate velocity
and momentum derivative, and the position after a quarter orbit. The
Kerr–Schild Cartesian radius is $\sqrt{r^2+a^2}$ in the equatorial plane.
Each refinement from 32 to 64 to 128 steps must reduce the relative
position error by a factor greater than 3.7.

A separate smooth-field check uses `grrad packet N 1 ray.csv`. At
$N=16,32,64,128$ the maximum fractional drift of the Killing energy
relative to its initial value was $4.69\times10^{-5}$, $1.18\times10^{-5}$,
$2.97\times10^{-6}$ and $7.43\times10^{-7}$, respectively.

Use the [distributed and CUDA guide](GRRAD_PARALLEL.md) for the HPX
execution layer, accelerator coverage, process layout and tests. The
standalone driver remains a serial reference. Existing Newtonian problem
names keep their own units, approximations and defaults.
