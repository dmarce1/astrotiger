# Relativistic gray diffusion and packet transport

[grrad_diffusion.hpp](../include/grrad_diffusion.hpp) uses the same ADM data,
Eulerian orthonormal frame and geometrized units as [grrad.hpp](../include/grrad.hpp).
A material velocity is a three-velocity measured by the normal observer.
Extinctions are inverse proper lengths. The routines take ordinary physical
energy densities and include the metric volume element only where indicated.

## Diffusion and FLD

Let J, H and P be fluid-frame radiation moments. The gray diffusion driving
term in that frame is the spatial projection of

$$
q_\mu = \partial_\mu J + 4J a_\mu, \qquad
a_\mu=u^\nu \nabla_\nu u_\mu .
$$

This is the heat-flux part of [Coughlin and Begelman, equation 37](https://arxiv.org/pdf/1410.2892#page=7).
For a static atmosphere with zero shift the gradient is
$\alpha^{-4}\partial_i(\alpha^4J)$. Radiation with $T\alpha$ constant
therefore has zero diffusion current. The coefficient four applies to
frequency-integrated energy. A spectral density or photon count follows
a different law.

`diffusion` transforms the spatial and normal derivatives to the fluid
frame and returns all Eulerian moments. Set `limited=false` for
$H=-q/(3\kappa_t)$ and isotropic pressure. The routine rejects a flux
that violates the pressure covariance bound. The default FLD mode uses
$R=|q|/(\kappa_t J)$ and

$$
\lambda = \frac{2+R}{6+3R+R^2},\quad
H = -J\lambda R\hat q,\quad \chi = \lambda+(\lambda R)^2,\quad
P^{ab}=\frac J2[(1-\chi)\delta^{ab}+(3\chi-1)\hat q^a\hat q^b].
$$

This extends the flux and pressure prescription of
[Rahman et al., equations 30–35 and Appendix C](https://arxiv.org/pdf/1901.10523)
to the projected gray driving term above. The limiter acts on the full
vector magnitude. Zero opacity with a nonzero driving term gives a free
beam. A vanishing driving term gives isotropic pressure. Limiting the flux
does not make a diffusion equation hyperbolic.

For a moving fluid, `gradient.spatial` holds the coordinate covector
$\partial_i J$, `gradient.normal` holds
$(\partial_t J-\beta^i\partial_iJ)/\alpha$ and `gradient.acceleration`
holds the three components of the proper fluid acceleration in its rest
triad. The caller supplies these data from the fluid solution and a time
predictor or iterate. `stationaryGradient` is for $u=n$, where the normal
derivative drops out. Use `frame.flux(m, axis)`, `frame.geometry(m)` and
`interaction(m, matter)` for the Eulerian tensor equations.

For a scalar finite-volume update, `diffusionBalance` forms the densitized
density and coordinate flux of $C^\mu=Ju^\mu+H^\mu=-T^{\mu\nu}u_\nu$.
The projected energy equation is

$$
\partial_\mu(\alpha\sqrt\gamma C^\mu)=
\alpha\sqrt\gamma [\kappa_a(J_\mathrm{eq}-J)
-H^a a_a-P^{ab}\nabla_a u_b].
$$

Its comoving energy balance follows [Rahman et al., equation 28](https://arxiv.org/pdf/1901.10523#page=5)
after integration over frequency. Supply the spatial velocity derivative
in the comoving orthonormal frame for the pressure work. For a normal
observer this derivative is the negative extrinsic curvature projected
onto the orthonormal axes. Difference one common `flux` per face using
coordinate cell widths. Pass the divergence to `advanceDiffusion` with
the end density per unit J, $\sqrt\gamma W(1+v\cdot H/J)$.
The update treats thermal relaxation implicitly and the supplied work
and fluxes explicitly. A first-order caller may freeze the reduced flux
at the old state or use zero reduced flux in an empty cell. The caller
must still observe the diffusion step bound or perform a coupled implicit
flux solve. A negative trial J raises an exception.

### Static implicit interior

For a static zero-shift metric and gas at rest, `advanceStaticDiffusion`
solves the ordinary diffusion equation along a uniform coordinate line
with closed ends. Take $X=\alpha^4J$. The conserved Killing energy per
coordinate volume is $\sqrt\gamma\alpha J$, the flux is
$-\sqrt\gamma\gamma^{ii}\partial_i X/(3\kappa_t\alpha^2)$, and the source is
$\sqrt\gamma\alpha^2\kappa_a(J_\mathrm{eq}-J)$. The two half-cell resistances
add at each face. Constant X is exactly balanced in the continuum and
to roundoff in the discretization. The backward Euler tridiagonal solve
stores two doubles per cell and uses row sums to avoid subtracting
nearly equal large diagonal terms. This uses the static redshifted
energy balance and implicit line approach reviewed by
[Magnetic, thermal and rotational evolution of isolated neutron stars, section 2.3](https://link.springer.com/article/10.1007/s41115-019-0006-7).
Apply a packet interface step separately to a boundary cell.

## Photon transport and material exchange

A packet carries a position and an integrated spatial momentum covector.
It follows the null Hamiltonian
$-p_t=\alpha\sqrt{\gamma^{ij}p_ip_j}-\beta^ip_i$.
`packetRates` computes Hamilton's equations and the path increment
$d\ell'=\alpha W(1-v\cdot n)dt$, with $n$ the Eulerian ray direction.
These are the geodesic and opacity relations in
[Foucart, equations 24–26](https://arxiv.org/pdf/1708.08452#page=6).

`advancePacket` samples a smooth metric through a callback, advances with
explicit midpoint integration and stops at the first sampled scattering
depth or the segment end. Absorption continuously attenuates the weight.
Scattering redraws an isotropic comoving direction at unchanged fluid-frame
photon energy. `deposited` is the integrated matter gain in the Eulerian
frame at the endpoint. Discard a fully attenuated packet with zero
momentum. A caller crossing into a new material should split the segment
and continue from the crossing. The medium is uniform in the local triad
during a segment. Position, momentum and optical depth use midpoint
quadrature, while the integrated absorption recoil is assigned at the end.

`implicitMaterial` implements the gray proper-time Fleck factor of
[Roth et al., equations 41–44](https://arxiv.org/pdf/2206.01760#page=9).
For $b=\partial J_\mathrm{eq}/\partial e_\mathrm{gas}$ at fixed density,
$f=[1+\theta b\kappa_a\alpha\Delta t/W]^{-1}$.
Use the returned material for both propagation and emission in that step.
Its effective absorption is $f\kappa_a$ and the remainder becomes isotropic
elastic scattering. `emitPacket` samples comoving energy
$\alpha\sqrt\gamma\,\kappa_a J_\mathrm{eq}\,\Delta V\Delta t$
using a coordinate four-volume. Divide the four-volume among samples when
emitting multiple packets. The returned recoil is the opposite of the
emitted four-momentum.

## Coupling a thick cell and streaming packets

The planar `HybridFace` match extends the [existing MCFLD half currents](../include/mcfld/moving_interface.hpp).
[Densmore](https://doi.org/10.1016/j.anucene.2005.11.007) compares
transport–diffusion interface prescriptions.
[Wollaeger et al.](https://arxiv.org/abs/1306.5700) include moving media
in a semi-relativistic scheme. I found no published match identical to
this particular shifted-face construction.

For an outward unit spatial normal $m$ and signed normal shift
$s=\beta^i m_i/\alpha$, boost the face covector $(-s,m)$ to the fluid
frame. Its contraction with a comoving unit-energy photon is $b+a\mu$,
where $b=W(v\cdot m-s)$ and $a=\sqrt{1-s^2+b^2}$. The half currents per J
are $j_\pm=(a\pm b)^2/(4a)$. Sample the outgoing cosine above $-b/a$
with probability density proportional to $b+a\mu$. The normal thickness
of a coordinate cell on the comoving slice is
$\Delta x/(a\sqrt{\gamma^{ii}})$ for axis $i$.
With optical thickness $\tau$ across this distance, let
$k=2a/(3\tau)$ and $D=k+j_++j_--\min(b,0)$. The accepted fraction
and outgoing leakage current per J are

$$
p=2[k-\min(b,0)]/D,\qquad
q=(j_++j_-)[k+\max(b,0)]/D.
$$

Then $q-pj_-=b$ gives the net advective current for isotropic equilibrium.
At rest in Minkowski space $p=8/(3\tau+4)$ and $q=p/4$.
The constructor rejects a non-timelike face or inadmissible probability.
Use packet transport on such a face. The supplied frame must outlive the face.

`admit` deposits the accepted comoving energy into the thick cell and
reflects the remainder. `release` creates an outgoing packet and decreases
the reservoir by its proper energy. The thick cell stores comoving J.
On a slice with proper volume V the integrated four-momentum of an
isotropic reservoir is $VJ(4W^2-1,4W^2v)/3$, whose negative contraction
with the fluid four-velocity is $VWJ$. Both operations return the matter
recoil required for exact local four-momentum balance under this closure.

`advanceHybrid` performs one explicit interface step. It samples a leakage
time, transports the emitted packet and incoming census, locates crossings
along their midpoint paths, and continues reflected packets until step
end. Setting `layer.emittingWidth` samples one additional thermal emission
from that width of streaming material next to the face. Opacity and
velocity are uniform on each side. A deposition callback receives each
event in its own local triad. Keep callbacks staged if a rejected step
must be replayed. The random engine also advances during a trial.

The driver describes one plane-parallel interface and a uniform streaming
half-space. Apply the supplied diffusion and thermal updates separately
to the reservoir. Hold the reservoir geometry and velocity fixed within
an interface split. In a varying background take sufficiently short
steps to resolve metric variation and ray turning points. This interface
driver does not include the multidimensional mesh, cut cells, coupled
interface replay or hydrodynamic predictor of the original
[MCFLD application](MCFLD.md).

## CUDA packet transport and closure batches

[grrad_cuda_packets.hpp](../include/grrad_cuda_packets.hpp) exposes
`grrad::gpu::advancePacket` and `grrad::gpu::advanceHybrid` with the serial
signatures. The driver selects these entry points for the CUDA packet
and hybrid runs. `advancePackets` accepts independent scattering optical
depths and direction samples, and returns one event per packet.
`diffusionBatch` computes moving-fluid FLD or ordinary diffusion closures
for one shared metric or one frame per point. Each call uses the current
CUDA device. Host staging is bounded to 1024 inputs per batch.

[GPUmonty](https://arxiv.org/abs/2602.13198) offloads geodesic tracking
and scattering as separate packet kernels. This implementation also runs
the initial and midpoint geodesic stages on the device. Host callbacks
sample arbitrary spacetime data at the resulting positions. Scattering
clocks that require shorter steps are regrouped for the next stage.
CUDA kernels update the attenuated packet, boost isotropic scattering,
and handle diffusion-face transfer, reflection and recoil. The host
computes face coefficients, creates thermal sources, locates crossings
and delivers the deposition callbacks.

A hybrid step predicts full trajectories for consecutive census packets
in batches. The prediction uses no random numbers. Finishing events in
census order preserves the serial random sequence, including the extra
draws required after reflection or scattering. The metric callback must
be a pure function of time and position. Small runs and frequent crossings
can require many small launches. This is a compatibility path for a
host-defined metric and an ordered census.

The CUDA kernels retain explicit fused multiply-adds in the trajectory
updates and avoid implicit contraction elsewhere. Sampled trigonometric
functions and attenuation exponentials run on the host to preserve the
serial math-library choices. See the [CUDA floating-point guide](https://docs.nvidia.com/cuda/cuda-programming-guide/05-appendices/mathematical-functions.html).
[GrRadCudaPackets](../tests/test_grrad_cuda_packets.cpp) checks exact equality
against serial results, including the random engine state and event log.
The tests skip when no usable device is available.
