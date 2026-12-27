# Relativistic positronium and lepton transport

The full multigroup solver uses the same source operator for M1, M2, M3
and M4. [Runtime settings and examples](../README.md#positronium-inverse-absorption-and-kinetic-compton-scattering)
describe how to activate each process. Energies below are in electron
rest energies and momenta in $m_e c$.

## Relativistic radial states

The relativistic switch selects the ordinary regular branch of the
equal-mass **central vector Coulomb** equation. We use
[Crater et al., §3.3](https://arxiv.org/pdf/1403.6466#page=14)
and [Yoon and Wong, Eqs. 9–20](https://arxiv.org/pdf/nucl-th/0412019#page=4).
For invariant mass $W$, let $b^2=W^2/4-1$ and
$\epsilon(W)=W/2-1/W$. Both the discrete and scattering radial
functions satisfy

$$
u''+\left[b^2+\frac{2\alpha\epsilon(W)}{r}
 -\frac{\ell(\ell+1)-\alpha^2}{r^2}\right]u=0.
$$

This equation retains the energy dependence and the quadratic potential
without a velocity expansion. It is the singlet radial equation of that
constraint model. Both unresolved spin channels use the same central
potential. Their hard amplitudes and annihilation rates distinguish spin.
Triplet tensor forces, S–D mixing, hyperfine and radiative splittings
and retardation in the potential are outside this model. The [full
coupled spin equations](https://arxiv.org/pdf/1203.0687#page=7)
contain additional terms.

For an orbital $\ell$ define $\lambda_\ell=\sqrt{(\ell+1/2)^2-\alpha^2}-1/2$,
$j=n-\ell-1$, $N=j+\lambda_\ell+1$ and $D=\sqrt{N^2+\alpha^2}$.
The [spectrum](../include/positronium_levels.hpp) uses

$$
 M^2=2(1+N/D),\qquad
 \kappa^2=\frac{\alpha^2}{2D(D+N)},\qquad
 B=\frac{4\kappa^2}{2+M}.
$$

Here $\kappa N=\alpha\epsilon(M)$ and $B=2-M$. The rational forms
avoid subtracting two nearly equal rest energies. Population masses in
the initial data, gas inversion and photon sources use this same $M$.

The [radial solver](../src/ps_radial.hpp) evaluates the reduced function
$u=rR$, with $x=2\kappa r$, $\lambda=\lambda_\ell$,

$$
 u_{n\ell}=Z_b
 \sqrt{\frac{\kappa j!}{N\Gamma(j+2\lambda+2)}}
 x^{\lambda+1}e^{-x/2}L_j^{2\lambda+1}(x).
$$

Because the potential depends on $b^2$, use the
[divided-difference scalar product, Eqs. 6–8](https://arxiv.org/pdf/quant-ph/0309157#page=4).
For states of masses $W_1,W_2$ the weight is $1+C/r$ where
$C=4\alpha(1+2/(W_1W_2))/(W_1+W_2)$. Thus
$Z_b=[1+C(M,M)\kappa/N]^{-1/2}$. The tests integrate the diagonal and
off-diagonal scalar products. For cascades, integrate
$u_f(r)[r+C(M_i,M_f)]u_i(r)$ analytically term by term and use the
recoil photon energy cubed in the [electric dipole rate](https://arxiv.org/pdf/2304.00113#page=49).
The observed 1S lifetimes set the annihilation scale. Excited S-state
rates use the ratio of squared leading coefficients of the regular
radial powers. This avoids taking a divergent point value.

### Threshold continuum

For $W=2\sqrt{1+q^2}$ put $a=\alpha\epsilon(W)$ and $\zeta=a/q$.
For each allowed $L=\ell\pm1\ge0$ use $\nu=\lambda_L$ and the
[regular Coulomb function](https://dlmf.nist.gov/33.2#E4) with
[real angular degree](https://dlmf.nist.gov/33.13). The signed dipoles are

$$
 D_L=\int_0^\infty u_{n\ell}(r)[r+C(M,W)]
       F_\nu(-\zeta,qr)\frac{dr}{\sqrt q}.
$$

The [zero-momentum limit](https://dlmf.nist.gov/33.10#E7) of the
continuum factor is $\sqrt{\pi r}\,J_{2\nu+1}(2\sqrt{\alpha r})$.
In the interaction region the two partial waves interfere with phase
$\delta_L=\arg\Gamma(\nu+1-i\zeta)+(L-\nu)\pi/2$.
A shifted [Stirling expansion](https://dlmf.nist.gov/5.11#E1)
cancels the large exponential in the continuum normalization and
removes a common phase before taking the difference.

Each Laguerre term reduces by the
[Kummer Laplace transform](https://dlmf.nist.gov/13.10#E3) to
$\Gamma(s)Y_s/\rho^s$, with $\rho^2=\kappa^2+q^2$,
$\theta=\arctan(q/\kappa)$, $c=2\nu+2$ and

$$
 Y_s=e^{-is\theta}{}_2F_1(\nu+1+i\zeta,s;c;1-e^{-2i\theta}).
$$

We evaluate the real series for $e^{2\zeta\theta t}Y_s(\theta t)$
at $t=1$ starting with $s=c+(\lambda-\ell)-(\nu-L)$.
Its differential equation uses the
[series for $x\cot x$](https://dlmf.nist.gov/4.19#E6), whose nearest
pole is at $\pi$. A derivative gives the next moment. Subsequent terms use

$$
 sY_{s+1}=[(2s-c)\cos\theta-2a/\rho]Y_s-(s-c)Y_{s-1}.
$$

The finite product $\zeta\theta$ is evaluated as
$(a/\rho)/\mathrm{sinc}(\theta)$ even at zero momentum. The
[quadrature fixtures](../tests/test_pairs.cpp) independently integrate
both the length and current terms for all nine allowed partial waves
at $q=0,0.001,0.005$.

With the spin probability applied by the caller, the dipole contribution
to $qv_M\sigma/\sigma_T$ is $2k^3[\ell D_-^2+(\ell+1)D_+^2]/\alpha$,
where $k=(q^2+\kappa^2)/\sqrt{1+q^2}$. The polar distribution uses
[Cooper–Zare interference](https://doi.org/10.1063/1.1668742).
The total angular probability on each direction quadrature is unity.
The test of inverse rates uses the COM photon energy and the recoil
threshold separately, including exactly at zero relative speed.

## Orbital projection

The incoming and outgoing free particles, the recoil and the constituent
spinors in the hard amplitude use relativistic kinematics. The projection
keeps finite relative momentum in all eight tree diagrams before taking
the spin sum. We use the bound mass to fix this momentum, as in
[Chen and Ma, Eqs. 6–10 and 54](https://arxiv.org/pdf/2005.08786#page=2).
For a state below threshold the relative momentum squared is negative.
This is consistent with the regulated Coulomb matrix element in
[Bodwin et al., Appendix A](https://arxiv.org/pdf/hep-ph/0603186#page=17).
[Li et al.](https://arxiv.org/pdf/1909.03554#page=16) discuss
angular projection of finite-momentum amplitudes for S and P waves.
Here we apply the same principle to the rank-two symmetric trace-free D wave.

The zero-relative-momentum checks use [Colpani Serri et al., Eqs. 7.7–7.8](https://arxiv.org/pdf/2510.26773#page=45).
For P the spin sums reproduce the massive lepton results of
[Maxia et al., Eqs. 6.3–6.6](https://arxiv.org/pdf/2607.26739#page=43)
with equal masses. For D we apply the orbital projection in
[Eqs. 10–11 of hep-ph/9701249](https://arxiv.org/pdf/hep-ph/9701249#page=6)
to the full radiative Bhabha amplitude. No published independent
equal-mass D-state cross section was found. The following conventions
specify how to reproduce the coefficients in
[ps_continuum.hpp](../src/ps_continuum.hpp).

Use metric $(+,-,-,-)$, $r=\sqrt{1+q^2}$, $b=q/r$, $x=b^2$,
and $\mu$ the cosine of the incoming electron and photon in the pair
center of momentum. Set $A,B=1\mp b\mu$, $h=q\sqrt{1-\mu^2}$.
In the outgoing atom rest frame, let the internal electron momentum be
$\mathbf p$, $e=\sqrt{1+\mathbf p^2}$, and $\omega=(q^2-\mathbf p^2)/e$.
Choose

$$
\begin{aligned}
 k &= \omega(1,0,0,1),\\
 p_1 &= (e+\omega B/2,h,0,\omega B/2+eb\mu),\\
 p_2 &= (e+\omega A/2,-h,0,\omega A/2-eb\mu),\\
 p_3 &= (e,\mathbf p),\qquad p_4=(e,-\mathbf p).
\end{aligned}
$$

With $N=I$ for the singlet or one Pauli matrix for each triplet spin
component and $L=\boldsymbol\sigma\cdot\mathbf p/(e+1)$, define

$$
 P=\frac{e+1}{2}
 \begin{pmatrix}-LN&LNL\\N&-NL\end{pmatrix},\quad
 H(P)=\gamma_\nu P\gamma^\nu,\quad T(P)=\gamma_\nu\mathrm{Tr}(P\gamma^\nu).
$$

For each real transverse polarization $\epsilon$, write
$K=\not{k}\not{\epsilon}/\omega$, $R=K+2h\epsilon_x/\omega$,
$J=K+2\mathbf p\cdot\boldsymbol\epsilon/\omega$,
$d_1=2(p_1\cdot p_3-1)$ and $d_2=2(p_2\cdot p_4-1)$. Up to a
common normalization the eight diagrams give

$$
\begin{aligned}
 M={}& [T(P)/(4e^2)+H(P)/d_2]R/(2eA)
        +R[T(P)/(4e^2)+H(P)/d_1]/(2eB)\\
     &-[T(PJ)/(4r^2)+H(PJ)/d_2]/[2(e-p_z)]
        -[T(JP)/(4r^2)+H(JP)/d_1]/[2(e+p_z)].
\end{aligned}
$$

For the zero-binding limit, differentiate before evaluating at zero internal
momentum. Use $D_i=\partial_i M$ for P and
$D_{ij}=\partial_i\partial_j M-\delta_{ij}\nabla^2M/3$ for D.
Terms proportional to $\mathbf p^2$ drop out of both projections.
Sum the following trace over all Cartesian indices of $D$, photon
polarizations and the selected spin multiplet.

$$
 \frac{df_\ell}{d\mu}=\frac{b^6}{8}\sum
 \mathrm{Tr}\!\left[(\not{p}_2-1)D(\not{p}_1+1)
                     \gamma^0 D^\dagger\gamma^0\right].
$$

Define $G_1=x f_1$ and $G_2=3x^2 f_2$, integrating over $-1\le\mu\le1$.
The singlet and triplet threshold limits are $(16,48)$ for P and
$(1280/3,1280)$ for D. The code evaluates $(1-x\mu^2)dG_\ell/d\mu$
in bounded arguments and integrates the normalized angular law in
$\operatorname{atanh}(b\mu)$. [Tests](../tests/test_pairs.cpp) compare
pointwise and integrated results against spinor differentiation and
independently integrate the angular kernel.

## Finite-momentum spin and orbital projection

For the level binding energy $B=2-M$, set $e=1-B/2$ and
$\mathbf p=z\mathbf n$ with $z=i\kappa$, $\kappa^2=B(1-B/4)$.
The constituents have total energy $2e$ and each satisfies the mass-shell
identity. The [projector](../src/ps_projection.hpp) retains this $e$
and $\mathbf p$ throughout $P,H,T,J,R$ and all propagators. With brackets
denoting the average over directions $\mathbf n$, replace the zero-momentum
amplitude and its derivatives by

$$
 S=\langle M\rangle,\quad
 P_i=\frac{3}{z}\langle n_iM\rangle,\quad
 D_{ij}=\frac{15}{z^2}\langle(n_in_j-\delta_{ij}/3)M\rangle .
$$

The angular integrals act on amplitudes before the square. The external
state normalization contributes $1/e$ to the intensity.

To retain precision as $\kappa$ decreases, split each propagator into
$C+zO+z^2Q$ with $O,Q$ even in $z$. For $1/(a+bz)$ these coefficients
are $1/a,-b/(a^2-b^2z^2),-bO/a$. Multiplication keeps the exact
rational functions. Only the odd part contributes to P, and the
orientation-independent constant drops out of D. The angular rule uses
eight Gauss–Legendre latitudes and sixteen equally spaced azimuths.
Antipodal pairing and reflection leave 32 independent directions.
The tests compare complex spinor traces from a separate direct quadrature,
the zero-binding limit and the symmetry under $\mu\mapsto-\mu$.

## Matching and inverse reaction

Define $v=\alpha/(nq)$ and $d=v^2/4$. The hard cross section uses
the weak-binding factors $4\alpha v^3$ times $1$, $(n^2-1)d$ or
$80d^2/9$ for S, P or 3D respectively, before the spin weight.
Multiply by the spin-dependent continuum ratio and the finite-mass
projection, including the photon phase-space ratio $1+\kappa^2/q^2$.
The squared regular radial coefficient at the electron mass scale
replaces its hydrogenic counterpart. This specifies a short-distance
matching convention for the fractional powers.

The hard calculation also includes the leading Coulomb factor
$2\pi\zeta/\mathrm{expm1}(2\pi\zeta)$. This extends the
[Stobbe asymptotic factor](https://arxiv.org/pdf/1802.05422#page=3)
to the invariant relative speed $q/\epsilon(W)$. Its expansion
$1-\pi\zeta+O(\zeta^2)$ accounts for the leading common Coulomb
correction. It multiplies only the hard contribution. The radial
calculation already includes continuum distortion.

The [matcher](../src/ps_matching.hpp) partitions the two differential
rates as $(1-f)dR_\mathrm{dip}+f\,dR_\mathrm{hard}$, so their shared
Born contribution enters once. For $t=\mathrm{clamp}((k/\kappa-1)/3,0,1)$,
$f=t^3(10-15t+6t^2)$. Below $k=\kappa$ the long-wavelength result
applies alone. Above $4\kappa$ the resolved tree amplitude applies
alone. The first two derivatives of the weight vanish at both ends.
Inverse angular probabilities use the same partial rates. We sample the
finite-mass correction at six intervals per octave from $q=1/32$ to
$1024$, holding only that correction fixed at higher momenta.

The choice of transition interval and the extension of the Coulomb
factor to hard momenta are model uncertainties. For a precedent for
varying such a threshold profile see
[Boronat et al.](https://arxiv.org/pdf/1912.01275#page=3).
No independent full relativistic S, P and D positronium capture
benchmark was found. At seven equally spaced values of $k/\kappa$
from 1 through 4 across the twelve spin and orbital channels,
the largest absolute difference $|R_\mathrm{hard}/R_\mathrm{dip}-1|$
was 2.83% in the CPU check. This measures internal agreement only.

For mass $m=M$ the threshold in the atom rest frame
is $E_0=(4-m^2)/(2m)$. An incident photon of energy $E\ge E_0$ gives
$q^2=m(E-E_0)/2$ and COM photon energy $k=mE/(2r)$. With spin
multiplicity $g$, the inverse cross section is
$r q v_M\sigma_{\rm cap}/[g(2\ell+1)k^2]$ for the initial-spin-weighted
capture cross section, $v_M=2q/r$. The calculation uses the finite
product $q v_M\sigma_{\rm cap}$ directly at the edge.

## Transported leptons

For each moving lab shell $\gamma$, the solver evolves all independent
moments $U^{(j)}=\int\mathbf n^{\otimes j} f\,d\Omega$ through the photon
order $L$. Here $U^{(0)}=N$ and $U^{(1)}=\mathbf H$ are number and
number dipole per net electron. Both charges share the distribution.
The fixed background lab density is uniform. The hierarchy is

$$
 \partial_t U^{(j)} + v\nabla\cdot U^{(j+1)}=0,\qquad
 v=c\,p/\gamma,\quad p=\sqrt{\gamma^2-1},\quad 0\le j\le L.
$$

M1 uses the [Levermore pressure](https://arxiv.org/abs/2105.08090).
M2, M3 and M4 evolve pressure, the third moment and the fourth moment
respectively, reusing the radiation entropy solver only for the
missing highest flux. The [periodic spatial step](../include/lepton_dg.hpp)
transports 4, 9, 16 or 25 independent components in the photon basis.
In slab symmetry the transverse traces still belong to the state.
As in [entropy-based slab transport](https://www.math.umd.edu/~tadmor/ki_net/pubs/files/FRG-2010-Hauck-Cory.entropy_kinetic.pdf),
narrow angular features can exceed the resolving power of the discrete
closure. The same angular resolution errors as for photons apply.
Opposed axial beams with the same total number and net dipole as a
diffuse shell can be distinguished by M2 and above.

Use `solver.pairModel().bins()` doubles for the local pair array.
`solver.pairModel().index(k, f)` selects field $f$ in free shell $k$.
Counts and lab dipoles retain the earlier layout. The remaining fields
follow in field-major order. Use zero directional fields for the
stationary bin. The slab initializer mixes an isotropic density and a
pencil in the specified direction, with beam fraction equal to the
absolute reduced flux. The model adds no angular unknowns to the dense
number-transfer matrix.

The [streaming step](../include/lepton_dg.hpp) evolves all modes of
each shell, sharing three stage buffers across shells. Mean-only cells
use a monotonized central MUSCL reconstruction in each axis. Spatial
orders 2–4 use the solver's Legendre volume derivatives and face lifts,
with a local Lax–Friedrichs flux at speed $v$. Each pair of faces uses
the same projected flux for both cells. The gas energy and momentum
receive the change in shell stress mode by mode.

Following [Alldredge and Schneider](https://arxiv.org/abs/1501.03660),
a strong-stability-preserving third-order Runge–Kutta step checks
the angular states at Gauss–Lobatto nodes. A common factor contracts
all nonconstant modes of a shell toward its mean when a node cannot
be closed. The multidimensional scheme shares an endpoint weight
between the outgoing faces, as in
[realizability-preserving DG transport](https://arxiv.org/abs/1706.10174).
For spatial order $p$ and dimension $d$, subcycle to enforce

$$
 \frac{v\Delta t_\mathrm{sub}}{\Delta x}\le\frac{1}{d p(p+1)}.
$$

The mean-only case uses the two equal endpoint weights. If an
intermediate angular mean leaves the representable set, retry that
shell substep with the conservative [first-order split](../include/lepton_stream.hpp).
Failure of this fallback is reported. Near sharp gradients or the edge
of the angular domain the limiter can reduce accuracy. The time order
above is for free streaming. The collision and streaming steps remain
sequential, so coupled time accuracy can be first order.
Scattering relaxes each raw angular moment toward its isotropic
value at rate $c\kappa$ without removing particles. Even moments have
nonzero isotropic traces.

The [periodic wave check](../tests/test_pairs.cpp) transports a smooth
axial pencil by a quarter period and compares every Legendre coefficient
against the translated analytic solution. Between 16 and 32 cells the
observed orders were 1.80 for limited MUSCL and 2.00 for DG2 at each
of M1–M4, 3.01 for M3 with DG3 and 3.95 for M4 with DG4. This is a
two-grid free-streaming check. The third-order time step ultimately
limits convergence at fixed Courant number. Additional 2D and 3D checks
activate the limiter and verify conservation of every independent moment.

Each shell contributes $2b(p\mathbf H,\gamma N)$ to the dimensionless
total material momentum and energy, with $b=m_e/(2\mu_{\rm gas}m_u)$.
The solver removes this contribution before the thermal inversion and
moves exactly the streamed change in these totals. Differential production
uses both charges from each boost. Projecting to a finite energy grid
preserves particle count and, inside its endpoints, mean energy.
Momentum interpolation and endpoint energy residuals are exchanged with
the gas. Bound atoms stay comoving.

For M1 define $\mathsf D$ as the Levermore pressure per particle.
For M2 through M4 use the evolved $\mathsf D=U^{(2)}/N$.
For capture and annihilation the lab current and stress tensor are
boosted to the fluid frame. Write $\mathbf B$ for the gas velocity
in units of $c$, $W$ for its Lorentz factor, $u=p/\gamma$, $\mathbf f=\mathbf H/N$, and
$s=1-u\mathbf B\cdot\mathbf f$. The transformed abundance per proper
net electron is $W^2sN$. The angle-averaged reaction kernel uses the
ratio of fluid-frame energy to number density,

$$
 \bar\gamma'=W\gamma\left(s+
  \frac{u^2}{s}\left[\mathbf B^T\mathsf D\mathbf B-
                    (\mathbf B\cdot\mathbf f)^2\right]\right).
$$

This recovers the exact energy of a pencil. A broad shell is represented
by that mean in the reaction rates. The closure omits directional
correlations of two incoming shells. Kinetic Compton cooling uses the
angular average over lab lepton directions and carries the incident
angular moments through changes of energy. A kick from the rest bin is isotropic. It does not resolve angular recoil
diffusion. The optional pitch-angle opacity controls isotropization.
