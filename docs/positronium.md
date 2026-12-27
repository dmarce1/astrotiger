# Relativistic positronium and lepton transport

The full multigroup solver uses the same source operator for M1, M2, M3
and M4. [Runtime settings and examples](../README.md#positronium-inverse-absorption-and-kinetic-compton-scattering)
describe how to activate each process. Energies below are in electron
rest energies and momenta in $m_e c$.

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

These prescriptions specify a model for the hard amplitude. The radial
normalizations, spectrum and low-energy enhancement remain Coulombic.
There are no loop corrections, explicit gauge-field operators, spin
alignment, S–D mixing or fine structure. A dynamical relativistic
bound-state calculation would also have to determine radial functions
and mixing, for example using an [instantaneous Bethe–Salpeter
kernel](https://arxiv.org/abs/hep-ph/0406050).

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

For binding energy $B=\alpha^2/(4n^2)$, set $e=1-B/2$ and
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

For each orbital and spin, multiply its Coulomb dipole capture rate by
$r^{2+2\ell}G_\ell(q)/G_\ell(0)$. This matches the leading Coulomb and
hard results in the common region $\alpha\ll q\ll1$. The interpolation
is an approximation. For P and D, multiply the corresponding hard angular
density by the Coulomb density divided by its overlap limit, respectively
$1/2$ and $3(7-\mu^2)/40$, and renormalize. The charge-symmetric law
is used in both directions.

[Finite-mass matching](../src/ps_matching.hpp) divides the hard
intensity by its own small-velocity Born overlap before multiplying
the Coulomb result. At fixed $u=z/q$ and incident direction $\mathbf a$
this overlap is the same orbital projection applied to

$$
 \frac{(\mathbf a-u\mathbf n)\cdot\boldsymbol\epsilon}
 {(1-u^2)(1-2u\,\mathbf a\cdot\mathbf n+u^2)}.
$$

The photon phase-space factor common to both terms cancels in this ratio.
The code evaluates $J_\ell=u^{-\ell}\langle P_\ell(t)/(1-2ut+u^2)\rangle$
using $t=\mathbf a\cdot\mathbf n$ and ten series updates in $u^2$.
It stores the finite-to-leading correction at the same twelve photon
rapidity nodes used by capture and photoionization. The total correction
uses the ratio of the two angular integrals on this rule. Only the
correction is interpolated, linearly in $\log_2(nq)$ at six intervals
per octave. The two spin projections and all orbitals for a given $n$
share the same propagator averages.

Near the Coulomb peak the hard propagators alone cannot represent the
bound pole. The finite-mass correction is switched on with $3x^2-2x^3$
for $x=\mathrm{clamp}(32nq-1,0,1)$. Thus the matched Coulomb formula
is unchanged at $nq\le1/32$, and the complete projected correction
applies at $nq\ge1/16$. Above $nq=1024$ the correction retains the last
tabulated value while the analytic continuum factors continue to vary.
These matching and resolution choices are numerical approximations.
No independent published full S, P and D positronium calculation was
found for this finite-mass prescription.

For mass $m=2-\alpha^2/(4n^2)$ the threshold in the atom rest frame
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
missing highest flux. The [periodic spatial step](../include/lepton_stream.hpp)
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

The periodic step uses the two positive flux splits $U\pm F_d/v$ with neighbor
weights $v\Delta t/(2\Delta x)$ after a successful radiation update.
The unswept center weight is $1-d v\Delta t/\Delta x$ in $d$ dimensions.
This first-order split acts on cell means, retaining that center fraction
of higher modes. The Courant bound uses physical light speed. Scattering
relaxes each raw angular moment toward its isotropic value at rate
$c\kappa$ without removing particles. Even moments have nonzero
isotropic traces.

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
