# Relativistic positronium and lepton transport

The full multigroup solver uses the same source operator for M1, M2, M3
and M4. [Runtime settings and examples](../README.md#positronium-inverse-absorption-and-kinetic-compton-scattering)
describe how to activate each process. Energies below are in electron
rest energies and momenta in $m_e c$.

## Orbital projection

The continuum electrons, positrons and photons have relativistic
kinematics. The hard capture amplitude is tree-level QED at leading
order in the internal velocity of the bound pair. Singlet and triplet
are summed separately over orbital substates. There is no fine-structure
splitting, spin alignment or loop correction. The hard expansion alone
does not resolve Coulomb enhancement near threshold.

The S rates use [Colpani Serri et al., Eqs. 7.7–7.8](https://arxiv.org/pdf/2510.26773#page=45).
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

Differentiate the whole expression before evaluating at zero internal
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

## Matching and inverse reaction

For each orbital and spin, multiply its Coulomb dipole capture rate by
$r^{2+2\ell}G_\ell(q)/G_\ell(0)$. This matches the leading Coulomb and
hard results in the common region $\alpha\ll q\ll1$. The interpolation
is an approximation. For P and D, multiply the corresponding hard angular
density by the Coulomb density divided by its overlap limit, respectively
$1/2$ and $3(7-\mu^2)/40$, and renormalize. The charge-symmetric law
is used in both directions.

For mass $m=2-\alpha^2/(4n^2)$ the threshold in the atom rest frame
is $E_0=(4-m^2)/(2m)$. An incident photon of energy $E\ge E_0$ gives
$q^2=m(E-E_0)/2$ and COM photon energy $k=mE/(2r)$. With spin
multiplicity $g$, the inverse cross section is
$r q v_M\sigma_{\rm cap}/[g(2\ell+1)k^2]$ for the initial-spin-weighted
capture cross section, $v_M=2q/r$. The calculation uses the finite
product $q v_M\sigma_{\rm cap}$ directly at the edge.

## Transported leptons

For each lab shell $\gamma$, evolve number $N$ and number dipole
$\mathbf H=\int\mathbf n f\,d\Omega$ per net electron. Both charges
share these moments. The fixed background lab density is uniform.
With $p=\sqrt{\gamma^2-1}$, $v=cp/\gamma$, $\mathbf f=\mathbf H/N$
and $a=\sqrt{4-3|\mathbf f|^2}$, the homogeneous equations are

$$
 \partial_t N+v\nabla\cdot\mathbf H=0,\qquad
 \partial_t\mathbf H+v\nabla\cdot(N\mathsf D)=0,\qquad
 \mathsf D=(a-1)I/3+3\mathbf f\mathbf f^T/(2+a).
$$

This applies a [two-moment M1 closure](https://arxiv.org/abs/2105.08090)
to the lepton directions independently of the radiation order. Crossing
beams in one shell cannot be separately resolved. The periodic spatial
step uses the two positive flux splits $U\pm F_d/v$ with neighbor
weights $v\Delta t/(2\Delta x)$ after a successful radiation update.
The unswept center weight is $1-d v\Delta t/\Delta x$ in $d$ dimensions.
This first-order split acts on cell means, retaining that center fraction
of higher modes. The Courant bound uses physical light speed. Scattering
damps $\mathbf H$ at rate $c\kappa$ without removing particles.

Each shell contributes $2b(p\mathbf H,\gamma N)$ to the dimensionless
total material momentum and energy, with $b=m_e/(2\mu_{\rm gas}m_u)$.
The solver removes this contribution before the thermal inversion and
moves exactly the streamed change in these totals. Differential production
uses both charges from each boost. Projecting to a finite energy grid
preserves particle count and, inside its endpoints, mean energy.
Momentum interpolation and endpoint energy residuals are exchanged with
the gas. Bound atoms stay comoving.

For capture and annihilation the lab current and stress tensor are
boosted to the fluid frame. Write $\mathbf B$ for the gas velocity
in units of $c$, $W$ for its Lorentz factor, $u=p/\gamma$, and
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
dipole through changes of energy. It does not resolve angular recoil
diffusion. The optional pitch-angle opacity controls isotropization.
