# Classical ideal MHD

[State and Riemann solver](../include/mhd_state.hpp) · [Initial data](../include/mhd_problems.hpp) · [Driver](../src/mhd_run.cpp) · [Regression tests](../tests/test_mhd.cpp)

## Equations and discretization

The Cartesian grid stores three components each of momentum $m=\rho v$ and
magnetic field $B$, density $\rho$, total energy density $E$ and the GLM
cleaning field $\psi$. In units with $\mu_0=1$,

$$
E=\frac{p}{\gamma-1}+\frac{|m|^2}{2\rho}+\frac{|B|^2}{2},
\qquad p_t=p+\frac{|B|^2}{2}.
$$

For a coordinate normal $n$, the mass, momentum, energy, induction and
cleaning fluxes are

$$
\begin{aligned}
F_\rho &= m_n, & F_m &= m v_n + p_t n - B B_n, \\
F_E &= (E+p_t)v_n - (v\cdot B) B_n, \\
F_B &= B v_n - v B_n + \psi n, & F_\psi &= c_h^2 B_n.
\end{aligned}
$$

### Constrained transport (default)

With `--hydro.mhdCleaning=ct`, $\psi=c_h=0$. The [CT update](../include/constrained_transport.hpp)
uses the Raviart–Thomas construction of
[Chandrashekar & Kumar (2020), §§3–5](https://arxiv.org/abs/2007.13056).
For fluid degree $k$, component $B_i$ has degree $k+1$ along $i$ and
degree $k$ in each transverse direction. One normal trace for each face
and the first $k$ interior Legendre coefficients along $i$ determine
the field. Its projection onto the fluid basis supplies cell means and
diagnostics. The fluxes and CFL estimate use the full reconstruction.
The initialization projects solenoidal data by interior Gauss integration
of the face and volume moments and checks the resulting divergence.
In one dimension $B_x$ must be constant. Multidimensional CT currently
requires a single periodic Cartesian block.

For $i<j$ let $A_{ij}=F_i(B_j)=v_i B_j-v_j B_i$. The update stores
time-integrated moments of $A_{ij}$, continuous in both $i$ and $j$.
Volume moments come from the physical fluxes. Face moments use the
chosen HLLD or HLL flux, with a sign change on the $j$ faces. At each
edge the code applies [Gardiner & Stone (2005), equation 40](https://arxiv.org/pdf/astro-ph/0501557#page=15)
to DG traces. Half the sum of four incident numerical fluxes minus
one quarter the sum of four physical fluxes gives one shared value.
This recovers the selected one-dimensional flux in a planar flow.

For grid spacing $h$, the derivative from a continuous line to a DG
line has Legendre coefficients

$$
h(D_i f)_l=(2l+1)\left[f(1)-(-1)^l f(-1)
   -2\sum_{r=l-1,l-3,\ldots\ge0} f_r\right].
$$

Each pair contributes $D_j A_{ij}$ to $\dot B_i$ and $-D_i A_{ij}$
to $\dot B_j$. Since these tensor derivatives commute, every coefficient
of $\sum_i D_i B_i$ is preserved to roundoff. Normal traces match by
construction. The two conditions together imply zero distributional
divergence. The CFL bound is $C h / [(2k+1)\sum_i\max(|v_i|+c_{f,i})]$.

The smooth wave uses the full unlimited field. In limited multidimensional
runs the magnetic limiter preserves face means, applies minmod to
tangential slopes and reconstructs a divergence-free interior with linear face
traces. This limits the magnetic reconstruction to second order. The
Orszag–Tang example already uses $k=1$. The positivity check at actual
flux nodes holds this field fixed while rescaling fluid and out-of-plane
modes. An inadmissible anchor triggers step rejection. CT checkpoints
retain all face and interior degrees of freedom in `ct_magnetic`.

### GLM (`--hydro.mhdCleaning=glm`)

The only source is $S_\psi=-\alpha c_h\psi/\Delta x$. Here $\alpha=0.18$
is dimensionless. Damping acts on each mode during each Runge–Kutta
stage. The auxiliary field carries no energy in this conservative GLM
formulation. The eight physical fields share conservative face fluxes.

The GLM implementation follows [Mignone & Tzeferacos (2010), equations 23–27](https://arxiv.org/pdf/0911.3410#page=7)
for the two-wave interface solve and damping scale. With $[q]=q_R-q_L$
and $\{q\}=(q_L+q_R)/2$, the common traces are

$$
B_n^*=\{B_n\}-[\psi]/(2c_h),\qquad
\psi^*=\{\psi\}-c_h[B_n]/2.
$$

Replacing $B_n$ at fixed gas pressure changes each input energy by
$((B_n^*)^2-B_n^2)/2$. Both solvers use the smallest left-going
and largest right-going fast speeds of the corrected states as outer
bounds $S_L,S_R$. The GLM fluxes use the exact traces above, including
on supersonic faces. The fast speed satisfies

$$
c_f^2=\frac{a+|B|^2+\sqrt{(a-|B|^2)^2+4a|B_t|^2}}{2\rho},
\qquad a=\gamma p.
$$

[Guillet et al. (2019)](https://arxiv.org/abs/1806.02343) describe
cell-centered cleaning in modal DG for astrophysical MHD. Here the
existing total-degree Legendre DG grid takes a single step-wide
$c_h=\max(|v_n|+c_f)$ over Lobatto nodes and coordinate directions.
For polynomial degree $k$, dimension $d$ and the RK table's CFL factor $C$,

$$
\Delta t \le \frac{C\,\Delta x}{[(2k+1)d+\alpha]c_h}.
$$

The extra relaxation rate matters even for piecewise constants.
An alternating $\psi$ on a uniform 1D grid decays at the semidiscrete
rate $(2+\alpha)c_h/\Delta x$. At the pure transport step a forward
Euler update would multiply this mode by $-(1+\alpha)$.

### Shared Riemann solvers

In CT the normal field $B_n^*$ is already single-valued, so both
solvers skip the GLM solve and the energy replacement.

The default `--hydro.mhdSolver=hlld` follows
[Miyoshi & Kusano (2005), equations 38–48 and 59–63](https://doi.org/10.1016/j.jcp.2005.02.017).
For $i=L,R$, write $u_i=v_{n,i}$, $A_i=\rho_i(S_i-u_i)$ and use the common
normal field $B_n^*$. The contact speed and total pressure are

$$
S_M=\frac{A_R u_R-A_L u_L+p_{t,L}-p_{t,R}}{A_R-A_L},
\qquad p_t^*=p_{t,i}+A_i(S_M-u_i).
$$

Each outer intermediate state has $\rho_i^*=A_i/(S_i-S_M)$. Two rotational
waves at $S_M\mp |B_n^*|/\sqrt{\rho_{L,R}^*}$ bound the central pair of
states. Between them the tangential velocity and magnetic field are
continuous across the contact. The flux uses $p_t^*$ in the selected
region. At $B_n^*=0$ the rotations collapse onto the contact. When a
fast and rotational speed coincide for a parallel field, the incident
tangential components are retained to avoid a singular division.

Explicit `--hydro.mhdSolver=hll` uses the two-wave HLL flux with zero
included in both outer bounds for upwinding. HLLD uses that flux locally
if the wave ordering fails, the tangential jump is singular away from
the parallel limit, or an intermediate density, total pressure or
thermal energy fails its positivity check. Each SIMD lane makes this
choice independently.

### Limiting

The shock and vortex runs use componentwise minmod limiting of the fluid.
The wave skips slope limiting. GLM and 1D CT check matched Bernstein controls
against $\rho>0$ and $\rho(2E-|B|^2)>|m|^2$. A common rescaling of
nonconstant modes toward the mean uses bisection on troubled controls.
Failed nodal checks after scaling flatten the affected cell. A bad
updated mean causes the whole RK step to retry at half the step size.
An invalid starting mean is rejected.

## Reproduction

Run in a separate output directory when retaining snapshots. The following
commands use a Release build with the optional MMS study disabled.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DASTROTIGER_BUILD_MMS=OFF
cmake --build build --target astrotiger mhd_tests
ctest --test-dir build -R '^(MHD[.]|Problems[.]Mhd)' --output-on-failure
APEX_DISABLE=1 ./build/mhd_tests
for cleaning in ct glm
do
  for solver in hlld hll
  do
    for name in brio_wu alfven_wave orszag_tang
    do
        APEX_DISABLE=1 ./build/astrotiger --hpx:threads=1 --hpx:use-process-mask \
            --run.problem="$name" --hydro.mhdSolver="$solver" \
            --hydro.mhdCleaning="$cleaning" --output.enabled=false
    done
  done
done
```

* **Brio–Wu** uses the [Stone et al. (2008) shock tube, Table 2](https://arxiv.org/pdf/0804.0402#page=22)
  on the unit interval with $\gamma=2$ and constant extrapolation.
  The 128-cell regression checks the integrated boundary impulses
  $(0.9t,-1.5t,0)$ in the first two components, mass, energy, positive
  pressure and constant $B_x=0.75$ through $t=0.08$.
* **Alfvén wave** uses the circular polarization of
  [Gardiner & Stone (2005), §3.3.2](https://arxiv.org/pdf/astro-ph/0501557#page=22)
  with wave vector $2\pi(1,1,0)$, unit density and parallel field,
  pressure 0.1, transverse amplitude 0.1 and $v_\perp=-B_\perp$.
  It propagates in the positive diagonal direction. The driver evolves
  one period. The refinement test stops after a quarter period so the
  error also detects propagation in the wrong direction.
* **Orszag–Tang** uses the [Stone et al. (2008), §8.4](https://arxiv.org/pdf/0804.0402#page=18)
  normalization on the periodic unit square. Both periodic examples
  check all eight physical conserved integrals with tolerance
  $10^{-10}\max(1,|I_0|)$ for each initial integral $I_0$.

The driver reports pressure recovered from cell means and a centered
difference estimate of $\nabla\cdot B$ from the mean field. The
dimensionless `divB_rel` equals
$\Delta x\,\mathrm{rms}(\nabla\cdot B)/\mathrm{rms}(|B|)$, with zero
for an identically zero field. This diagnostic omits subcell structure
and can miss alternating modes. It can also be nonzero for a CT field.
`divB_modal_max` is the largest absolute Legendre coefficient of the
physical divergence inside any cell. The test separately measures the
maximum absolute jump in the two normal traces at all Lobatto points
on all periodic faces. The tests also excite the GLM system
directly. Cleaning allows finite divergence at shocks. These checks
cover a single uniform grid with ideal-gas closure. They do not establish
accuracy in magnetically dominated near-vacuum flows, AMR, or coupling
to radiation, self-gravity or relativistic gas.

## Reference checks

GCC 15.2, double precision, native CPU SIMD, one HPX worker on Sagan.
The following runs use the driver defaults for mesh, time and CFL.
The RMS column uses centered differences of cell means. The last
column measures the actual divergence polynomial.

| Problem | Solver | Method | Steps | Minimum density | Minimum gas pressure | RMS div B | Max modal div B |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |
| Brio–Wu 256 | HLLD | CT | 237 | 0.1144153 | 0.08377253 | 0 | 0 |
| Brio–Wu 256 | HLLD | GLM | 251 | 0.1143859 | 0.08372853 | 0 | 0 |
| Brio–Wu 256 | HLL | CT | 236 | 0.1151234 | 0.08441876 | 0 | 0 |
| Brio–Wu 256 | HLL | GLM | 251 | 0.1143953 | 0.08307491 | 0 | 0 |
| Alfvén 32² | HLLD | CT | 256 | 0.9999993 | 0.1000428 | 2.0045e-7 | 7.7657e-13 |
| Alfvén 32² | HLLD | GLM | 260 | 0.9999959 | 0.1000427 | 5.6691e-7 | 0.00094329 |
| Alfvén 32² | HLL | CT | 256 | 0.9999993 | 0.1000428 | 5.6575e-7 | 8.2986e-13 |
| Alfvén 32² | HLL | GLM | 260 | 0.9999992 | 0.1000427 | 5.458e-7 | 0.00087187 |
| Orszag–Tang 64² | HLLD | CT | 466 | 0.1004894 | 0.03857695 | 0.25114 | 2.4158e-13 |
| Orszag–Tang 64² | HLLD | GLM | 515 | 0.09871063 | 0.03641059 | 0.32212 | 2.1399 |
| Orszag–Tang 64² | HLL | CT | 464 | 0.1036171 | 0.04218825 | 0.11323 | 2.1494e-13 |
| Orszag–Tang 64² | HLL | GLM | 515 | 0.09798137 | 0.03571029 | 0.22754 | 1.7684 |

### Alfvén wave

For $n$ cells on each axis, `wave_l1` averages absolute errors over all
cells and the pair $m_z,B_z$. The exact sinusoidal cell averages include
$[\sin(\pi/n)/(\pi/n)]^2$. The density error `rho_l1` is the mean
of $|\bar\rho-1|$. The tests differentiate the reconstructed field
independently at Lobatto nodes and compare both traces before the Riemann
solve. These metrics describe selected means and constraints, without
measuring the order of the complete DG solution.

Run `./build/mhd_tests --gtest_filter=MHD.ObliqueAlfvenConvergence`
for the quarter-period refinement study using third-order DG and RK3.

| Grid | Solver | Method | Wave L1 | Density L1 | Max modal div B | Max normal jump |
| ---: | --- | --- | ---: | ---: | ---: | ---: |
| 8² | HLLD | CT | 6.31871e-5 | 4.96615e-5 | 3.849e-14 | 0 |
| 8² | HLLD | GLM | 7.51266e-5 | 0.000211113 | 0.0089213 | 0.0044311 |
| 8² | HLL | CT | 6.44364e-5 | 3.89093e-5 | 3.994e-14 | 0 |
| 8² | HLL | GLM | 6.78523e-5 | 6.39185e-5 | 0.0091164 | 0.0042642 |
| 16² | HLLD | CT | 2.70223e-6 | 3.63879e-6 | 1.2476e-13 | 0 |
| 16² | HLLD | GLM | 4.18218e-6 | 3.44817e-5 | 0.0034406 | 0.00063055 |
| 16² | HLL | CT | 2.78924e-6 | 6.3032e-6 | 9.8278e-14 | 0 |
| 16² | HLL | GLM | 3.19013e-6 | 9.7598e-6 | 0.003313 | 0.00061179 |
| 32² | HLLD | CT | 1.28055e-7 | 1.74613e-7 | 3.1151e-13 | 0 |
| 32² | HLLD | GLM | 2.05439e-7 | 2.10102e-6 | 0.00093402 | 8.202e-5 |
| 32² | HLL | CT | 1.28627e-7 | 3.76452e-7 | 3.4878e-13 | 0 |
| 32² | HLL | GLM | 1.45749e-7 | 6.12806e-7 | 0.00089989 | 8.0464e-5 |

On 32² cells at a quarter period, CT reduces HLLD's density error by
12.0× and its wave error by 37.7%. HLLD and HLL with CT differ by
less than 0.5% in wave error here. Their density errors remain distinct.
The CT result rules out magnetic divergence as the only source of
density error. Discretization of the compressive variables still
matters, and the two schemes also use different magnetic spaces and
time-step bounds.

The unmodified driver gives the following errors after one full period.

| Grid | Solver | Method | Steps | Wave L1 | Density L1 |
| ---: | --- | --- | ---: | ---: | ---: |
| 32² | HLLD | CT | 256 | 4.77219e-7 | 3.31315e-7 |
| 32² | HLLD | GLM | 260 | 4.73359e-7 | 2.2711e-6 |
| 32² | HLL | CT | 256 | 4.64508e-7 | 4.2672e-7 |
| 32² | HLL | GLM | 260 | 4.6088e-7 | 4.51075e-7 |

At one period, HLLD with CT gives 6.9× lower density error and 0.8%
higher wave error than HLLD with GLM. To hold the RK step size fixed,
run `./build/mhd_tests --gtest_filter=MHD.AlfvenWithIdenticalTimeSteps`.
The test checks that each of the 272 equal steps meets both CFL bounds.

| Grid | Solver | Method | Steps | Wave L1 | Density L1 |
| ---: | --- | --- | ---: | ---: | ---: |
| 32² | HLLD | CT | 68 | 1.18303e-7 | 1.7462e-7 |
| 32² | HLLD | GLM | 68 | 2.00257e-7 | 2.10099e-6 |
| 32² | HLLD | CT | 272 | 4.34481e-7 | 3.3129e-7 |
| 32² | HLLD | GLM | 272 | 4.46638e-7 | 2.27111e-6 |

At fixed time step CT gives a 2.7% smaller full-period wave error.
The sign of the small difference in wave error thus depends on time
stepping. Both comparisons show the same 6.9-fold reduction in density
error at one period.

### Other checks

The 3D periodic regression verifies all eight physical integrals and
both divergence constraints at every RK stage. A stationary current
sheet checks that the initial projection does not mix the two sides.
The shock and vortex tests check positivity, invariants and robustness
without a reference shock profile.

The face tests translate a pair of exact rotational waves around a
density jump to sample all four intermediate states, then repeat with
the field reversed. They also check a stationary tangential discontinuity,
a compressed fan and an expansion sharing a SIMD vector with a contact.

The restart CTest compares uninterrupted and restarted vortex diagnostics
for both CT and GLM, tests INI and CLI overrides, and rejects mismatched
gamma or divergence treatment. A separate HLLD check for all three
examples used `--run.finalTime=0.012 --checkpoint.interval=2` and
restarted from step 2 in a fresh directory at the same requested end
time. All final HDF5 datasets agreed bitwise, including every nonconstant
mode and CT's additional `ct_magnetic` data. Three archived GLM step-2 checkpoints
from before the CT change also resumed with `--hydro.mhdCleaning=glm`.
The maximum absolute difference from their original final coefficients
was $3.34\times10^{-16}$ or less.

## Adaptive magnetic fields

The [patch solver](../src/amr_mhd.cpp) operates on the same periodic,
2:1 balanced leaf layout and exchange plan as the hydro solver. Each
internal face or coarse–fine subface has one HLLD or HLL flux. The coarse
DG lift accumulates the mass-adjoint projections of the fine fluxes,
including the subface Jacobians. By default all levels use one step. The CFL
estimate uses the smallest active cell and the maximum characteristic
speed in each direction. Smooth waves use degree two and SSPRK(3,3).
The degree-one vortex uses SSPRK(2,2), minmod slopes and a bilinear
potential reconstructed from the vertex values to limit the in-plane
field. Its magnetic approximation is consequently lower order.

[Balsara (2001)](https://arxiv.org/abs/astro-ph/0112150) relates the
electric fields on neighboring AMR levels to preserve magnetic flux.
[Fragile et al. (2018)](https://arxiv.org/abs/1812.01701) use a vector
potential on adaptive grids. The [compatible basis](../include/amr_potential.hpp)
here uses tangential trace constraints at hanging edges and faces, following
the high-order finite element construction of
[Červený, Dobrev and Kolev (2019)](https://arxiv.org/abs/1905.04033).

For order $N$, each antisymmetric potential component $A^{ij}$ has
degree $N$ in directions $i,j$ with endpoint values and interior
Legendre moments through degree $N-2$. In 3D the remaining direction
has discontinuous degree $N-1$. The periodic field is

$$
B_i = \overline{B}_i + \sum_{j\ne i}\partial_j A^{ij},
\qquad A^{ji}=-A^{ij},\qquad
\partial_t A^{ij}=F_i(B_j)=v_i B_j-v_j B_i.
$$

The constant background carries the net flux. Commuting polynomial
derivatives cancel in $\nabla\cdot B$ inside every cell. On an interface,
the tangential potential determines $B_n$. On each half-face (2D) or
quadrant (3D) the fine tangential trace equals the coarse polynomial
evaluated on that subface. This enforces normal continuity pointwise.
In 2D the out-of-plane $B_z$ uses the conservative DG update.

Volume moments of the electric field come from the physical flux and
face moments from the Riemann flux. A shared edge uses half the sum of
the four numerical fluxes minus a quarter of the four incident physical
fluxes, with oriented signs as in
[Gardiner and Stone (2005)](https://arxiv.org/abs/astro-ph/0501557).
When an edge is split, its fine segments contribute through their
Legendre integrals on the parent edge. Every RK stage applies the same
trace constraints to the electric field and updated potential. A rejected
step restores both fluid modes and potential before halving the step.

Refinement evaluates the parent potential on each child. Coarsening
retains exterior endpoint data and combines interior moments by
integration over children. After each remap the solver synchronizes the
new traces and takes the curl. GLM transfers all nine fields with the
ordinary conservative DG operators. The CT checkpoint carries the full
potential and constant background. The magnetic modes in the Silo file
are projections onto the smaller fluid space. Use the driver's full-field
diagnostics to test CT.

### Alfvén checks on mixed levels

Run the following from the repository root after building the driver and
tests. The first command also checks all eight periodic integrals, a
refine–partially coarsen–coarsen round trip and a moving three-level octree.

~~~sh
APEX_DISABLE=1 ./build/mhd_tests --gtest_filter='AmrMHD.*'
ctest --test-dir build -R '^Problems[.]AmrMhdRestart$' --output-on-failure
for cleaning in ct glm; do
  APEX_DISABLE=1 ./build/astrotiger --hpx:threads=1 --hpx:use-process-mask \
    --run.problem=alfven_wave --grid.cellsPerAxis=16 --amr.levels=1 \
    --amr.regridInterval=4 --hydro.mhdCleaning=$cleaning --output.enabled=false
done
APEX_DISABLE=1 ./build/astrotiger --hpx:threads=1 --hpx:use-process-mask \
  --run.problem=alfven_wave_3d --grid.cellsPerAxis=8 --amr.levels=1 \
  --amr.layout=octree --amr.blockSize=4 --output.enabled=false
~~~

The 2D convergence test refines $[0,1/2)^2$ by two, including periodic
interfaces in both directions, and evolves for a quarter period.
The driver and tests integrate absolute errors of cell averages with
leaf volumes. The reference amplitudes include one $\mathrm{sinc}(\pi h)$
factor per dimension. The wave column averages the momentum and field
errors along $z$ in 2D or $(-1,-1,2)/\sqrt{6}$ in 3D. The transverse
column independently tests $(B_y-B_x)/\sqrt{2}$, which uses the CT curl.
Divergence is the maximum absolute modal coefficient in physical units.
The jump is the maximum absolute difference between independent normal
traces at face Lobatto points, using the mapped coordinates on coarse
faces. These include both matched and nonconforming interfaces.

| Base | Cells | Subfaces | Wave L1 | Transverse L1 | Density L1 | Max div B | Max normal jump |
|---|---:|---:|---:|---:|---:|---:|---:|
| 8² | 112 | 32 | 8.005e-5 | 6.132e-5 | 1.608e-4 | 5.55e-17 | 4.44e-16 |
| 16² | 448 | 64 | 5.627e-6 | 3.759e-6 | 2.791e-5 | 5.55e-17 | 7.77e-16 |
| 32² | 1,792 | 128 | 4.349e-7 | 2.115e-7 | 4.184e-6 | 5.55e-17 | 1.89e-15 |

Full-period HLLD runs follow one crest on the x-axis. The default
threshold of 0.08 is below the 0.1 wave amplitude. The 2D runs make
five layout changes including initial refinement. The 3D case makes
two. The last two columns give final values.

| Base and treatment | Steps | Final subfaces | Wave L1 | Density L1 | Max div B | Max normal jump |
|---|---:|---:|---:|---:|---:|---:|
| 16² patch CT | 256 | 64 | 1.836e-5 | 1.794e-4 | 5.55e-17 | 6.66e-16 |
| 16² patch GLM | 260 | 64 | 1.916e-5 | 1.942e-4 | 3.69e-3 | 6.53e-4 |
| 8³ octree CT | 165 | 384 | 7.949e-4 | 7.223e-4 | 1.11e-15 | 7.77e-16 |

The 2D CT run retains density error even when both magnetic constraints
hold to roundoff. These runs use each method's CFL step and do not
isolate individual contributions to that error. The 3D run uses a
coarser base and a different refined volume fraction.

### Time subcycling

Refined MHD defaults to a 2:1 time ratio per occupied level.
Set `--amr.subcycle=false` for a common timestep.
The driver scales the fine CFL limit by the refinement ratio between
the coarsest and finest active patches and clips the cycle to the time
remaining. A single occupied level still takes one step. A rejected
stage restores the entire synchronized state, including patches that
finished an earlier substep. Regridding and checkpointing occur only at
these common endpoints. Restart can switch the time stepping mode.

The coarse and fine steps share the first derivative when they start
together. The fine Runge–Kutta stages use a predictor from the coarse
increments as in [Hoang et al., Eq. (3.3)](https://arxiv.org/abs/1905.09705).
The SSPRK(3,3) predictor matches each stage through its quadratic term.
SSPRK(2,2) uses the first derivative. Each mixed subface accumulates the
fine flux integral minus the provisional coarse integral using the RK
weights. The coarse DG lift applies the difference before final limiting,
including $B_z$ in 2D CT and all evolved GLM fields.

[Miniati and Martin](https://arxiv.org/abs/1103.1878) use a reflux-curl
correction for magnetic fluxes. Here the corresponding correction acts
directly on the shared potential. At each fine stage, the coarse face
moments and incident edge moments use the fine RK update. Coarse cells
that meet a fine patch only at an edge also contribute to its electric
field. The subface traces come from this common potential, and the final
fine values replace the provisional coarse trace. Taking the curl then
preserves both cell divergence and continuity of the normal field.
The limited vortex refreshes the child traces again after the parent
limiter changes its face moments.

For matched full-period HLLD/CT runs, freeze the spatial layout first.
For the moving 2D comparison, count tag checks in fine steps. The
synchronized run checks every four cycles and the subcycled run every
two. Both start with the same base projection.

~~~sh
for local in false true; do
  interval=4
  if [ "$local" = true ]; then interval=2; fi
  for regrid in 0 "$interval"; do
    APEX_DISABLE=1 ./build/astrotiger --hpx:threads=1 --hpx:use-process-mask \
      --run.problem=alfven_wave --grid.cellsPerAxis=16 --amr.levels=1 \
      --amr.subcycle="$local" --amr.regridInterval="$regrid" --output.enabled=false
  done
  APEX_DISABLE=1 ./build/astrotiger --hpx:threads=1 --hpx:use-process-mask \
    --run.problem=alfven_wave_3d --grid.cellsPerAxis=8 --amr.levels=1 \
    --amr.subcycle="$local" --amr.regridInterval=0 --output.enabled=false
done
~~~

| Base layout | Stepping | Cycles | Fine steps | Cell updates | Wave L1 | Density L1 | Max div B | Max normal jump |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 16² fixed | Synchronized | 256 | 256 | 212,992 | 9.0134e-6 | 9.0806e-5 | 5.55e-17 | 1.11e-15 |
| 16² fixed | Subcycled | 128 | 256 | 204,800 | 9.3138e-6 | 9.1073e-5 | 5.55e-17 | 8.88e-16 |
| 16² moving | Synchronized | 256 | 256 | 212,992 | 1.8359e-5 | 1.7937e-4 | 5.55e-17 | 6.66e-16 |
| 16² moving | Subcycled | 128 | 256 | 204,800 | 1.8480e-5 | 1.7941e-4 | 5.55e-17 | 7.77e-16 |
| 8³ fixed | Synchronized | 171 | 171 | 432,288 | 5.7843e-4 | 1.2303e-3 | 8.88e-16 | 6.66e-16 |
| 8³ fixed | Subcycled | 86 | 172 | 415,552 | 5.8032e-4 | 1.2310e-3 | 7.77e-16 | 6.66e-16 |

These clustered grids have 64 mixed subfaces in 2D and 768 in 3D. Both
moving runs make five layout changes including initial refinement. Each
run uses its own CFL bound and lands at the exact period. The last
subcycled 3D cycle still takes two fine steps. Relative wave error
increased by 3.33% for the fixed 2D mesh, 0.65% for the moving mesh and
0.33% in 3D. Cell updates measure the number of active cell advances.
They exclude the cost of predicting boundary states and computing shared
electric fields, so the reduction does not measure wall-clock speedup.

The quarter-period test above also runs the same corner refinement with
subcycling. For widths 8, 16 and 32 its wave errors are 8.1751e-5,
5.8685e-6 and 4.6754e-7. On the 32² base it takes 180,224 cell updates
versus 229,376 synchronized. The moving three-level octree test checks
all eight integrals after each step and remap. Its subcycled peak modal
divergence was 2.22e-16 and peak normal jump was 1.11e-15. A separate
constant-state test supplies nonzero electric fields to split edges and
checks every projected mode.

### Alfvén wave performance on fixed patches

The following wall times cover one period from process launch through
the final diagnostics. They are the medians of three runs per entry on
Sagan (Ryzen 9 3900X, GCC 15.2, one pinned HPX worker, CPU only). The
baseline is `909d7f1`. The second build adds the MHD optimization from
`56f7ca6` to that same baseline, isolating it from concurrent driver,
SIMD and CUDA changes. The Release MHD library used
`-O2 -DNDEBUG -march=native` in both builds.

Use the fixed-grid commands above with `--amr.layout=patch` and each
listed base width. Restrict the process to a single CPU, keep its SMT
sibling free of other benchmarks, warm up with `--run.finalTime=0.01`
and alternate the order of the two stepping modes. Leave the final time
at its wave default for the timed runs. Other jobs were active on this
machine. At 16², the difference between stepping modes is within the
observed run-to-run spread.

| Base | Fine leaves | Sync before (s) | Subcycled before (s) | Sync after (s) | Subcycled after (s) | Time saved by subcycling after optimization |
|---|---:|---:|---:|---:|---:|---:|
| 16² | 92.3% | 2.850 | 2.799 | 2.135 | 2.128 | 0.4% |
| 24² | 57.1% | 4.352 | 3.685 | 3.553 | 2.942 | 17.2% |
| 32² | 39.6% | 8.103 | 6.027 | 6.560 | 4.859 | 25.9% |
| 8³  | 91.1% | 37.833 | 40.460 | 26.985 | 27.829 | −3.1% |
| 10³ | 68.8% | 44.531 | 43.135 | 33.288 | 31.092 | 6.6% |
| 12³ | 53.3% | 67.261 | 58.377 | 50.283 | 42.547 | 15.4% |

The last column is one minus the ratio of the two optimized medians
(subcycled over synchronized). The 8³ mesh saves only 3.9% of cell
updates because 2,304 of 2,528 leaves advance on the fine timestep and
the last cycle adds one fine step. At 12³ the saving grows to 23.3%
of cell updates. Both mesh size and refinement coverage change between
rows.

A separate instrumented run to `--run.finalTime=0.04` at 8³ covers
12 fine steps either way. Subcycling evaluates each coarse–fine subface
eight times per pair of fine steps instead of six. That raises the
number of mixed face solves from 27,648 to 36,864. In addition, cells
on a level that is between updates supply electric fields to shared
edges. Marking just the incident faces in the existing cell mask cuts
these extra same-level solves from 34,176 to 20,544. The mixed flux
integrals, edge contributions and Runge–Kutta weights are unchanged.

Median cumulative times inside `MHD::advance` for those 8³ runs are
shown in milliseconds over three repeats. Timers overlap, in particular
the curl is included in the face and volume times. The separate timed
builds used for the full periods contained no instrumentation.

| Work (ms) | Sync before | Subcycled before | Sync after | Subcycled after |
|---|---:|---:|---:|---:|
| All advances | 2,763 | 2,910 | 2,015 | 2,045 |
| Curl of the potential | 981 | 1,019 | 421 | 422 |
| Mixed face solves and lifts | 142 | 186 | 99 | 127 |
| Same-level faces between updates | 0 | 156 | 0 | 63 |
| Cell interiors between updates | 0 | 51 | 0 | 42 |
| Coarse stage interpolation | 0 | 6.77 | 0 | 6.20 |
| Final reflux correction | 0 | 0.39 | 0 | 0.41 |

In both stepping modes across all three 3D meshes, reconstructing the
field from the potential took 35–38% of advance time before optimization
and about 21% afterward. On the 8³ baseline, reconstructing the two
states on an active same-level face took about five times as long as
the Riemann flux calculation. Subcycling added work primarily at the
refinement boundary. Applying the final reflux correction cost less
than 0.03% of advance time in every subcycled profile.

The curl now exploits copy rows in the modal transform and fixed
strides. Face and volume evaluation skip reads of magnetic modes that
will be reconstructed from the potential. At a hanging face only the
tangential traces are transferred, 24 coefficients instead of an entire
144-coefficient child potential in this 3D case. For related tensor
product DG kernels see [Kronbichler and Kormann](https://arxiv.org/abs/1711.03590).

Each optimized run reproduced the printed wave and density errors of
the corresponding baseline. Across all 72 end states the largest modal
divergence was 1.33e-15 and the largest jump in the normal field was
1.78e-15. The test `AmrMHD.SubcycledWaveAcrossPeriodicSeamsAndPartialCoarsening3D`
also checks both constraints and conservation after each accepted step
and after mesh changes. `AmrMHD.TangentialPotentialTransferMatchesFullChild`
checks the restricted trace against full prolongation for every child
and face orientation.
