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

The only source is $S_\psi=-\alpha c_h\psi/\Delta x$. Here $\alpha=0.18$
is dimensionless. Damping acts on each mode during each Runge–Kutta
stage. The auxiliary field carries no energy in this conservative GLM
formulation. The eight physical fields share conservative face fluxes.

The implementation follows [Mignone & Tzeferacos (2010), equations 23–27](https://arxiv.org/pdf/0911.3410#page=7)
for the two-wave interface solve and damping scale. With $[q]=q_R-q_L$
and $\{q\}=(q_L+q_R)/2$, the common traces are

$$
B_n^*=\{B_n\}-[\psi]/(2c_h),\qquad
\psi^*=\{\psi\}-c_h[B_n]/2.
$$

Replacing $B_n$ at fixed gas pressure changes each input energy by
$((B_n^*)^2-B_n^2)/2$. The HLL flux uses the minimum left-going and
maximum right-going fast speeds of the corrected states, with zero
included in both bounds for upwinding. The two GLM fluxes use the exact
traces above. The fast speed satisfies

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

The shock and vortex runs use componentwise minmod limiting. The smooth
wave skips slope limiting. All cases check matched Bernstein controls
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
for name in brio_wu alfven_wave orszag_tang
do
    APEX_DISABLE=1 ./build/astrotiger --hpx:threads=1 --hpx:bind=none \
        --run.problem="$name" --output.enabled=false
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
and can miss alternating modes. The tests also excite the GLM system
directly. Cleaning allows finite divergence at shocks. These checks
cover a single uniform grid with ideal-gas closure. They do not establish
accuracy in magnetically dominated near-vacuum flows, AMR, or coupling
to radiation, self-gravity or relativistic gas.

## Reference checks

GCC 15.2, double precision, native CPU SIMD, one HPX worker on Sagan.
Each row uses the default end time and mesh.

| Problem | Grid | Order | Steps | Minimum density | Minimum gas pressure | RMS div B | Relative div B |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Brio–Wu | 256 | 2 | 251 | 0.1143953 | 0.08307491 | 0 | 0 |
| Alfvén wave | 32² | 3 | 260 | 0.9999992 | 0.1000427 | 5.458e-7 | 1.697e-8 |
| Orszag–Tang | 64² | 2 | 515 | 0.09798137 | 0.03571029 | 0.2275391 | 0.01048826 |

The quarter-period Alfvén error is the mean absolute error over all cells
and the two components $m_z$ and $B_z$. The exact sinusoidal cell means
include the factor $[\sin(\pi/N)/(\pi/N)]^2$.

| Cells per direction | Mean absolute error |
| ---: | ---: |
| 8 | 6.78523e-5 |
| 16 | 3.19013e-6 |
| 32 | 1.45749e-7 |

This comparison measures selected cell averages. It does not measure
the convergence order of the complete DG polynomial. The vortex
regression on 32² cells gives relative divergence 0.021418 at the same
end time. The shock and vortex tests check invariants and robustness,
without comparison to reference wave profiles.

The restart CTest compares uninterrupted and restarted vortex diagnostics
and checks that a change in gamma is rejected. A separate check for all
three examples used `--run.finalTime=0.012 --checkpoint.interval=2`,
then restarted from step 2 in a fresh directory at the same requested
end time. All nine final HDF5 datasets agreed bitwise, including every
nonconstant mode.
