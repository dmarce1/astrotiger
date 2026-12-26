# Angular momentum and center-of-mass motion in Euler DG

The default limited, ideal-gas [uniform solver](../include/hyper_subgrid.hpp)
and [AMR solver](../src/amr_hydro.cpp) preserve the moments represented by
their linear modes. The projection runs after initialization and at accepted
Runge–Kutta or ADER endpoints, before the entropy tracer is synchronized.
It changes no cell average and requires no additional checkpoint fields.

## What is conserved

Write $m$ for momentum density, $P=\int m\,dV$, $X=\int x\rho\,dV$
and $L=\int x\times m\,dV$. On a stationary mesh the balances are

$$
\dot X=P-\oint x F_\rho\,dA,\qquad
\dot L=\int x\times s_m\,dV-\oint x\times F_m\,dA.
$$

Here $F$ is the outward numerical flux and $s_m$ is force density. In
isolated unforced flow with no boundary flux, $L$ and $X-tP$ are constant.
The center of mass is $X/M$. On a periodic box the two faces use the same
flux at different positions. Their mass and linear momentum contributions
cancel, but their first moments generally do not. A wall can exert torque
without passing mass. The correction leaves those boundary terms intact.

## How the projection works

For a cube of width $h$ and volume $V$, the contribution of a field $u$
to a first moment is $V(x_{c,i}\bar u+h u_i/6)$, where $u_i$ multiplies
$P_1(\xi_i)$. This follows from $x_i=x_{c,i}+h\xi_i/2$ and the average
of $\xi_i^2$ being $1/3$. The density slopes determine the in-cell mass
moments. The antisymmetric combinations $m_{j,i}-m_{i,j}$ determine the
in-cell angular momentum. The DG volume flux has symmetric momentum
stress, and both sides of every internal face integrate the same flux.

The [projection](../include/euler_moments.hpp) sums what the limiter and
positivity scaling removed, including the factor $Vh/6$ for each level.
It uses two spent mean rows for cell weights. The initial weights favor
spatially varying cells. If these cannot absorb the correction, it uses
the available margin over the whole mesh. A distant cell can therefore
receive a slope change. Only the integrated moments are constrained.

* The sum of the absolute changes in linear coefficients bounds the change
  at every Bernstein control. Weights reserve room above both the density
  and total-energy floors. The cold Noh test uses a stronger pressure
  limiter. Before projection its controls retain at least 90% of the
  thermal energy computed from the mean state when that energy is positive.
  This leaves room for a transverse correction. The projection uses the
  resulting control energies to bound that correction.
* A density correction carries the cell's mean velocity and specific
  kinetic energy, capped by its specific total energy. This preserves
  constant-pressure contacts. The residual angular correction enters the
  two transverse momentum slopes with opposite signs and equal magnitudes.
  Its weight scales with $\sqrt{\bar\rho\bar E}$. The ideal-gas solver
  retains its dual-energy pressure recovery.
* An inadmissible projection during evolution triggers the normal step
  retry. Intermediate RK states are rebuilt from the starting solution,
  so only the final RK combination needs projection.

## AMR and time integration

Restriction, prolongation, subface lifts and flux corrections already
carry the linear modes. When coarsening scales a projected parent, the
solver corrects the lost moments on the proposed mesh before installing
it. If the new mesh lacks capacity, automatic adaptation retains the
current leaves and an explicit `regrid` throws without replacing them.

Fine levels accumulate losses through their substeps. One projection at
the common endpoint repairs the hierarchy. In source-free stationary
transport, ADER predictors and asynchronous RK stages can give an integral
of momentum different from $\Delta t P^n$. The mass correction includes
the difference between these integrals. Synchronized RK already has the
correct integral. A split gravity kick sets the starting momentum for
the drift. Its force and torque remain part of the solution. Expanding
grids use the solver's supercomoving drift time. In a rotating frame only
the losses from limiting and remapping are restored, leaving the moving
flux and rotating-basis source integration unchanged.

Distributed workers exchange patch sums in layout order at synchronization
so the reduction has the same rounding as the serial mesh. Two localities
exchange directly. With more localities each non-root sends its owned
summaries to the root and receives one total. A summary is 11 doubles in
2D or 16 in 3D. These buffers count towards the reported patch traffic.

## Scope and checks

The method needs degree one or higher. It leaves cell-average-only,
explicitly unlimited, relativistic, Helmholtz, MHD and radiation paths
unchanged. A custom pressure limiter must supply the allowed slope change.
The C++ call `applyLimiter<false>()` isolates the uncorrected initialization
limiter for stencil tests. It does not turn off endpoint conservation.

The [regressions](../tests/test_euler_moments.cpp) integrate the moments
independently of the projection. Run them with
`ctest --test-dir build --output-on-failure -R '^EulerMoments\.'`.

[Schaal et al., §2.6](https://arxiv.org/pdf/1506.06140#page=5) derive
the angular balance for DG and identify the effect of limiting.
[Dutta, Giuliani and Krivodonova](https://doi.org/10.1080/10618562.2024.2361722)
restore angular momentum with explicit time integration.
[Zhang and Shu](https://www.sciencedirect.com/science/article/pii/S0021999110004535)
develop positivity-preserving scaling around Euler cell averages.
The weighted joint correction and subcycle accounting here are specific
to AstroTiger.
