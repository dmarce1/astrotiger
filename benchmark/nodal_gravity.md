# Coupling nodal DG to multigrid gravity

The `nodal_star_multigrid_simd` target and its scalar control
`nodal_star_multigrid` run the [3D stellar benchmark](nodal_star_3d.cpp).
Both use the same discrete gravity operator in initialization, equilibrium
recovery and every forward Euler stage of SSPRK(10,4). Building that source directly
without `ASTROTIGER_NODAL_MULTIGRID` retains the FFT convolution as a control.
The main hydro driver and the periodic SIMD and ADER paths are unchanged.

## Map between the two grids

Let $W$ contain the physical LGL quadrature weights, $V=h_g^3I$ the
gravity volumes, and $B$ the trilinear interpolation from gravity centers to
nodes. For cell-centered Poisson map $S$, the [transfer](../include/nodal_gravity.hpp)
computes

$$
\rho_g=V^{-1}B^T W\rho,\qquad \Phi=B S\rho_g,\qquad
\mathbf{g}=B(-\nabla_g S\rho_g).
$$

A shared endpoint sees the same potential from either side. Each trace
deposits its own quadrature mass. The source occupies the beginning of the
destination potential array until the solve finishes. No full acceleration
mesh is needed. The spacing is half the element width. The gravity cube is
padded symmetrically to a power of two when necessary. On unpadded cubes
an endpoint on the outer boundary deposits at the nearest center in the
normal direction, a quarter element inward. Use a vacuum margin for compact
stars. Trilinear transfer limits spatial accuracy even with the fourth-order
Poisson stencil.

## Why symmetry matters

For a fixed linear $S$ with $VS=S^TV$, the nodal map $K=BSV^{-1}B^TW$
satisfies $WK=K^TW$. Then the change of gravitational energy is exactly

$$
\Delta\left(\tfrac12\rho^T W\Phi\right)
=\Delta\rho^T W(\Phi^0+\Phi^1)/2.
$$

An adaptive iteration count changes the map with the source. The
[fixed mode](../src/gravity.cpp) reverses the color order after coarse
correction, uses paired sweeps at the bottom, and restricts by $P^T/2$
for trilinear prolongation $P$. The factor is the volume ratio $1/8$
times the change in stencil scaling $4$. This follows the symmetric
smoothing and adjoint transfer construction of
[de Prenter et al., §§3.2–3.3](https://doi.org/10.1007/s00466-019-01796-y).

For [James screening](https://arxiv.org/pdf/1902.08369#page=8), let $A$ be
the grounded stencil, $T$ its fixed symmetric approximate inverse, and $H$
the screening feedback from interior values through the symmetric boundary
Green function and back by the transpose stencil. Starting the second solve
at $Tb$ gives $Tb+T(b+HTb-ATb)$. Thus the composite map is symmetric even
before convergence. The benchmark uses 24 cycles for each solve and checks
the relative residual against $10^{-10}$. This count also resolves the
much tighter stellar equilibrium iteration on the tested meshes.
The multipole ghost prescription lacks that transpose construction and is
excluded from fixed symmetric mode.

The [SIMD fine-grid smoother](nodal_gravity_smoother.md) retains this
order by packing independent cells of each color. The scalar and SIMD
hydro targets both use it by default when available. The benchmark
environment variable `ASTROTIGER_GRAVITY_SMOOTHER` accepts `scalar` and
`simd` independently of the hydro choice.

## Balance and work

For a static isentrope use $h+\Phi=C$ on wet nodes. For uniform rotation
subtract $|\boldsymbol\Omega\times\mathbf{x}|^2/2$ from the potential
in that relation. Rebuild the equilibrium with the same gravity operator.
The FV update and each limited DG correction must separately vanish
at equilibrium. Apply the hydrostatic pressure and force corrections
before limiting. For a rotating reference, subtract its residual and
its internal flux corrections. Use the same normal-shock decision from
the live gas for both internal HLLC evaluations. This prevents a last-bit
velocity change in rigid rotation from switching only one flux to HLLE.

The DG volume flux includes $\Phi\rho u_n$ before reconstruction.
At FV and shared faces transport $F_E+\Phi_f F_\rho$. Use the same
limiter factors for the mass and augmented energy fluxes. For every
nodal mass increment subtract $\Phi_i^0\Delta\rho_i$ from the augmented
energy increment using the live potential. Account for surface mass
transfers too. The outgoing boundary ledger uses the full augmented flux.

After the last density change of the stage, solve for $\Phi^1$ and add
$-\Delta\rho_i\Delta\Phi_i/2$ to the provisional gas energy. With
$\Delta\Phi=K\Delta\rho$, this cancels the gravitational energy change
in the weighted sum. In an RK mix $(1-t)a+tb$ mix the fields with the
same coefficient and add

$$
\tfrac12 t(1-t)(\rho_b-\rho_a)(\Phi_b-\Phi_a)
$$

to the mixed gas energy. This is equivalent to mixing $E+\rho\Phi/2$
linearly and recovering $E$. Check thermal reserves after both operations
and retry if conservative redistribution cannot restore positivity.

[Mullen et al., Eqs. 57–59](https://arxiv.org/pdf/2012.01340#page=8)
connect mass flux to gravitational work.
[Pan et al., §§3.4–3.5](https://arxiv.org/html/2510.04112v1)
use an equilibrium split and a conservative total-energy equation with LDG.
[Rueda-Ramírez et al.](https://arxiv.org/abs/2605.02560) address individual
subcell corrections for shallow water. These are precedents for parts of
this coupling. I found no direct precedent combining this particular
stellar limiter, James boundaries and fixed symmetric multigrid cycles.

## SIMD evolution

Include [nodal_simd_gravity.hpp](../include/nodal_simd_gravity.hpp) to use
`nodal::SimdHydro<3, 4>::SelfGravity`. This mode is specific to cubic
3D LGL elements, the modal density sensor and SSPRK(10,4). Use
`globalOptions.hydro.dualEnergy.pressureSwitch = 0` before constructing the solver
so both pressure evaluations use the same internal energy.

```cpp
nodal::stellar::IsolatedMesh mesh(side, length, G);
nodal::stellar::State s(mesh.n), a(mesh.n), b(mesh.n), anchor(mesh.n);
// Initialize s.u with the six gas fields at each LGL node.
mesh.field(s);
nodal::SimdHydro<3, 4>::SelfGravity run(mesh, /*hllc=*/true, /*wb=*/true, /*fv=*/false);
run.conserveMomentum = run.conserveAngular = run.neighborHeat = true;
run.transport = nodal::stellar::Transport::directed;
run.advance(s, dt, a, b, anchor);
```

The three distinct work states are reusable. For a rotating equilibrium,
`run.setReference(model, omega)` borrows a separate, fixed state including
its gravity field. Keep it alive throughout the evolution.

Following [Kronbichler and Kormann, p. 9 and Fig. 2](https://arxiv.org/pdf/1711.03590#page=9),
each SIMD lane advances one element. Here the [predictor](../include/nodal_gravity_predict.hpp)
gathers wet DG elements after the free-surface classification at each stage.
A short final DG group uses single-lane operations. Fully wet DG elements
touching the open box boundary retain the scalar predictor and correction.
The [surface predictor](../include/nodal_surface_predict.hpp) groups active
FV lines within an element, including lines across an open boundary.
FV and packed DG traces use the same oriented
[face solver](../include/nodal_surface_flux.hpp). Both paths use the
live shock decision for internal reference subtraction.

Use `run.simdSurface = false` or set `ASTROTIGER_SURFACE=scalar` in the
benchmark to retain SIMD interior DG with the previous scalar surface.
See the [paired surface timings](nodal_gravity_surface.md) for this
comparison and the coverage of the vectorized kernels.

The [shared DG limiter](../include/nodal_hydro.hpp) reads mass from the stored
augmented fluxes to build density budgets, then scatters all fields with the
accepted weights. Both passes use the same frozen predictor densities.
The global multigrid solve uses the final accepted densities, including
surface transfers. Gravity work and RK mixing run across consecutive nodes
in each element. Heat redistribution keeps the scalar order of requests.

## Reproduce the checks

Build the Release targets with FFTW3 and James enabled.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DASTROTIGER_JAMES=ON
cmake --build build --target gravity_tests nodal_tests nodal_star_checks nodal_star_simd_checks
cmake --build build --target nodal_star_multigrid nodal_star_multigrid_simd
ctest --test-dir build -R '^(Gravity|NodalGravity|NodalHydro)\.' --output-on-failure
python3 benchmark/nodal_gravity_compare.py build/nodal_star_multigrid \
    build/nodal_star_multigrid_simd paired.csv
./build/nodal_star_multigrid_simd HLLC 16 spin auto 0.01 0.24 neighbor angular directed
```

The [Sagan results](results/nodal_gravity_sagan.csv) record selected final
CSV columns for each run with GCC 15.2, Release and floating-point contraction disabled
for the stellar driver. The domain has 8³ elements and 16³ gravity cells.
Each run covers 0.1 dynamical times. The maxima sample completed steps.
Density drift is the largest absolute nodal change from the initial state.
For expansion and translation this quantity includes the physical motion.
The balance errors include the integrated outward fluxes and use the
magnitudes of the initial mass and total energy as denominators.

The recovery check also rescales and tilts an independently initialized
star, verifies propagation of small signed perturbations, and measures
outflows through an open boundary. These short checks establish neither
long-term stability nor convergence order for the coupled solver.

All ten LLF and HLLC runs finished without step subdivisions. The largest
relative energy imbalance was $3.32\times10^{-15}$ and the largest relative
mass imbalance was $8.04\times10^{-17}$. With the supplied rotating profile,
both fluxes left the density unchanged. Independent recovery gave peak
density drifts of $2.11\times10^{-15}$ for LLF and $3.11\times10^{-15}$
for HLLC. The expanding and translating stars reached peak absolute
density changes of 0.0178 to 0.0201, so these conservation checks include
substantial mass transport.

The [paired SIMD results](results/nodal_gravity_simd_sagan.csv) match every
reported scalar metric at the printed precision. The native SIMD width on
Sagan was four doubles. All 14,080 interior element updates across the ten
runs used full packs. The number counts each element once per Euler stage.
The SIMD regression also checks every gas component, potential and
acceleration against the scalar solver after a full step, and after a
single Euler stage with one central element forced into the FV set to
exercise a short final pack. The absolute comparison tolerance is
$3\times10^{-14}$.

On 16³ elements with 32³ gravity cells, a single HLLC step with the recovered
rotating profile advanced 5,520 DG elements across ten stages without retries.
Peak density drift was $1.65\times10^{-15}$ and the relative total-energy
imbalance was $4.12\times10^{-17}$ in both runs. These checks measure
numerical agreement. They do not measure throughput.

### Perturbation energy check

The shared-face impulse test measures the Euler-stage work residual
$F=\sum_i w_i[\Delta E_i+\Delta\rho_i(\Phi_i^0+\Phi_i^1)/2]$
and the reciprocity defect
$R=\sum_i w_i(\rho_i^0\Delta\Phi_i-\Phi_i^0\Delta\rho_i)/2$.
Their sum is the change of total energy. In exact arithmetic $R=0$ for
the symmetric solver. The multigrid test bounds $F$ by $5\times10^{-16}$
of the initial total energy magnitude and $R$ by $10^{-15}$ of the
initial binding energy magnitude. It also checks the total directly
against $3\times10^{-15}$ of the initial total energy magnitude.

With contraction disabled throughout the gravity library, the LLF pulse
gave the same relative energy discrepancy of $1.17\times10^{-15}$ for
scalar and SIMD runs. The relative work residual was only
$1.28\times10^{-17}$. The earlier single $10^{-15}$ total-energy test
conflated the two contributions. The standalone FFT control retains that
original threshold.

## Single-core timings

These historical hydro comparisons used the scalar surface treatment
and scalar gravity smoother in both drivers. The [smoother comparison](nodal_gravity_smoother.md)
holds SIMD hydro fixed and varies the gravity smoother.
The [surface and multigrid profile](nodal_gravity_profile.md) breaks down
the SIMD timings by scalar operation, V-cycle phase and gravity grid level.

[Paired measurements](results/nodal_gravity_timing_sagan.csv) and
[median timings](results/nodal_gravity_timing_summary_sagan.csv) cover
the same ten 8³ cases as the numerical comparison. The 16³ HLLC check
uses one step and is reported separately. The benchmarks use the
`gravity` worktree based on `499aadd` with the stellar coupling changes.

On Sagan, both drivers used GCC 15.2, Release, `-O3 -march=native
-ffp-contract=off`, one pinned hardware thread on a Ryzen 9 3900X and
the same gravity library with FFTW 3.3.10. The scalar control retained
normal compiler auto-vectorization. The SIMD solver used four doubles
per pack. Both paths used 24 fixed symmetric cycles per grounded solve
and James screening. Each accepted Euler stage made one field call.

The timing columns are cumulative wall seconds from `std::chrono::steady_clock`.

* `advance_s` sums time inside the outer `advance` calls, including any
  retries. It excludes grid and solver setup, stellar initialization,
  equilibrium recovery, diagnostics and output.
* `gravity_s` times each `m.field(out)` inside those calls. It includes
  density deposition, the multigrid and James solves, differentiation
  and gathering the nodal potential and acceleration.
* `hydro_s` is the remainder of `advance_s`. It includes the DG and FV
  gas updates, limiters, gravitational source and work terms, surface
  transport, thermal repairs, momentum projection and RK mixing.

The [timing script](nodal_gravity_timing.py) runs each pair serially.
It discards one warmup per case and solver. Following the principle of
[interleaved repetitions](https://github.com/google/benchmark/blob/main/docs/random_interleaving.md),
it alternates which solver runs first, giving each three first starts.
The driver checks the case, stages, field solves, retries, limiter counts,
SIMD coverage, density change and mass and energy balances.

To repeat on Linux, select an available CPU and leave its SMT sibling idle.
After building the two Release targets, run

```sh
ASTROTIGER_SURFACE=scalar ASTROTIGER_GRAVITY_SMOOTHER=scalar OMP_NUM_THREADS=1 \
    taskset -c 11 python3 benchmark/nodal_gravity_timing.py \
    build/nodal_star_multigrid build/nodal_star_multigrid_simd \
    timings.csv --repeats 6 --large > timing_summary.csv
```

The table gives median milliseconds for each complete evolution. Speedups
are medians of paired scalar time divided by SIMD time. Every column is
summarized independently, so the median component times need not add
exactly to the median total. For the ten-case aggregate, first sum all ten
times within each repeat. The aggregate covers 440 Euler stages.

| Case | Flux | Scalar hydro | SIMD hydro | Scalar gravity | SIMD gravity | Scalar total | SIMD total | Hydro speedup | Total speedup |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Static, 8³ | LLF | 171.6 | 161.8 | 370.8 | 374.4 | 542.3 | 536.0 | 1.064× | 1.014× |
| Static, 8³ | HLLC | 198.8 | 177.4 | 370.9 | 374.3 | 570.0 | 551.7 | 1.120× | 1.032× |
| Expansion, 8³ | LLF | 171.5 | 162.5 | 372.3 | 376.8 | 543.5 | 539.3 | 1.061× | 1.014× |
| Expansion, 8³ | HLLC | 196.7 | 176.5 | 373.4 | 375.4 | 570.3 | 551.9 | 1.109× | 1.028× |
| Translation, 8³ | LLF | 172.9 | 163.5 | 372.6 | 376.1 | 545.5 | 539.1 | 1.057× | 1.011× |
| Translation, 8³ | HLLC | 199.1 | 179.6 | 372.7 | 375.0 | 572.0 | 555.3 | 1.110× | 1.031× |
| Supplied spin, 8³ | LLF | 366.2 | 338.7 | 467.2 | 469.1 | 832.4 | 806.9 | 1.079× | 1.030× |
| Supplied spin, 8³ | HLLC | 445.3 | 387.4 | 466.4 | 471.2 | 912.9 | 861.2 | 1.142× | 1.058× |
| Recovered spin, 8³ | LLF | 386.9 | 352.2 | 467.7 | 468.4 | 855.0 | 821.1 | 1.081× | 1.029× |
| Recovered spin, 8³ | HLLC | 465.0 | 416.9 | 464.7 | 472.5 | 929.5 | 889.1 | 1.115× | 1.048× |
| Ten 8³ cases | all | 2777.0 | 2527.8 | 4102.6 | 4139.0 | 6875.6 | 6664.4 | 1.101× | 1.032× |
| Recovered spin, 16³ | HLLC | 815.0 | 632.1 | 604.5 | 600.6 | 1419.5 | 1232.7 | 1.293× | 1.152× |

For the 8³ suite, paired total speedups ranged from 1.031× to 1.034×.
Gravity took a median 59.7% of scalar time and 62.2% of SIMD time.

For the 16³ spot check, paired total speedups ranged from 1.135× to 1.177×.
Gravity took a median 42.5% of scalar time and 48.8% of SIMD time.

The ranges give the observed minimum and maximum across six pairs. They
are not confidence intervals. All measured cases retained the previous
mass, energy, density and limiter results at CSV precision.

The 8³ cases put 32 of 512 elements per stage in full SIMD packs.
The 16³ check put 552 of 4,096 in full packs. Those runs used scalar
free-surface and interelement Riemann solves. The identical gravity
algorithm occupies a large share of each step, so speeding up interior
DG has a smaller effect on the full evolution. The single 16³ case
cannot establish a general scaling trend.
