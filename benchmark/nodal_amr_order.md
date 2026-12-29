# Subcycled nodal Euler convergence

## Contact crossing two level boundaries

Run a periodic unit square with coarse cells on the first half of an axis
and cells refined by a factor $r$ on the other half. The interface at
$1/2$ carries material from coarse to fine. At the periodic seam the
direction reverses relative to the two grids. Freeze the patches so the
test isolates subcycling, flux exchange, limiting and refluxing.

Set $p=1$, $\gamma=5/3$ and
$\rho=1+0.2\sin(2\pi(z-t))$. For the normal wave use
$z=x+0.073$ and $\mathbf{v}=(1,0)$. For the tilted wave use
$z=y+x+0.137$ and $\mathbf{v}=(0.25,0.75)$, with the level cut
normal to $y$. Both translate at unit speed in $z$. Advance to $t=0.08$
with the driver CFL, including the first RK half step and clipping the
final step. The fine level takes $r$ steps per parent step.

Measure density error at every active Q3 node using the tensor Lobatto
weights and physical cell areas. The global norms are $L_1$ and $L_2$.
On each level, divide the absolute error integral over the cells touching
either cut by their total area. These one-cell strips shrink with $h$.
Omitting that division would inflate the local convergence order by one.
For each doubling of the coarse width $W$, the reported rate is
$\log_2(E_W/E_{2W})$. The test also checks positive states, pressure
equilibrium, conservation of the initial discrete mass and energy, and
the number of DG updates.

## Results

At commit `64e95ba1`, the normal wave with $r=2$ lost order at the
interface. On the last doubling (32 to 64) the fine-side mean error
only halved with either integrator. The coarse side was already accurate
for ADER. The baseline used GCC with `-O3 -march=native -fno-fast-math
-ffp-contract=off` on Sagan.

| Method | $W$ | Global $L_1$ | Coarse strip | Fine strip |
|---|---:|---:|---:|---:|
| RK | 16 | 1.75886e-4 | 4.95219e-4 | 7.58468e-4 |
| RK | 32 | 4.89258e-5 | 2.87312e-4 | 3.96843e-4 |
| RK | 64 | 1.36874e-5 | 1.82994e-4 | 2.01080e-4 |
| ADER | 16 | 2.53378e-6 | 5.09164e-7 | 1.20100e-5 |
| ADER | 32 | 3.92269e-7 | 2.03880e-8 | 4.95928e-6 |
| ADER | 64 | 8.45173e-8 | 7.90587e-10 | 2.51718e-6 |

Using the parent CFL unchanged with the new RK prediction gave good
density rates at widths 16 and 32 but failed the tilted-wave pressure
check at width 64. The maximum pressure error grew from $4.0\times10^{-12}$
on cycle 8 to $2.1\times10^{-6}$ on cycle 24. The parent needs the fine
donor for its entire interval. Applying the RK CFL on that donor's
spacing reduces the parent interval by $r$ and maintains $r$ child steps
per parent step. This costs extra RK updates when several levels are
active. The ADER and synchronized time steps are unchanged.

The corrected solver used the same compiler flags on MrCharlie. The
following rates are base-two log ratios of the reported errors on
successive meshes. Each interface column is a mean absolute error rate
over both cuts on that level.

| Wave | Ratio | Method | Widths | Global $L_1$ | Global $L_2$ | Coarse strip | Fine strip |
|---|---:|---|---|---:|---:|---:|---:|
| Normal | 2 | RK | 16 → 32 | 4.00 | 3.87 | 5.06 | 5.42 |
| Normal | 2 | RK | 32 → 64 | 4.06 | 4.03 | 4.98 | 6.05 |
| Normal | 2 | ADER | 16 → 32 | 4.02 | 3.91 | 5.10 | 5.00 |
| Normal | 2 | ADER | 32 → 64 | 4.05 | 4.04 | 4.88 | 4.26 |
| Tilted | 2 | RK | 16 → 32 | 3.84 | 3.76 | 3.92 | 3.78 |
| Tilted | 2 | RK | 32 → 64 | 4.16 | 4.21 | 4.11 | 4.79 |
| Tilted | 2 | ADER | 16 → 32 | 4.49 | 5.00 | 4.42 | 3.94 |
| Tilted | 2 | ADER | 32 → 64 | 4.15 | 4.20 | 4.10 | 4.74 |
| Normal | 3 | RK | 16 → 32 | 4.00 | 3.87 | 5.07 | 4.58 |
| Normal | 3 | ADER | 16 → 32 | 4.02 | 3.91 | 5.10 | 4.18 |

At width 64 the normal-wave global density errors fell to
$4.73\times10^{-9}$ for RK and $4.49\times10^{-9}$ for ADER.
The tilted RK case took 47 parent cycles instead of 24, with maximum
pressure error $5.11\times10^{-15}$. A longer tilted check at width 16
ran for 74 parent cycles to $t=0.5$ and kept that error below
$5.3\times10^{-15}$. The test requires pressure error below $10^{-10}$
and observed orders of at least 3.7 in all four measures from width 32
onward.

With the cuts between two HPX owners, both waves matched the serial
solution bit for bit on widths 8, 16 and 32 at $r=2$. A separate
two-owner tilted contact check with both LLF and HLLC internal fluxes
also matched serial at width 64, including all 819,200 field values
per run. The largest absolute drift in any of the five conserved
integrals across that study was below $7\times10^{-16}$.

These are observed rates for fixed interfaces on smooth data. Local
rates can exceed the design order when the leading error is small at
the cut. Shocks, moving interfaces and regridding require separate tests.

## Reproduction

With testing enabled, build and run the serial study.

```sh
cmake --build build --target check_nodal_convergence
ctest --test-dir build -R '^NodalAmr\.Convergence$' -V
./build/check_nodal_convergence --extended
```

The extended run includes width 64 for $r=2$ and a normal wave along
$y$ at $r=3$. With a two-locality HPX launcher configured, the owner
check exercises the same mixed-level operator through the production
dispatch. It verifies that both cuts cross owners and compares every
conserved component at every node against the serial result.

```sh
cmake --build build --target check_nodal_order_owners
ctest --test-dir build -R '^AmrDistributed\.NodalOrderOwners$' -V
```

## Interface data

The previous RK update used a fixed fine trace while taking the coarse
step, then interpolated linearly between two coarse endpoints. A boundary
value evaluated at the physical stage time generally differs from the
input to that RK stage. Following the stage prediction and conservative
correction approach of [Hoang et al.](https://arxiv.org/abs/1905.09705),
the RK update constructs the input for each SSPRK(10,4) stage in both
directions. For the local volume operator $f$ scaled by the parent time
step, its expansion uses the four terms $f$, $f'f$, $f'(f'f)$ and
$f''(f,f)$. Their coefficients are $c$, $Ac$, $A^2c$ and $A(c^2)/2$
for a full parent interval, with the square taken componentwise. A child
first translates by its elapsed fraction of the parent interval and then
uses the coefficients for its shorter step. Refluxing retains the
time-integrated fine flux on both sides.

Each owner sends a donor cell once for consecutive subfaces sharing that
cell and peer. Its 16 states require less data than five four-node face
arrays. The receiving owner constructs the expansion. No RK stage needs a
separate exchange with the other level. Inadmissible probes fall back to
constant-in-time data. ADER continues to sample its coarse space-time
predictor at the fine quadrature times.

Both methods used face densities for the limiter across the level cut.
On a continuous wave two Lobatto endpoints sample the same point.
Including the adjacent element's nodal range gives the density limiter
two-sided information while the levels advance at different times.
The change leaves the element-interior correction, cubic curvature
allowance and positivity checks in place.
