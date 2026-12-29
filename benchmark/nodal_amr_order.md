# Subcycled nodal Euler convergence

## Contact crossing two level boundaries

Run a periodic unit square with coarse cells on the first half of an axis
and cells refined by a factor $r$ on the other half. The interface at
$1/2$ carries material from coarse to fine. At the periodic seam the
direction reverses relative to the two grids. Freeze the patches so the
test isolates subcycling, flux exchange and limiting.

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

The previous RK coupling extrapolated a fine donor over a full parent
interval and corrected the parent endpoints after both levels advanced.
At the full coarse CFL the tilted wave at $W=64$ showed a pressure error
of $4.0\times10^{-12}$ on cycle 8 and $2.1\times10^{-6}$ on cycle 24.
Commit `81717206` divided the parent step by $r$ to limit this
growth. At $r=2$ that took 47 parent steps and 94 child steps.

The current scheme advances the children first. For this hierarchy the
parent uses
$$
\Delta t_c = \min\left(t_{\rm end}-t,\,
\frac{C}{W\sum_d\max_{\text{all nodes}} (|v_d|+c_s)}\right),
\qquad \Delta t_f = \Delta t_c/r.
$$
SSPRK(10,4) uses $C=3/7$ at startup and $6/7$ thereafter. ADER uses
$1/7$. The tests check the step against this expression on every cycle.
The owner test rejects any retries on the smooth waves.

The full-CFL solver used the same compiler flags on MrCharlie. The
following rates are base-two log ratios of the reported errors on
successive meshes. Each interface column is a mean absolute error rate
over both cuts on that level.

| Wave | Ratio | Method | Widths | Global $L_1$ | Global $L_2$ | Coarse strip | Fine strip |
|---|---:|---|---|---:|---:|---:|---:|
| Normal | 2 | RK | 16 → 32 | 4.00 | 3.87 | 5.01 | 5.01 |
| Normal | 2 | RK | 32 → 64 | 4.06 | 4.03 | 4.93 | 5.93 |
| Normal | 2 | ADER | 16 → 32 | 4.02 | 3.91 | 5.10 | 5.00 |
| Normal | 2 | ADER | 32 → 64 | 4.05 | 4.04 | 4.88 | 4.26 |
| Tilted | 2 | RK | 16 → 32 | 3.84 | 3.77 | 3.92 | 3.76 |
| Tilted | 2 | RK | 32 → 64 | 4.16 | 4.21 | 4.10 | 4.81 |
| Tilted | 2 | ADER | 16 → 32 | 4.49 | 5.00 | 4.42 | 3.94 |
| Tilted | 2 | ADER | 32 → 64 | 4.15 | 4.20 | 4.10 | 4.74 |
| Normal | 3 | RK | 16 → 32 | 3.99 | 3.87 | 5.01 | 4.12 |
| Normal | 3 | ADER | 16 → 32 | 4.02 | 3.91 | 5.10 | 4.18 |

At width 64 the normal-wave global density errors fell to
$4.73\times10^{-9}$ for RK and $4.49\times10^{-9}$ for ADER.
The tilted RK case took 24 parent cycles and 48 child steps. At width
64, the first step was 0.00172288582069 and the second was
0.00344577212031. Each step matched the independent CFL calculation.
The peak pressure error over the run was $1.22\times10^{-13}$ with LLF
subcells and $2.92\times10^{-13}$ with HLLC subcells. A longer tilted
test at width 16 ran for 37 parent cycles to $t=0.5$ with peak pressure
error $1.40\times10^{-13}$. The tests require pressure error below
$10^{-10}$ and observed orders of at least 3.7 in all four measures
from width 32 onward.

With the cuts between two HPX owners, both waves matched the serial
solution bit for bit on widths 8, 16 and 32 at $r=2$. The owner test
also checks all four convergence rates and the longer tilted run.
A separate two-owner check with both LLF and HLLC subcells matched
the serial tilted wave through width 64, including all 819,200 field
values per run at that width. Across 18 cases the largest absolute
drift in any of the five conserved integrals was below $5.4\times10^{-16}$.

These are observed convergence rates for smooth waves at fixed
interfaces. A separate moving-mesh Sod restart test checked the
prescribed lower bounds and conservation with both subcell solvers.
The bounded runs had zero shortfall, unpaid corrections or retries.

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

[Hoang et al., section 3 and appendix B](https://arxiv.org/abs/1905.09705)
use RK stage prediction and conservative flux correction for local
time stepping. Here the predictor uses the coarse element's local
volume operator $f$ scaled by the parent step. For each SSPRK(10,4)
stage the coefficients of $f$, $f'f$, $f'(f'f)$ and $f''(f,f)$ are
$c$, $Ac$, $A^2c$ and $A(c^2)/2$, with the square taken componentwise.
A child first translates by its elapsed fraction of the parent interval
and then uses the coefficients for its shorter step. Stages at the same
physical time can have different inputs.

The flux correction below is specific to this implementation.
At a fine face node, let $F_{si}$ be the HLLC flux at stage $i$ of
child step $s=0,\ldots,r-1$. Let $B_{si}$ be the physical normal flux
of the coarse predictor at the same child stage. With parent-normalized
time $x_{si}=(s+c_i)/r$ and $L(x)=2x-1$, the child accumulates

$$
M=\sum_{s,i}\frac{b_i}{r}F_{si}, \qquad
S=3\sum_{s,i}\frac{b_i}{r}L(x_{si})(F_{si}-B_{si}).
$$

The slope $S$ measures the difference between fluxes evaluated at
identical stages. Subtracting a slope sampled at parent stages instead
gave a fine-strip rate of 3.686 at $r=3$, below the 3.7 test threshold.

Let $B_i$ be the physical normal flux of the coarse prediction for
parent stage $i$. The parent uses

$$
G_i=B_i+\left(M-\sum_j b_j B_j\right)+L(c_i)S.
$$

The constant adjustment fixes the integral, while the slope distributes
the mismatch across stages. Since $\sum b_i=1$, $\sum b_iL(c_i)=0$
and $\sum b_i L(c_i)^2=1/3$, the stage fluxes satisfy
$\sum b_iG_i=M$ and $3\sum b_iL(c_i)(G_i-B_i)=S$ up to roundoff.
Each subface contributes its area-weighted restriction to the parent.
In a separate $W=8$ full-CFL probe, correcting only the mean of $B_i$
let the tilted-wave pressure error exceed $10^{-4}$ by cycle 27.

The bounded Sod policies have an additional constraint. At a prescribed
floor, a time slope can turn an incoming mean flux into an outgoing
stage flux. The first full-CFL test violated a floor by a relative
$2.95\times10^{-4}$. If any initial coarse trace node on a subface is at
the density, pressure or tracer floor within roundoff, the parent uses
$G_i=M$ at every stage on that subface. This keeps the same integral and
step length. The standard cubic policies do not prescribe those floors.

Across owners the coarse side sends a 16-node donor cell once for
consecutive subfaces sharing that cell and peer. Both owners construct
the same predictor. The fine side returns the two four-node arrays $M$ and $S$
and two density bounds per subface. These two exchanges per parent
interval replace the previous three, with no extra storage per mortar.
Inadmissible probes fall back to constant-in-time data. ADER continues
to sample its coarse space-time predictor at the fine quadrature times.

Both methods use the neighboring cell to bound density at a level cut.
On a continuous wave two Lobatto endpoints sample the same point.
Including the adjacent element's nodal range gives the density limiter
two-sided information while the levels advance at different times.
The change leaves the element-interior correction, cubic curvature
allowance and positivity checks in place.
