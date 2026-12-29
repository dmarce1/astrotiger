# Pressureless dust with implicit Epstein drag

The gas and every fixed grain size carry their own density and momentum.
Only the gas has pressure and internal energy. All sizes occupy one dust
mesh that can be finer or coarser than the gas. Radiation is optional and
has its own mesh. The [local solver](include/dust.hpp) uses the RK or ADER
gas driver on a periodic unit cube. Transport and drag are split to first
order in time.

## Run the gas and dust example

From a configured build directory, build the example and its checks.

~~~sh
cmake --build . --target dust_hydro dust_tests dust_m1_tests
./dust_hydro 4 8 0.001 2 0.05
./dust_hydro 4 8 0.001 2 0.05 8 0.05
./dust_hydro 8 4 0.001 2 0.05 3
ctest -R '^Dust[.]' --output-on-failure
~~~

The arguments are gas width, dust width, radius, intrinsic grain density,
final time, optional number of sizes and optional maximum radius. Use code
units throughout. The first example is the no-argument default. One bin
uses the specified radius exactly.

For multiple bins the two radii bound equal intervals in $\log a$.
The upper bound defaults to 50 times the lower bound. The example samples
each interval at its geometric center and assigns the mass integral of
the [Mathis, Rumpl & Nordsieck distribution](https://adsabs.harvard.edu/pdf/1977ApJ...217..425M),
$dn/da\propto a^{-3.5}$. With a common material density this gives bin
masses proportional to $\sqrt{a_{\rm hi}}-\sqrt{a_{\rm lo}}$. Increasing
the bin count preserves the total dust density. The gas starts at rest.
A sinusoidal dust concentration moves in the positive z direction. The
example checks gas mass, each bin mass and total momentum and prints
mass-weighted velocities.

## Configure an arbitrary mixture

The solver accepts any positive grain radii and material densities and
copies the ordered list. Each bin can start with its own spatial profile
and velocity. This two-bin example uses an eight-cell width regardless
of the gas resolution.

~~~cpp
#include <array>
#include <cstddef>

#include "dust.hpp"

void step(amr::Hydro3D& gas, double end) {
    std::array sizes{dust::Grain{.001, 2.}, dust::Grain{.01, 2.}};
    dust::Mesh grains(8, sizes.size());
    for (std::size_t i = 0; i < grains.size(); ++i) {
        grains(i, 0) = {.025, {0., 0., .000625}};
        grains(i, 1) = {.075, {0., 0., .001875}};
    }
    dust::Hydro solver(gas, grains, sizes);
    double t = 0;
    while (t < end)
        t += solver.advance(t, end);
}
~~~

A runtime vector works in place of the array. `Mesh::size()` counts
spatial cells, `bins()` counts sizes, and `cell(i)` returns a span over
the bins at a cell. `grains[i]` addresses bin zero. Existing single-size
calls with `Mesh(width)` and a single `Grain` continue to work.

## Independent meshes

Each dust bin uses four doubles per cell for density and momentum.
The local mesh reuses one single-bin transport buffer. Gas may refine
or coarsen between steps. At each configured gas level the larger width
must be an integer multiple of the smaller one, so every intersection
is a whole fine cell. Ratios can exceed two. The constructor rejects
non-nested widths. Drag traverses the patch index without a common
finest-level array or stored overlap graph.

To use an existing gas plus M1 simulation, construct the dust solver with
the same gas object and call `solver.advanceWith(coupled, t, end)` in place
of `solver.advance(t, end)`. The driver advances gas once and handles its
own radiation cycles. Dust transport and drag use the accepted physical
interval. The gas and radiation grids retain their
[existing refinement rules](benchmark/amr_radiation_hydro.md).
[Three-grid tests](tests/test_dust_radiation.cpp) use gas/dust/M1 widths
4/8/2 and 8/2/4, including gas regridding. Radiation acts only on gas.
No grain opacity, radiative force on grains or dust temperature is supplied.

## Transport and drag

The [finite-volume step](include/dust_transport.hpp) uses
[Paardekooper & Mellema, §§2.2–3.1, Eqs. 9, 12 and 17](https://arxiv.org/pdf/astro-ph/0603132#page=3).
An expanding interface has zero flux. For converging streams the sign
of the square-root-density weighted velocity selects the donor. A
stationary collision averages the incident fluxes. The timestep uses the fastest bin and satisfies
$\Delta t\max\|\mathbf v_d\|_1/\Delta x_d\le 1/2$.
Empty cells carry zero momentum. A single velocity per cell cannot
resolve crossing grain streams. Mixing during transport can dissipate
resolved dust kinetic energy. Only drag dissipation heats the gas.

The linear subsonic Epstein force density on the gas is
$K(\mathbf v_d-\mathbf v_g)$ with

$$
K = \frac{\rho_g\rho_d}{a\rho_\bullet}
    \sqrt{\frac{8P_g}{\pi\rho_g}} .
$$

The dust receives the opposite force. The thermal speed is frozen at the
start of the source step and uses the ideal-gas pressure recovered from
the cell mean, including the dual-energy fallback. Subcell velocity
variance can contribute to this pressure estimate. Velocities are fully
implicit. In a uniform box the slip decreases by
$[1+\Delta t K(1/\rho_g+1/\rho_d)]^{-1}$ per step. This remains stable
when the stopping time is shorter than the transport step. Accuracy
during relaxation still requires temporal resolution.

[Krapp et al.](https://arxiv.org/abs/2310.04435) eliminate multiple
dust momenta in an implicit gas solve. Here a coarse cell of either
phase shares one unknown velocity with all its fine neighbors through
the drag terms. For each fine cell $l$ let $f_l=V_l/V_c$,
$m_l=f_l\rho_l$, $z_l=\Delta t K_l/\rho_l$ and $b_l=z_l/(1+z_l)$.
Eliminating the fine velocities gives

$$
\Delta\mathbf v_c =
\frac{\sum_l m_l b_l (\mathbf v_l-\mathbf v_c)}
{\rho_c+\sum_l m_l b_l},\qquad
\Delta\mathbf v_l=b_l(\mathbf v_c+\Delta\mathbf v_c-\mathbf v_l).
$$

This takes two passes and constant storage per group. Strong drag
drives the entire group to its mass-weighted velocity. Updating the
coarse cell separately for each overlap would make the result depend
on traversal order.

The gas receives the loss of kinetic energy, as in the backreaction
treatment of [McKinnon et al., §2](https://arxiv.org/pdf/1912.02825#page=2).
Taking the dot product of the discrete momentum equations with the new
velocities gives a nonnegative expression per coarse volume,

$$
Q=\tfrac12 \rho_c|\Delta\mathbf v_c|^2 +
\tfrac12 \sum_l m_l b_l(2-b_l)
|\mathbf v_c+\Delta\mathbf v_c-\mathbf v_l|^2 .
$$

For fine gas, each leaf receives its own term and a share of the coarse
term proportional to $m_l b_l$. A constant velocity shift updates all
DG momentum and energy modes. The heat increment and the corresponding
change in the entropy tracer are applied to the means. This approximates
the thermal source within a nonuniform DG cell. The drag checks cover
the two nesting directions, counterflows, the stiff limit, mass,
momentum, energy and the tracer. This model omits gravity on grains,
supersonic corrections, grain collisions, growth and destruction.

## Simultaneous drag across sizes

The [shared source kernel](include/dust_drag.hpp) uses the same frozen
gas state for all bins. With gas coarser than or coincident with dust,
the index $l$ in the preceding elimination runs over every overlapping
cell **and** size. Each bin has its own $b_l$. The gas is advanced once
and heated once. Sequential gas solves for separate sizes would change
the result when the bins are reordered.

With coarse dust, every gas leaf $i$ overlaps every size $k$. For the
current linear Epstein law the impulse weights per coarse volume factor
as $\Delta t P_i Q_k$, where

$$
M_i=f_i\rho_{g,i},\quad P_i=M_i v_{{\rm th},i},\quad
D_k=\rho_{d,k},\quad Q_k=D_k/(a_k\rho_{\bullet,k}).
$$

Write $P=\sum_i P_i$, $Q=\sum_k Q_k$ and $b(z)=z/(1+z)$. The fractions
are $r_i=b(\Delta t\,v_{{\rm th},i}Q)$ and
$b_k=b(\Delta t\,P/(a_k\rho_{\bullet,k}))$. If $U$ and $V$ denote the
new gas and dust velocity means weighted by $P_i$ and $Q_k$, respectively,
the backward Euler updates are

$$
\Delta u_i=r_i(V-u_i),\qquad \Delta v_k=b_k(U-v_k).
$$

Let $A=\sum_i M_i r_i$, $B=\sum_k D_k b_k$, and let $\bar u$ and $\bar v$
be the old means with these weights. Substitution into the two mean
equations gives

$$
\alpha=\frac{\sum_i P_i r_i}{P},\quad
\beta=\frac{\sum_k Q_k b_k}{Q},\qquad
U=\frac{A\bar u+\alpha B\bar v}{A+\alpha B},\quad
V=\frac{\beta A\bar u+B\bar v}{\beta A+B}.
$$

This takes linear work in the sum of the number of gas leaves and bin
count. The denominators stay positive in the stiff limit. Empty cells
skip drag. A single occupied size uses the original reduction.

Each gas leaf receives its own $M_i r_i(2-r_i)|V-u_i|^2/2$ contribution
per coarse volume. The remainder is shared in proportion to $M_i r_i$,

$$
\frac12\sum_k D_k |\Delta v_k|^2
+\Delta t\,P\sum_k Q_k |v'_k-V|^2 .
$$

The variance term accounts for the different final velocities of the
sizes. This follows by expanding the pairwise squared slips around $V$.
The implementation uses a [weighted incremental variance](https://www.osti.gov/servlets/purl/1427275)
of the residual velocities to keep the heat nonnegative even with large
bulk motion. This reduction relies on a common dust mesh and the separable
linear law. It does not model collisions or mass exchange between bins.

## Distributed adaptive meshes

The [HPX pilot](include/amr_dust_run.hpp) advances gas and dust on
independent periodic octrees. Set `DustParameters::grain` to the first
size and `additionalGrains` to the rest in order. For a lower-level
`LeafMesh`, pass the count after the owner-reversal flag. Access
`mesh.cell(patch, i)[k]` or the flat cell-major `mesh.state(patch)`.
Each peer packet groups all sizes for the same cells. Gas means and
geometry are shared. The sum of the bin densities controls dust refinement.
Transport and restriction conserve each bin's mass independently.

Single-size checkpoints retain the v1 and v2 layouts. The v3 multigrain
layout stores the ordered grain parameters and four conserved fields
per size per dust cell. Restart requires the same ordered list and may
change the owner layout. The [adaptive checks](benchmark/amr_dust_slip/README.md)
describe how to register the optional HPX targets. The three-mesh M1
driver above is local. The adaptive pilot couples gas and dust only.

## Heated box check

The [box tests](tests/test_dust.cpp) follow the homogeneous slip problem
of [Laibe & Price](https://arxiv.org/abs/1106.1736) and also check a
temperature-dependent rate. With both densities equal to one, slip $w$
and gas thermal energy density $e$, conservation gives
$e_\infty=e+w^2/4$. Let $\lambda_\infty$ be the inverse relative stopping
time at $e_\infty$. Substitution into the drag equation yields
$z'=\lambda_\infty(1-z^2)$ for $z=\sqrt{e/e_\infty}$. The resulting
reference is

$$
w(t)=\frac{w(0)}{\cosh(\lambda_\infty t)+z(0)\sinh(\lambda_\infty t)} .
$$

Doubling the step count from 16 through 128 should halve the slip error
at fixed final time.


The multigrain tests also check the discrete impulse of every overlap
and the damped acoustic mode of [Benítez-Llambay et al., equations
41–48](https://arxiv.org/pdf/1811.07925#page=8). The wave uses the
adiabatic sound speed and the equilibrium Epstein rates. The gas and
two dust populations start in the same traveling eigenmode.
