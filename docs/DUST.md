# Pressureless dust with implicit Epstein drag

The gas and every fixed grain size carry their own density and momentum.
Only the gas has pressure. Each grain size has a thermal energy field
for [multigroup heating and cooling](#grain-temperatures-and-multigroup-m1).
All sizes occupy one dust
mesh that can be finer or coarser than the gas. Radiation is optional and
has its own mesh. The [local solver](../include/dust.hpp) uses the RK or ADER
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

Each bin uses five doubles per cell for density, momentum and thermal energy.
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
[existing refinement rules](../benchmark/amr_radiation_hydro.md).
[Three-grid tests](../tests/test_dust_radiation.cpp) use gas/dust/M1 widths
4/8/2 and 8/2/4, including gas regridding. In this
mode radiation acts on the gas and grains couple to gas through drag.
For direct radiation forces use the driver below.

## Direct radiation pressure by grain size

Build the illuminated box and the local and resident checks with

~~~sh
cmake --build . --target dust_radiation dust_m1_tests check_dust_radiation_owners
./dust_radiation 4 8 2 .05 .001 1 .01 .5 .05 .1
ctest -R '^(Dust[.](IndependentMeshes|OwnerRadiation)|AmrDistributed[.]DustRadiation)$' --output-on-failure
~~~

The first four arguments are gas, dust and M1 widths and the end time.
Each remaining pair gives the radius and pressure efficiency of one size.
The box starts with stationary gas and grains, equal dust mass in each
bin, material density 2, a total dust-to-gas mass ratio of 0.01 and a
uniform flux in the positive z direction. Only grains intercept light.
The program reports each bin velocity, the gas velocity and the integrated
momentum and energy errors. The two-locality test uses the configured
HPX launcher.

The [local driver](../include/dust_radiation.hpp) accepts a runtime array
of optics in the same order as the grains. The fields are scattering
efficiency, scattering asymmetry and absorption efficiency. Supply
gas-only opacities to avoid counting grain extinction twice.

~~~cpp
#include <array>

#include "dust_radiation.hpp"

void illuminate(amr::Hydro3D &gas, amr::M1Mesh &light, double end) {
    std::array const sizes{dust::Grain{.001, 2.}, dust::Grain{.01, 2.}};
    std::array const optics{dust::Optics{1.}, dust::Optics{.8, .5, .1}};
    dust::Mesh grains(8, sizes.size());
    for (std::size_t i = 0; i < grains.size(); ++i)
        for (auto &bin : grains.cell(i)) bin.rho = .005;
    dust::RadiationHydro driver(gas, grains, sizes, light, optics, 1., Opacities{}, 2.);
    double t = 0;
    while (t < end) t += driver.advance(t, end);
}
~~~

Initialize gas and light before constructing the driver. The last three
arguments give the mean molecular weight, gas opacity and reduced-speed
ratio $R=c/\hat c$. With transparent grains the driver uses the existing
gas–M1 step and dust drag. With active grains it transports gas and dust
once per accepted gas interval. Each M1 cycle advances light, applies
the existing gas opacity, transfers pressure to the grains and applies
implicit Epstein drag. For a source-only step call `driver.exchange(dt)`.
Use `dust::Radiation(mesh, sizes, light, optics, R).exchange(dt)` to
isolate just the radiation–grain exchange.

### Source equations and limits

The [pressure kernel](../include/dust_radiation_pressure.hpp) uses the
cross section in [McKinnon et al., Eq. 12](https://arxiv.org/pdf/1912.02825#page=3).
The pressure opacity per unit mass of size $i$ is

$$
\kappa_i = \frac{3 [Q_{\rm abs,i}+(1-g_i)Q_{\rm sca,i}]}{4a_i\rho_{\bullet,i}}.
$$

This is a gray model of stationary scatterers with mechanical work.
Absorption assumes immediate isotropic re-emission into the same field.
The model has no grain temperature, frequency redistribution or
velocity-dependent radiation drag. It uses the leading flux term in
[Soliman et al., §2.2](https://arxiv.org/pdf/2406.09602#page=3).
Use it for slow grains where the incident flux dominates the comoving
velocity correction. A zero incident flux exerts zero pressure.

M1 stores $\mathbf H=\mathbf F/c$. Angular brackets below are volume
averages on the indicated cell. For radiation cell $r$ and dust cell $d$,

$$
\chi_r=\left\langle\sum_i\rho_i\kappa_i\right\rangle_r,\quad
\mathbf H'_r=\frac{\mathbf H_r}{1+c\Delta t\,\chi_r/R},\quad
\mathbf I_d=\Delta t\langle\mathbf H'\rangle_d,\quad
\Delta\mathbf p_{di}=\rho_{di}\kappa_i\mathbf I_d .
$$

All bins see the same attenuated field. The radiation energy debit is

$$
E_r-E'_r = \frac{\Delta t}{R}\mathbf H'_r\cdot
\left\langle\sum_i\kappa_i(\mathbf p_i+\tfrac12\Delta\mathbf p_i)\right\rangle_r .
$$

The midpoint includes all rays in the dust cell before any work is
calculated. Summing the work therefore gives the change in dust kinetic
energy even for opposing beams. The source conserves volume-integrated
material momentum plus $R\mathbf H/c$, and material energy plus $R E$.
The kicked dust momentum enters the right-hand side of the backward
Euler Epstein solve. Drag dissipates relative motion into gas heat.
The work and drag heating are split to first order. Resolve strong
acceleration with shorter steps for accurate heating. A nonfinite or
nonrealizable radiation result rejects the radiation–dust source before
publication. This veto does not roll back a preceding transport or
gas source step.

The local map integrates actual cell intersections with integer endpoints,
including nonnested dust and light widths and radiation regrids. The
gas–dust and gas–light restrictions above still apply. Scratch space
is one vector per dust cell and four scalars per light cell, independent
of bin count. There is no common finest grid.

## Grain temperatures and multigroup M1

Build the [closed-box example](../benchmark/dust_thermal.cpp) and the checks.

~~~sh
cmake --build . --target dust_thermal_demo dust_thermal_tests check_dust_thermal_owners
./dust_thermal_demo 2 6 4 3 5 .04
./dust_thermal_demo 4 2 8 1 1 .02
ctest -R 'Dust[.](Multigroup|OwnerThermal)|AmrDistributed[.]DustThermal' --output-on-failure
~~~

The arguments are gas width, dust width, radiation width, number of
grain sizes, number of frequency groups and final time. The first example
uses three sizes and five bands. Most photons start in the highest band.
The output gives mass-weighted grain temperatures, band energies and
volume-integrated conservation errors.

The optional final argument names a whitespace-delimited material table in
code units. Omitting it selects synthetic coefficients. Both formats use
$G-1$ strictly increasing positive band edges in $h\nu/k_B$. The outer
edges are zero and infinity. Each optical row contains $G$ triples of
absorption efficiency, scattering efficiency and scattering asymmetry
in ascending frequency order.

* **Constant properties.** Start with the band edges. For each grain size,
  supply its radius, material density, specific heat and one optical row.
* **Temperature-dependent properties.** Start with `thermal_v2` and the band
  edges. For each grain size, supply its radius, material density and knot
  count. Follow with one line per knot giving temperature, specific heat
  and one optical row. Start at zero temperature and increase strictly.
  Specific heat must be positive for positive temperatures. The code
  interpolates linearly in temperature and holds the last values above
  the final knot.

For two sizes and two groups, save the following as `grains.txt` and run
`./dust_thermal_demo 2 6 4 2 2 .01 grains.txt`. The first size has two
temperature knots and the second has three.

~~~text
thermal_v2
1
.005 2 2
0      1   .3 .02 .1   1  .10 .2
.001   2   .4 .04 .2   .6 .15 .3
.010 2 3
0      1   .2 .10 0    .8 .10 .2
.0001  1.1 .3 .12 .1   .7 .12 .3
.001   1.5 .4 .15 .2   .5 .14 .4
~~~

For physical inputs, reduce [material cross sections](https://www.astro.princeton.edu/~draine/dust/dust.diel.html)
to band efficiencies using the intended spectrum and units.

### Solver interface

Link the CMake target `dust_thermal`. Use
[the thermal driver](../include/dust_thermal_hydro.hpp) as follows.

~~~cpp
dust::ThermalModel model(sizes, upper, tables, ratio);
dust::Mesh mesh(dustWidth, model.bins());
for (std::size_t i = 0; i < mesh.size(); ++i)
    for (std::size_t k = 0; k < model.bins(); ++k) {
        auto &u = mesh(i, k);
        u.rho = initialDensity(i, k);
        u.thermal = u.rho * model.energy(k, initialTemperature(i, k));
    }
dust::ThermalHydro solver(gas, mesh, light, model, mu, accommodation);
double const step = solver.advance(time, stop);
double const T = model.temperature(mesh(0, 0), 0);
~~~

`upper` contains all $G$ upper bounds, including positive infinity.
Each `dust::MaterialTable` in `tables` holds the temperature knots, specific
heats and optics for one size. The C++ field `tables[k].optics[j * G + g]`
uses `Optics{scattering, asymmetry, absorption}` at knot `j` in group `g`.
For constant properties, keep using
`dust::ThermalModel model(sizes, cv, upper, optics, ratio)` with
`optics[k * G + g]` for size `k` and group `g`.

For an analytic material model use
`dust::MaterialTable::sample(knots, G, cvOfT, opticsOfTAndGroup)`. It evaluates
the two functions once per knot and interpolates their tabulated values
during evolution. Resolve sharp features in the knot spacing. For examples
of grain heat capacities see [Draine & Li, Eqs. 9–11](https://arxiv.org/pdf/astro-ph/0011318#page=6).
[Demyk et al.](https://arxiv.org/abs/2209.06513) provide temperature-dependent
silicate optical constants over 10–300 K. Convert them to size- and
band-specific efficiencies before use.

`light` is a contiguous range of $G$ initialized positive
M1 fields sharing one layout. Keep the range alive and stable for the
driver's lifetime. All bands advance on the same substeps. Regrid the
bands together between steps. Gas can regrid separately. The dust mesh
and gas retain the nesting rule above. Dust and light widths can be
nonnested, with no gas–light alignment requirement.

The driver advances gas and dust transport once per accepted hydro step.
Each light substep performs M1 transport, pressure and implicit thermal
exchange, implicit Epstein drag and optional gas–grain heat exchange.
Gas is transparent to direct radiation in this driver. For just the
dust–radiation source call `dust::ThermalRadiation(mesh, light, model).exchange(dt)`.
Source validation precedes publication of dust and light. Earlier transport
or split operations are outside that transaction.

### Implicit thermal exchange

Each bin advects its own thermal energy density $U_i=\rho_i e_i(T_i)$.
Vacuum has zero energy. For a nonempty cell the
[material law](../include/dust_material.hpp) integrates the specific heat,

$$
e_i(T) = \int_0^T c_{v,i}(x)\,dx .
$$

The area under a linear segment is quadratic in temperature. The inverse
locates the segment by its cumulative energy and solves that quadratic
without subtracting nearly equal roots. A vanishing heat capacity is
allowed at zero temperature when the next knot has positive specific heat.
For constant heat capacity this reduces to $e_i=c_{v,i}T_i$.

Following
[Muley et al. (2026), §2](https://arxiv.org/pdf/2609.30252#page=3),
each bin has a separate energy balance. The frequency discretization uses
band-integrated [Planck energies and slopes](../include/planck.hpp) like the
thermal sources in [CASTRO III, §3](https://doi.org/10.1088/0067-0049/204/1/7).

For group $g$ the absorption opacity is
$\kappa^a_{ig}=3Q^a_{ig}/(4a_i\rho_{\bullet i})$.
Pressure uses the gray formula above separately in each band. Each
grain's midpoint velocity uses the **total** impulse from all bands and
overlaps. Elastic scattering work comes from the corresponding radiation
group. Absorption supplies both kinetic and thermal energy, so subtract
its share $W^a_i$ of the work from the absorbed energy once.

With $R=c/\hat c$, scattering-adjusted energy $E^*$ and
$B_g(T)=a_R T^4 f_g(T)$, backward Euler gives

$$
Q_{ig}=c\Delta t\,\rho_i\kappa^a_{ig}(T'_i)
  \left[E'_g-B_g(T'_i)\right],\quad
U'_i=U_i-W^a_i+\left\langle\sum_g Q_{ig}\right\rangle_d,\quad
E'_g=E^*_g-\frac{1}{R}\left\langle\sum_i Q_{ig}\right\rangle_r .
$$

Both averages use the physical intersection volume divided by the
receiving cell volume. The [source](../src/dust_thermal.cpp) eliminates
$E'_g$ analytically for each trial set of grain energies. At each trial it
evaluates the absorption, scattering and asymmetry at the new grain
temperature. It recomputes attenuation, impulse and work from the original
incident field, so an iteration never applies an extra kick.

Damped Newton steps use a matrix-free
[BiCGSTAB solve](https://doi.org/10.1137/0913035). The tangent includes
the Planck derivative and the opacity derivative times $B_g-E'_g$.
Negative effective cooling slopes are limited to zero in the tangent.
Work is refreshed in the residual, following the iterative treatment of
momentum and energy in [He et al.](https://www.mso.anu.edu.au/~krumholz/publications/2024/he24b.pdf#page=8).
Convergence requires the full implicit balances. The solver backtracks
when a step crosses a sharp transition and rebuilds the absorption
connections as bands become transparent or opaque. In the stiff limit
one equation per connected set of absorbers and bands is replaced by
its conserved total. This protects separate energy budgets across gaps
in the opacity table. The volume integrals of material energy plus
$R\sum_g E_g$ and material momentum plus $(R/c)\sum_g\mathbf H_g$ are
conserved by the exchange.

For a gas molecular weight $\mu$ and accommodation $0\le\alpha\le1$,
[collisions](../include/dust_collisions.hpp) add
$(3\alpha/2)[k_B/(\mu m_u)](\rho_i/t_{s,i})(T_g-T_i)$ to the dust heating
rate. The gas receives the opposite transfer. The speed in the Epstein
time is frozen during this simultaneous implicit solve. With variable
heat capacities, eliminate each grain temperature by inverting
$e_i(T)+s_i T$ for its nonnegative integrated conductance per mass $s_i$.
The remaining equation in the rate-weighted gas temperature is monotone.
The default
$\alpha=0$ disables it. Drag dissipation still heats the gas.

The approximation assumes continuous grain temperatures, slow grains and
coefficients uniform in frequency within each band. It omits stochastic single-photon
heating, Doppler redistribution and grain destruction.

### HPX source and restart

[The resident source](../include/amr_dust_thermal.hpp) accepts
`dust::exchangeThermal(links, plan, dust, s, light, r, model, dt)`.
Construct the aligned AMR coupling plan using the first light band and
the dust hierarchy, and refresh the plan after either regrids. The
coarse owner solves each complete overlap including all split pieces.
One request and one reply per remote peer suffice for all groups, with
no network iteration. Follow the source with the independent gas–dust
drag operation. Gas–grain thermal accommodation currently runs in the
local driver. See the [manufactured owner test](../tests/test_dust_thermal_owners.cpp).

Each owner may arrange its grain slots independently. Apply the same
permutation to the cell states, grain sizes, heat laws and optical rows
on that owner. All owners must use the same frequency groups in the
same order. Both gray pressure and multigroup heating compare a cached
fingerprint of the complete material records, including raw optics.
The existing reduction carries this check. No tables travel with cells.

Within a size and material density, the heat-capacity knots and optical
triples distinguish the populations. Exact duplicates match by occurrence.
Owners use a common order for sums and thermal solves, then write momentum
and thermal energy back to the original slots. This extends the
[local and shared index mapping](#simultaneous-drag-across-sizes) to
radiation without changing either source equation.

The gas–dust checkpoint stores bin energy in v4 whenever any bin has
nonzero thermal energy. Cold v1–v3 files remain readable and initialize
all energies to zero. Halo and remap packets retain the compact cold
format until a packet has nonzero energy. The gas–dust checkpoint covers
the material fields. Restore the same material table and the separate
radiation state when resuming coupled evolution. Checkpoints identify
equal size and density pairs by occurrence only. Keep their relative
material order when restarting or migrating via the gas–dust driver.

## Sublimation and condensation

[PhaseHydro](../include/dust_phase_hydro.hpp) adds reversible mass exchange
for one condensable material to the local gas, dust and M1 driver. The
[tests](../tests/test_dust_phase.cpp) include a complete three-mesh example.
Build `dust_thermal_tests` and run it with `--gtest_filter=DustPhase.*`.

~~~cpp
// Initialize the gas first. Species 1 is vapor included in the gas mass.
gas.initializeSpecies(2, [](auto const &, std::span<double> f) {
    f[0] = .875;
    f[1] = .125;
});
dust::PhaseMaterial material;
material.gasConstant = material.vaporConstant = 1.;
material.latentHeat = 1.;
material.referenceTemperature = 1.;
material.referencePressure = .125;
material.activationTemperature = 4.;
material.core = {.25, 0.}; // One core and one completely volatile size.
dust::PhaseHydro driver(gas, mesh, bands, model, material, 1);
double const dt = driver.advance(time, stop);
double const radius = driver.radius(0, 0);
~~~

The closed-box demo accepts a second input file after the optical table.
Use `grains.txt` above and save this as `phase.txt`:

~~~text
phase_v1
.02 20 10 .003 .0002 .001 .001 .4 .01 1
.25 0
~~~

Run `./dust_thermal_demo 4 6 2 2 2 .01 grains.txt phase.txt`. The fields
after `phase_v1` are the initial vapor mass fraction, carrier and vapor
gas constants, energy offset, reference temperature and pressure,
activation temperature, sticking probability, accommodation coefficient
and radius interpolation flag (0 or 1). Optionally append one core radius
ratio per bin. Radii and temperatures in the output are mass weighted.

These coefficients are illustrative. Supply code units and an ideal gas
with the same adiabatic index for carrier and vapor. The gas constants
are Boltzmann's constant divided by the respective particle masses.
`latentHeat` is the vapor energy offset per mass at zero temperature.
At temperature T the internal energy difference also includes the
vapor sensible energy minus the integrated solid specific heat. Use
mutually consistent thermodynamic and vapor pressure data.

Initialize the dust at its reference radii before constructing the driver.
It transports grain number as `seeds()`, the density those same grains
would have at their reference radius. Restore this array with the dust
if restarting. A bin evolves one representative radius in each cell.
All sizes share a solid density. Cores use the same density and thermal
law as the coating. Set `core` to one core-to-reference radius ratio per
size or leave it empty for bare grains. A bare population reaching zero
loses its seeds. Vapor can grow surviving cores but cannot nucleate
new grains. Number, mass and energy are transported with the same donor.

The [coupled source](../src/dust_phase.cpp) uses the surface law of
[Booth et al., equations 7–9](https://arxiv.org/pdf/2204.13117#page=3).
For vapor pressure $P_v=\rho_v R_v T_g$ and
$P_s(T)=P_0\exp[B(1/T_0-1/T)]$, the radius rate is

$$
\dot a = \frac{\alpha}{\rho_\bullet\sqrt{2\pi R_v}}
\left(\frac{P_v}{\sqrt{T_g}}-\frac{P_s(T_d)}{\sqrt{T_d}}\right).
$$

Here $B$ is `activationTemperature` and $\alpha$ is `sticking`.
Use the final temperatures and vapor density. Integrating the swept
sphere volume gives the exact mass change down to the core. As in
[Wang et al., section 2.4](https://arxiv.org/html/2502.08936v1#S2.SS4),
include latent heat in the energy budget. Add the vapor offset times
vapor mass to the previous material and reduced-speed radiation budget.

A damped [Newton–Krylov solve](https://doi.org/10.1016/j.jcp.2003.08.010)
shares the gas vapor budget across all overlaps and eliminates M1
moments at every trial. Drag and the optional accommodation heat use
the current trial radius. Optical efficiencies follow each population's
temperature table and its area varies with radius. Set
`interpolateRadii = true` to interpolate efficiencies across strictly
increasing size samples and hold endpoint values outside the table.

Gas and M1 can both be nonnested with dust. All bands share one hierarchy.
`exchange(dt)` stages the entire source before writing it. Transport is
separate. With no M1 fields the same source works without radiation.
The resident HPX and checkpoint paths do not yet store the seed field.

## Multiple condensates and homogeneous nucleation

Use [MixtureHydro](../include/dust_phase_hydro.hpp) for a local calculation
with an independent gas mesh, one shared dust mesh, and an optional
multigroup radiation hierarchy. The [mixture tests](../tests/test_dust_phase_mixture.ipp)
exercise nonnested layouts, including reordered gas species.
Run `dust_thermal_tests --gtest_filter=DustMixture.*`.

For the closed box, save the following illustrative code-unit data as
`mix.txt`. Use the two-size, two-group `grains.txt` above. Run
`./dust_thermal_demo 4 6 2 2 2 .002 grains.txt mix.txt`.

~~~text
phase_v2
2 1 .1 0
.20 1 1.5 1 .001 .01 .0005 .04 1 1 1e-6 1e-5
.10 2 1.5 1 .001 .01 .0002 .04 1 0 1e-6 1e-5
~~~

The header gives the number of condensates, carrier gas constant,
accommodation coefficient and initial solid density. Zero solid density
starts without grains. The demo divides nonzero initial mass equally
among sizes as pure material zero. Each following row describes one
condensate, in this order.

| Columns | Meaning |
|---|---|
| 1–4 | Initial gas mass fraction, solid density, solid specific heat, vapor gas constant |
| 5–8 | Vapor energy offset, reference temperature, reference pressure, activation temperature |
| 9–12 | Sticking probability, nucleation multiplier, monomer mass, surface tension |

Use one effective vapor per material and a nonzero carrier fraction.
The ideal gases share an adiabatic index. For consistent units the product
of monomer mass and vapor gas constant is Boltzmann's constant. A zero
nucleation multiplier disables spontaneous formation for that species
while still allowing deposition on other grains.

In C++, `PhaseMixture::materials` sets the runtime count. Each
[Condensate](../include/dust_phase_mixture.hpp) accepts a constant or
tabulated `HeatCapacity`. Supply one distinct gas species index per
material. For example, starting with gas initialized to four species
and an empty dust mesh, this model nucleates from species 3 and coats
the grains with species 1. Other gases form the carrier.

~~~cpp
dust::PhaseMixture mix;
mix.materials.resize(2);
auto &first = mix.materials[0];
first.referencePressure = .05;
first.nucleation = 1.;
first.moleculeMass = .001;
first.surfaceTension = .05;
mix.materials[1].referencePressure = .02;
mix.materials[1].moleculeMass = .001;
std::array const vaporSlots{3, 1};
dust::MixtureHydro driver(gas, mesh, bands, model, mix, vaporSlots);
double const dt = driver.advance(time, stop);
~~~

For existing grains, overwrite `number()`, `core()` and `solid()` together
before advancing if using a custom mixture. Number and inert core mass
densities are cell-major then size-major. The solids array appends a
material index. Their sum plus the inert core must equal the bin density.
Set its thermal energy to the sum of each mass density times its integrated
specific heat, including the core. These fields must be saved separately
for restart. The mixed source is local and has no distributed checkpoint
format yet.

### Coupled equations

The [source](../src/dust_phase_mixture.ipp) uses a common temperature and
velocity per population. Radius follows from additive solid volumes.
Each vapor sees the full accessible surface of the compact grain.
The model does not resolve the order of layers or chemical reactions.
We use the existing optical efficiencies interpolated at the current
radius and temperature. The optical table's heat capacities are unused
in mixture mode. Opacities do not yet depend on composition.

For homogeneous nucleation use [Nozawa and Kozasa, equation 59](https://arxiv.org/pdf/1308.1873#page=16)
with one vapor per condensate. For $S=P_v/P_s(T_g)>1$, monomer volume
$v=m/\rho_\bullet$ and $kT=mR_vT_g$, the critical radius and number
source per volume are

$$
r_* = \frac{2\sigma v}{kT\ln S},\qquad
J = f\alpha v\sqrt{\frac{2\sigma}{\pi m}}
(\rho_v/m)^2\exp[-4\pi\sigma r_*^2/(3kT)] .
$$

Here $f$ is the user multiplier. Set $J=0$ at or below saturation.
This is a steady-state rate, an approximation during rapid cooling.
New grains receive at least one monomer and the parent gas momentum.
Surface energy enters the nucleation barrier only. The energy budget
uses the same bulk latent and sensible terms as the single-material model.

The solver recomputes births, vapor depletion, mantle growth, drag, heat
exchange and radiation together at every nonlinear trial. Nucleation is
evaluated once per gas cell and distributed by overlap volume. Each
material has one shared evaporation limit across the gas cells touching
a grain. A separate cohort per nucleating material allows formation on
a completely empty mesh and regrowth after total evaporation.

After convergence the [fixed pivot method](https://www.iitrpr.ac.in/jkumar/pub/Kumar_Dissertation_web.pdf#page=28)
splits grains between adjacent reference volumes. For volumes $V_0<V<V_1$
the upper number fraction is $w=(V-V_0)/(V_1-V_0)$ and the upper mass
fraction of every constituent is $wV_1/V$. This conserves grain number
and all masses. Relative kinetic energy lost in merging populations
becomes heat. End bins retain the true radius outside the grid. Set
`rebin=false` to keep existing populations in their original slots and
put births at the nearest pivot in volume. The radius grid must be
strictly increasing.

## Transport and drag

The [finite-volume step](../include/dust_transport.hpp) uses
[Paardekooper & Mellema, §§2.2–3.1, Eqs. 9, 12 and 17](https://arxiv.org/pdf/astro-ph/0603132#page=3).
An expanding interface has zero flux. For converging streams the sign
of the square-root-density weighted velocity selects the donor. A
stationary collision averages the incident fluxes. The timestep uses the fastest bin and satisfies
$\Delta t\max\|\mathbf v_d\|_1/\Delta x_d\le 1/2$.
Empty cells carry zero momentum. A single velocity per cell cannot
resolve crossing grain streams. Mixing during transport can dissipate
resolved dust kinetic energy. Drag dissipation heats the gas. Thermal accommodation is optional.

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

The [shared source kernel](../include/dust_drag.hpp) uses the same frozen
gas state for all bins. With gas coarser than or coincident with dust,
the index $l$ in the preceding elimination runs over every overlapping
cell **and** size. Each bin has its own $b_l$. The gas is advanced once
and heated once. Sequential gas solves for separate sizes would change
the result when the bins are reordered.

Even with a simultaneous solve, changing the order of floating-point
sums can change the heat and recoil. Following the reproducibility
principle in [Springel et al. (2021), pp. 41–42](https://arxiv.org/pdf/2010.03567#page=41),
the local and HPX solvers visit each cell's bins in decreasing radius,
then decreasing material density. They cache one index per bin for
multigrain runs. Repeated definitions use a temporary index list to
break ties within each cell by the bit patterns of its density and
three momentum components. Identical records are interchangeable.
The order is fixed before updating any momentum.

For gas and dust drag, each owner can permute its grain table and
populations together independently. The solver writes each result to
its original local slot. As in [Tpetra's transfer maps](https://ftp.mcs.anl.gov/pub/pdetools/nightlylogs/xsdk/xsdk-configuration-tester/packages/trilinos/packages/tpetra/core/doc/TpetraDesign/TpetraDesign.pdf#page=20),
local indices can differ while a shared identity determines transfers.
Drag, advection and migration send whole cells in decreasing radius and
material density, with ties by occurrence in the local table. The
cell-specific ordering used for sums never changes those identities.
The radiation and grain-temperature sources additionally distinguish
equal-size populations by their optical and thermal properties.
The [permutation checks](../benchmark/amr_dust_slip/README.md#grain-order-sensitivity)
compare the evolved fields after undoing the caller's permutation.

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

After ordering, the reductions take linear work in the sum of the
number of gas leaves and bin count. The denominators stay positive
in the stiff limit. Empty cells skip drag. A single occupied size
uses the original reduction.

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

The [HPX pilot](../include/amr_dust_run.hpp) advances gas and dust on
independent periodic octrees. Set `DustParameters::grain` to the first
size and `additionalGrains` to the rest in order. For a lower-level
`LeafMesh`, pass the count after the owner-reversal flag. Access
`mesh.cell(patch, i)[k]` or the flat cell-major `mesh.state(patch)`.
Each peer packet groups all sizes for the same cells. Gas means and
geometry are shared. The sum of the bin densities controls dust refinement.
For three or more bins the tagger adds densities from smallest to
largest so reordering bins cannot flip a near-threshold decision.
Transport and restriction conserve each bin's mass independently.

Cold single-size checkpoints retain the v1 and v2 layouts. Multigrain
restarts accept any permutation of the saved sizes, including when
the number or placement of owners changes. Each locality can request
its own order. The reader matches radius and material density exactly
and requires the same number of copies of each pair.
Repeated pairs have no separate identifiers, so the first saved copy
goes to the first requested copy, the second to the second, and so on.

As with [named fields in FLASH checkpoints](https://flash.rochester.edu/site/flashcode/user_support/flash2_users_guide/docs/FLASH2.5/flash2_ug.pdf#page=74),
the saved metadata identifies each population. The console writes
its own order. Each owner maps file slots directly to resident slots
when packing or unpacking whole records. A v3 record has density and
three momenta. A v4 record also carries thermal energy. This preserves
the on-disk formats and adds no peer messages or payload. The
[adaptive checks](../benchmark/amr_dust_slip/README.md) describe how to
register the optional HPX targets.

For [resident HPX radiation pressure](../include/amr_dust_radiation.hpp),
build a separate `amr::distributed::CouplingPlan(dust, s, light, r)` on
the resident leaf dust and M1 meshes. Pass their current stamps and a
`dust::RadiationPressure(sizes, optics, R)` to
`dust::exchangeRadiation(links, plan, dust, s, light, r, pressure, dt)`.
Then call `OwnerDrag::exchange` with the independent gas–dust plan at the
same interval. Both pairs follow the existing aligned AMR ratio rule.
Rebuild the corresponding plan after either endpoint regrids. The
[owner tests](../tests/test_dust_radiation_owners.cpp) show both operations.

The fine owner sends a volume-weighted flux vector or five opacity
moments per tile. The coarse owner combines every fragment in plan order
and returns a three-component impulse or a damping factor and work vector.
Request and reply together cost seven doubles for finer M1 or eight for
finer dust and ties, independent of the number of sizes. All owners vote
before changing either field. This is a synchronized source operation.
The adaptive gas–dust pilot still has its own clock and checkpoints.

## Heated box check

The [box tests](../tests/test_dust.cpp) follow the homogeneous slip problem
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
