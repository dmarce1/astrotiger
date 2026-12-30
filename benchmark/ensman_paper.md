# Ensman test problems

[Ensman (1994), ApJ 424, 275](https://articles.adsabs.harvard.edu/pdf/1994ApJ...424..275E)
describes two static radiation problems and three radiation hydrodynamics
problems in detail. Section 3 also suggests adiabatic tests with considerable
freedom in the initial data. The tables below map those problems to the
catalog. Where the paper gives no numerical setup, the choices below define
the OctoII test. Other open-ended suggestions at the ends of the radiation
sections are outside this suite.

## Running the cases

The new `ensman_*` entries are one-dimensional, CPU, single-locality problems
on one mesh. Leave `amr.levels=0`, `grid.order=1` and `radiation.clightRsla=1`.
The table gives the integration scheme for each family. The generic hydro
integrator in the startup banner does not select the paper solver.
Each run with output enabled writes `<problem>.csv` in the working directory.
Use separate working directories when comparing snapshots of the same case.

```sh
./octoII --run.problem=ensman_sedov_wind --grid.cellsPerAxis=512 --output.enabled=true
./octoII --run.problem=ensman_heating_1t --output.enabled=true
./octoII --run.problem=ensman_cooling_2t_k6 --run.finalTime=1e7 --output.enabled=true
./octoII --run.problem=ensman_supercritical_2t --run.finalTime=5910 --output.enabled=true
./octoII --run.problem=ensman_blast_m2 --grid.cellsPerAxis=20 --run.finalTime=4 --output.enabled=true
```

In a build with Python and testing enabled, run
`ctest --test-dir build -R '^Problems.EnsmanPaper$' --output-on-failure`.
The regression uses the public executable and checks initial profiles,
boundary work, energy balance, limiting cases, selected analytic results,
invalid settings and output suppression. The moment runs in that test
are short checks. Light-speed explicit transport in a high optical depth
problem can take many more steps than diffusion.

## Adiabatic gas and gravity

The additional [section 3 cases](https://articles.adsabs.harvard.edu/pdf/1994ApJ...424..275E#page=4)
use dimensionless units, 128 radial cells by default, and initially stationary
gas. Except for the pressureless sphere, they solve the Euler equations with
γ = 5/3 using forward Euler and first-order conservative HLL fluxes. The
positive half of the slab or sphere has extent 1. The center is a symmetry
boundary. The outer boundary reflects, except for expansion into vacuum.
The reported budgets include escaping mass and energy.

| Problem | Choice of data | Default end | Check |
| --- | --- | ---: | --- |
| `ensman_sedov_uniform` | ρ = 1 | 0.1 | R = 1.15167 t^(2/5) |
| `ensman_sedov_wind` | ρ = r⁻² | 0.3 | R = (3t² / 2π)^(1/3) |
| `ensman_sedov_exp` | ρ = exp(−r), scale height 1 | 0.1 | Outgoing shock and energy |
| `ensman_blowoff_box` | Symmetric slab, gas at x < 0.5 | 0.1 | Cell-averaged rarefaction fan |
| `ensman_blowoff_sphere` | Gas at r < 0.5 | 0.1 | Finite support, expansion and budgets |
| `ensman_sound_sphere` | Rigid cavity, radial fundamental | 0.2 | Linear acoustic density error |
| `ensman_collapse` | Pressureless uniform sphere, G = M = R = 1 | 0.7 | Exact parametric density and binding energy |

All three blasts deposit one unit of energy in the first shell at t = 0,
on top of a pressure of 10⁻⁸. The front diagnostic locates the largest
outward pressure drop. The [Sedov and Primakoff similarity solutions](https://cococubed.com/papers/kamm_2000.pdf#page=17)
apply before the shock reaches the outer wall. The wind uses the exact mass
4π Δr even in the innermost shell. This avoids a central cutoff. Symmetric
HLL speeds (local Lax–Friedrichs) prevent numerical evacuation of that shell.
The exponential case is a stratified blast with no assumed power law in time.

Both blowoffs start with ρ = 1, p = 0.6 inside and zero density and pressure
outside. The [gas–vacuum Riemann fan](https://www.clawpack.org/riemann_book/html/Euler.html)
gives the face flux. For the slab, the two fans remain independent until
t = 0.5. Inside the right fan the density is ((0.5 + 3t − x) / (4t))³.
The sound wave perturbs ρ = 1 and p = 0.6 equally by 10⁻⁵ sin(kr)/(kr),
where k = 4.493409457909064 is the first positive root of tan(k) = k.
The linear mode evolves as cos(kt) with zero normal velocity at the wall
([Kuttruff, Acoustics, ch. 9](https://nurma.staff.uns.ac.id/wp-content/blogs.dir/406/files/2010/03/acoustics__an_introduction2.pdf#page=189)).

For [homogeneous free fall](https://www.phys.lsu.edu/faculty/tohline/papers/Tohline1982.HydroCollapse.pdf),
each shell initially at x encloses x³ and follows r = a(t)x. Integrate
a″ = −1/a² from a = 1, a′ = 0 by classical fourth-order Runge–Kutta.
Compare to the independent analytic calculation in `freeFallDensity`.
Only times before π/(2√2) are valid. The grid samples this homologous
solution. The existing `cloud_freefall` instead solves the 3D gas and
gravity problem with small internal energy and a dilute atmosphere.

Other suggestions already have runnable tests.

| Section 3 suggestion | Existing catalog entries |
| --- | --- |
| Steady plane shock | `noh_wall`, strong shock in the piston frame |
| Shock tube | `sod` (two periodic interfaces), `leblanc` |
| Centered rarefactions | `double_rarefaction` |
| Double shock tube | `interacting_blasts` (Woodward–Colella) |
| Plane sound waves | `acoustic_left`, `acoustic_right`, `acoustic_standing` |
| Cartesian blast | `sedov` (cylindrical), `sedov_3d` (spherical) |

## Static radiation

[Sections 4.1 and 4.2](https://articles.adsabs.harvard.edu/pdf/1994ApJ...424..275E#page=5)
use fully ionized hydrogen with μ = 0.5, γ = 5/3 and constant density
3 × 10⁻¹¹ g cm⁻³. The total extinction χ is 1.19 × 10⁻¹¹ cm⁻¹.
Times in this and the following tables are seconds. Fields are in CGS.

| Problem | Temperatures and opacity | Default end |
| --- | --- | ---: |
| `ensman_heating_1t` | Instantaneous LTE | 1.8 × 10¹⁰ |
| `ensman_heating_2t` | Separate gas and radiation, κ/χ = 10⁻⁵ | 3.9 × 10¹⁰ |
| `ensman_cooling_1t` | Instantaneous LTE | 5 × 10⁸ |
| `ensman_cooling_2t_scattering` | κ/χ = 0 | 5 × 10⁸ |
| `ensman_cooling_2t_k7` | κ/χ = 10⁻⁷ | 5 × 10⁸ |
| `ensman_cooling_2t_k6` | κ/χ = 10⁻⁶ | 5 × 10⁸ |
| `ensman_cooling_2t_absorbing` | κ/χ = 1 | 5 × 10⁸ |

The prose on p. 279 gives R = 10¹⁴ cm. We use **2 × 10¹⁴ cm**, consistent
with the stated 0.5 solar masses, optical depth of about 2000, diffusion
time in Eq. 13, the plotted radii and the existing OctoII profiles.
The inner radius is 10⁶ cm. The default 297 zones start with 290 equal
masses, then split the outermost shell in half seven times. Other widths
use up to seven such splits.

For heating, the initial profile uses Eq. 9 with L = 3.16 × 10³⁶ erg/s
and surface temperature 800 K. At t = 0 the inner luminosity increases
to 10³⁸ erg/s. For cooling, start in equilibrium with that bright source
and switch it off. Use F/(cE) = 1/√3 at the surface from Eq. 12.
Integrating the spherical diffusion resistance between volume averages of
1/r preserves the steady profile. `E_equilibrium` always refers to the
bright-source equilibrium. It is the initial state for cooling.

The implicit backward Euler step solves for E and T with Newton iteration
and a tridiagonal solve. The material equation uses either E = aT⁴ or
the emission and absorption rate cκ(E − aT⁴). Eliminate the temperature
increment locally and solve the sum of the energy equations so internal
exchange cancels, following the approach of
[Zhang et al. (2013), §3.2](https://doi.org/10.1088/0067-0049/204/1/7).
Pure scattering preserves gas temperature. The stepped light source and
the luminosity at the outer face enter the global energy balance.

For moment transport substitute 1, 2 or 3 for N in the following keys.
These use the original uniform 80-zone FV problem with exterior atmosphere
to 2.5 × 10¹⁴ cm, regularized center and a vacuum outer boundary.
They are separate closure comparisons. They do not reproduce VISPHOT's
variable Eddington factor solver or its Lagrangian grid.

| Problem | κ/χ | Default end |
| --- | ---: | ---: |
| `ensman_heating_mN` (existing) | 10⁻⁵ | 160000 |
| `ensman_cooling_mN` (existing) | 10⁻⁷ | 980000 |
| `ensman_cooling_scattering_mN` | 0 | 980000 |
| `ensman_cooling_k6_mN` | 10⁻⁶ | 980000 |
| `ensman_cooling_absorbing_mN` | 1 | 980000 |

## Radiation hydrodynamics

The [spherical shock and explosion cases](https://articles.adsabs.harvard.edu/pdf/1994ApJ...424..275E#page=9)
use the same ideal hydrogen and pure gray absorption with mass opacity
(3.115 × 10⁻¹⁰)/(7.78 × 10⁻¹⁰) cm²/g. There is no gravity.

| Problem | Treatment | Zones | Default end |
| --- | --- | ---: | ---: |
| `ensman_subcritical_2t` | Two-temperature diffusion | 300 | 38300 |
| `ensman_supercritical_adiabatic` | Gas only | 300 | 5910 |
| `ensman_supercritical_1t` | Equilibrium diffusion | 300 | 5910 |
| `ensman_supercritical_2t` | Two-temperature diffusion | 300 | 13000 |
| `ensman_subcritical_mN` | M1, M2 or M3 | 32 | 38300 |
| `ensman_supercritical_mN` | M1, M2 or M3 | 32 | 5910 |
| `ensman_blast_mN` | M1, M2 or M3 | 64 | 22000 |

The subcritical piston moves at 6 km/s and the supercritical one at
20 km/s. For the comparison in Figs. 14–15 set `--run.finalTime=5910`
for all four treatments. Equal initial masses span 8 × 10¹¹ to
8.7 × 10¹¹ cm. The gas initially has ρ = 7.78 × 10⁻¹⁰ g/cm³ and zero
velocity. Temperature rises inward from 10 K by 75/Nzones per shell
(0.25 K for 300 shells).

We prescribe a moving grid whose speed falls linearly from the piston
speed to zero at the outer edge. Fluxes use F − wU at mesh speed w
and the exact area averaged across the timestep
([Springel 2010, §3](https://doi.org/10.1111/j.1365-2966.2009.15715.x)).
The wall reflects in its own frame. No mass crosses it. Lab energy
increases by pressure work. Write H = F/c and use P, Q, R for the next
three angular moments. With β = w/c, the first-order
[aberration and intensity transforms](https://link.springer.com/article/10.1007/s41115-019-0004-9)
give H = β(E + P), Q = β(3P − R) at a reflecting wall.
Subtracting β times the transported moments gives the moving-face fluxes.
The outer gas state is extrapolated, with no incoming radiation.
The diffusion cases split off the implicit energy and diffusion solve
after pressure work and advection, following
[Zhang et al. (2011)](https://arxiv.org/abs/1105.2466).
The moment cases use the project's gas HLLC, angular closures, gray
exchange and vacuum fluxes. CSV columns `F` and `luminosity` refer to the
lab frame. `comoving_luminosity` uses the first-order velocity correction.

The [section 5.3 explosion](https://articles.adsabs.harvard.edu/pdf/1994ApJ...424..275E#page=13)
spans 10¹² to 10¹³ cm. The initial density is
10⁻⁶ (10¹² cm / r)⁷ g/cm³. The grid is logarithmic on each side of
optical depth one, with 40% of zones outside it (140 for the paper's
350 shells). We initialize from a 10³⁴ erg/s outward flux, combining
the integrated diffusion profile with a streaming surface term.
This approximates the paper's prior relaxation to radiative equilibrium.
The existing angular quadrature margin limits the initial M2 and M3
flux factor to 0.99 by raising E in the thin tail at fixed flux.
Deposit 10⁴⁷ erg as gas heat in the first shell only. The inner wall
remains at rest and its luminosity is zero. The fixed outer edge allows
energy to escape. This mesh cannot track matter beyond the outer edge.

The existing planar `subcritical_shock_mN`, `supercritical_shock_mN`
and full ball with smooth central deposition `radiating_blast_mN`
remain available for comparison.
