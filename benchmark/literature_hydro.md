# Newtonian hydro benchmarks H1–H10

Run a case with its published end time, or override the time and resolution for a convergence study.

```sh
./build/octoII --run.problem=isentropic_vortex --grid.cellsPerAxis=64
./build/octoII --run.problem=implosion --run.finalTime=0.045 --grid.cellsPerAxis=100
./build/octoII --run.problem=double_mach --grid.cellsPerAxis=60 --output.interval=100
./build/octoII --run.problem=leblanc --grid.cellsPerAxis=2000 --output.enabled=false
```

| Case | Problem name | Default grid | End time | γ | Boundary |
| --- | --- | ---: | ---: | ---: | --- |
| H1 | `isentropic_vortex` | 64² | 10 | 1.4 | periodic |
| H2 | `acoustic_left`, `acoustic_right`, `acoustic_standing` | 128 | 1 | 5/3 | periodic |
| H3 | `advected_square` | 32² | 10 | 1.4 | periodic |
| H3 | `advected_square_slow` | 64² | 1 | 1.4 | periodic |
| H4 | `leblanc` | 360 | 6 | 5/3 | transmissive |
| H5 | `double_rarefaction` | 200 | 0.15 | 1.4 | transmissive |
| H6 | `shu_osher` | 400 | 1.8 | 1.4 | postshock inflow, stationary upstream |
| H7 | `interacting_blasts` | 400 | 0.038 | 1.4 | reflecting |
| H8 | `implosion` | 64² | 2.5 | 1.4 | reflecting on all sides |
| H9 | `double_mach` | 192 × 48 | 0.2 | 1.4 | mixed, time dependent |
| H10 | `keplerian_disk` | 64² | ≈6.33025 | 5/3 | fixed equilibrium exterior |

## Corner Noh shock

`--run.problem=noh_corner` evolves one quadrant of a cylindrical implosion
on [0,1]² with γ = 5/3, following the
[Fyris quadrant benchmark](https://www.mso.anu.edu.au/fyris/lw2dnoh.html).
The left and bottom walls reflect normal momentum. At each Runge–Kutta
stage, the right and top faces receive the prescribed inflow flux averaged
along the face, with ρ = 1 + t/r, **v** = −(x,y)/r and p = 10⁻⁶.
Here r is distance to the lower left corner. The total mass should be
1 + 2 asinh(1) t + π t²/4. Runs stop by t = 3, when the shock reaches the inlets.

The cold-limit reference has shock radius t/3, density 16, zero velocity
and pressure 16/3 behind the front. The CSV reference uses 4×4 Gauss
quadrature of conserved quantities per cell, so cut cells approximate the
arc. The numerical shock develops from the incoming flow. A density dip
near the corner is a useful diagnostic of numerical wall heating.

## Planar Noh wall shock

`--run.problem=noh_wall` uses 200 cells on [0,1] by default. A fixed
reservoir at x = 1 supplies ρ = 1, u = −1, p₀ = 10⁻⁶ and γ = 5/3.
The initial state is identical to the inlet. At x = 0 a mirror Riemann
problem supplies the momentum flux. Wall mass and energy flux vanish.
The [3D version](volume_hydro.md) is periodic transversely.

[Zaide's planar wall-heating analysis](https://deepblue.lib.umich.edu/bitstream/2027.42/93987/1/zaidedan_1.pdf#page=37)
retains finite upstream pressure. The positive shock speed s satisfies
(s − 1/3)(1 + s) = γp₀. Behind x = st, u = 0, ρ = 1 + 1/s and
p = p₀ + 1 + s. At t = 0.6 the front is at x ≈ 0.20000075.
The planar, cylindrical and spherical cold-limit density ratios are
[4, 16 and 64](https://cococubed.com/papers/la-ur-05-6865.pdf#page=39),
respectively. The solver rejects end times that take the shock past
the inlet.

The output compares the maximum pressure drop location `shock_x`
with `shock_exact`. It reports density, pressure and specific internal
energy for the first cell (`rho_wall`, `p_wall`, `e_wall`) and the exact
stopped gas (`rho_post`, `p_post`, `e_post`). Excess specific internal
energy can persist in the wall cell as the volume-mean error decreases.
To measure both effects, run the same test in separate directories.

```sh
exe=$PWD/build/octoII
for n in 50 100 200 400 800
do
    mkdir -p "study/noh_wall/$n"
    (cd "study/noh_wall/$n" && "$exe" --run.problem=noh_wall --grid.cellsPerAxis="$n" > run.log)
done
```

The solver integrates the wall Riemann momentum flux over accepted
Runge–Kutta stages. Compare `wall_impulse` with `wall_impulse_exact` = pt,
where p is the stopped gas pressure. The first cell pressure `p_wall` is
a separate diagnostic. With both face integrals oriented along positive x,
the expected change in total momentum is `wall_impulse - inlet_momentum`.
The reported `momentum_error` subtracts that change from the measured one.

### Adaptive planar solver

The [1D finite-volume driver](../src/amr_noh.cpp) advances all active cells
with one timestep. At each scheduled regrid it updates the mesh after
the accepted step and before checkpointing.
It uses the same gas state, entropy switch, HLLC solve and order 1 or 2
update as the uniform wall problem. At order 2 the wall and inlet cells
use constant traces. Internal patch boundaries use the adjacent leaf.
For consecutive widths h₋, h and h₊ and primitive jumps a and b, the
half-slope is minmod(a, b, h(a + b)/(h₋ + 2h + h₊)), following
[Zeng, Table 4.1](https://arxiv.org/pdf/1301.0967).
The two owners of a remote interface use the same left and right traces
in positive x order. `stage_bytes` and `stage_packets` count outgoing
numerical payloads for the FV stages in this launch. `remote_cf_faces`
counts coarse–fine faces across owners once per accepted step.

Adaptive snapshots are restartable HDF5 files named `noh_wall.h5`
at the end and `noh_wall.<cycle>.h5` at output intervals. Scheduled
checkpoints use `noh_wall.<cycle>.chk.h5`. Restart restores the cycle,
time and integrated boundary budgets. The new run may use a different
number of HPX localities. `inlet_mass` and `inlet_energy` use the positive
x convention and are negative for this inflow. `boundary_mass` and
`boundary_energy` give the net transfers into the domain.

## Uniform solver and output

These cases use a uniform finite-volume driver with OctoII's
`EulerState`, HLLC flux, dual-energy pressure recovery and entropy synchronization.
Each case chooses its published γ at compile time. The SRHD/MHD option `hydro.gamma`
has no effect here. See [profiles](../include/literature_hydro.hpp),
[time stepping](../include/literature_hydro_fv.hpp) and
[diagnostics](../src/literature_hydro.cpp).

[Wibking & Krumholz §2.2.1](https://arxiv.org/pdf/2110.01792#page=4)
combine primitive reconstruction, HLLC and second-order SSP Runge–Kutta in a
finite-volume solver. Here `--grid.order=2` uses this combination with
piecewise linear reconstruction, componentwise monotonized central slopes
and piecewise constant data in the cells touching physical boundaries.
`--grid.order=1` uses piecewise constant states and forward Euler.
The CFL factor is 0.4 on the sum of directional signal speeds.
A failed positivity check retries the whole step at half the time step.
After two failures that step uses piecewise constant states.
Both orders use one shared flux per interface.

Use `--grid.cellsPerAxis=N` with N ≥ 4. The double Mach problem has 4N × N
cells. The one-dimensional problems use N cells with unit transverse area.
The driver supports the Newtonian ideal gas with Runge–Kutta stepping on a
fixed uniform mesh. AMR, rotation, ADER and checkpoint/restart are unavailable.

With output enabled the final file is `<problem>.csv`. A positive
`--output.interval=K` adds `<problem>.<step>.csv` every K steps.
Run different resolutions in separate directories. Columns include time,
coordinates, density, velocity, pressure, total gas energy density, entropy
tracer, specific internal energy and a flag for pressure from the tracer.
Available references and disk diagnostics add columns. For cell-average
comparisons, primitive variables are recovered from averaged conserved states.

The console reports minimum density and pressure, peak density, step retries,
and mass and energy balances. Boundary transfers are positive into the grid.
The energy balance includes the RK-weighted external work for H10.
The driver rejects nonpositive density or pressure and a mass or energy
imbalance above 10⁻⁹ times the larger initial or current total.
`tau_uses / samples` counts pressure fallback in accepted stage cell means.
The counts exclude face reconstructions. Reference errors are volume means
of absolute density differences and velocity-vector error magnitudes,
plus the maximum absolute pressure error.

## Comparisons

1. **Advected isentropic vortex.** [Schaal et al. §5.1, Fig. 5](https://arxiv.org/pdf/1506.06140#page=11)
   boost a strength-5 vortex at (5,5) by (1,1) on [0,10]². Four-point
   Gauss–Legendre quadrature per axis projects the translated analytic field.
   Compare `rho_l1`, `velocity_l1` and the mean error in p/ρᵞ at one crossing.
   The periodic continuation has a small velocity mismatch in the Gaussian tails.
2. **Acoustic modes.** [Stone et al. §8.1, Eq. 88 and Fig. 7](https://arxiv.org/pdf/0804.0402#page=15)
   use ρ = 1, p = 3/5, sound speed 1 and amplitude 10⁻⁶ on the unit interval.
   The standing case adds background velocity −1 to the right-going wave.
   The fundamental Fourier mode gives phase error in radians and fractional
   amplitude loss, including the finite cell-width correction. The linear
   reference loses accuracy at second order in the wave amplitude.
3. **Advected square.** [Hopkins §4.2.2, Fig. 3](https://arxiv.org/pdf/1409.7395#page=14)
   place a square of side ½ with ρ = 4 in a unit box with ρ = 1 outside
   and p = 2.5 everywhere. Exact periodic overlaps give mass 1.75.
   The velocity (142.3, −31.4) makes the default run expensive even on
   a coarse mesh. The additional control uses (1, −1) for one circuit.
   Compare contact smearing and pressure drift.
4. **LeBlanc.** [Wibking & Krumholz §3.1.4, Fig. 3](https://arxiv.org/pdf/2110.01792#page=8)
   use ρ = (1, 10⁻³), p = (2/3)(10⁻¹, 10⁻¹⁰), zero velocity.
   The jump starts at 3 on [0,9]. The reference intersects the rarefaction
   and shock curves as in [Ketcheson, LeVeque & del Razo, Euler equations](https://www.clawpack.org/riemann_book/html/Euler.html).
   Quadrature splits the cells at each wave. At t = 6 the exact contact
   and shock lie near 6.73103 and 7.97471. The numerical estimates use the
   strongest density and pressure drops in separate windows around the two
   fronts. `e_overshoot` compares the peak specific internal energy to the
   right star value on the initially dilute side.
5. **Double rarefaction.** [Liska & Wendroff §3.1, Table 3.1, Test 2](https://www.math.umd.edu/~tadmor/centpack/publications/files/Liska-Wendroff_1-2D_comparison_tests_SISC2003-6-centpack.pdf#page=4)
   start with ρ = 1, p = 0.4 and velocities −2 and 2 across x = ½.
   Compare symmetry, central specific internal energy, the analytic left
   head and tail and the exact central pressure ≈0.00189387342.
6. **Shu–Osher.** [Wibking & Krumholz §3.1.5, Eqs. 46–51](https://arxiv.org/pdf/2110.01792#page=9)
   prescribe the Mach-3 downstream state and ρ = 1 + 0.2 sin(5x)
   upstream. The discontinuity starts at −4 on [−5,5]. The shock estimate
   uses the largest pressure drop. `wave_range` and `wave_peak_x` describe
   density in the window from 2 to 0.2 units behind that estimate.
   Compare against an independently resolved one-dimensional calculation.
7. **Interacting blasts.** [Liska & Wendroff §3.1, Fig. 3.4](https://www.math.umd.edu/~tadmor/centpack/publications/files/Liska-Wendroff_1-2D_comparison_tests_SISC2003-6-centpack.pdf#page=5)
   set pressures 1000, 0.01 and 100 at unit density and zero velocity,
   with breaks at 0.1 and 0.9. Total energy is 275.02. Compare the density
   peak and contact positions against a resolved one-dimensional profile.
8. **Implosion.** [Liska & Wendroff §4.7, Figs. 4.6–4.7](https://www.math.umd.edu/~tadmor/centpack/publications/files/Liska-Wendroff_1-2D_comparison_tests_SISC2003-6-centpack.pdf#page=14)
   use a reflecting [0,0.3]² quadrant. The initial triangle x+y < 0.15
   has (ρ,p) = (0.125,0.14) in an exterior (1,1). The projection integrates
   triangular cuts. Compare early waves at t = 0.045 and late x–y symmetry.
   The angle of summed momentum with positive x and y components in the
   initial triangle estimates the direction of core outflow when present.
9. **Double Mach reflection.** [Hu, Wang & Adams §3.5](https://arxiv.org/pdf/1210.3544#page=15)
   prescribe a Mach-10 incident front on [0,4] × [0,1]. The front
   x = 1/6 + (y + 20t)/√3 sets the initial cut and the moving upper boundary.
   The lower edge uses the downstream state up to 1/6 and a slip wall
   thereafter. Left inflow and right outflow complete the boundary.
   Horizontal faces split at each cut and solve against the corresponding
   exterior states at each RK stage. The wall shock is the strongest
   pressure drop. Its vertical extension intersects the unperturbed incident
   front at the estimated triple height. When resolved, the strongest
   pressure increases behind the stem at the wall and half that height give
   a reflected-angle estimate. The longest wall segment above density 12
   measures the dense layer. Check these proxies against density and pressure
   contours on successively finer grids before interpreting them as jet or
   shock geometry.
10. **Cold Keplerian disk.** [Hopkins §4.2.4, Eq. 34, Figs. 6–8](https://arxiv.org/pdf/1409.7395#page=18)
    give the tapered density on [−2.5,2.5]² at p = 10⁻⁶. The external potential
    is −1/√(r² + ε²). Here ε = 0.1. Cell centers sample the equilibrium so
    unresolved orbital shear does not add initial heat. The default time is
    one softened orbit at r = 1. For ten orbits use `--run.finalTime=63.302505361864325`.
    Compare radial spreading, specific angular momentum and tangential-speed
    error for |r−1| ≤ max(0.1, Δx/2). Angular change includes exterior exchange.
    The gas has no self-gravity.
