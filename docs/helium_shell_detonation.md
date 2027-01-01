# Seeded helium shell and converging C/O shocks

These are **two independent initiation experiments**. The shell base reflects.
The core pulse is prescribed and has no calibrated relation to shell burning.
Neither experiment injects a perturbation into the unseeded DWD driver. A
positive pair here cannot establish a double detonation in the binary.

**Result.** No resolution-independent front speed was established.
[Holding the timestep and radial grid fixed](#independent-arc-depth-and-timestep-controls)
localizes most of the helium speed change to the arc spacing.
[Turning off the shock mask](#matched-sensitivity-checks) yields a
finite-distance C/O candidate at 25 m. The masked case fails and
the 12.5 m tracker loses continuity even with the mask open. In a
[separate interruption test](#source-interruption-after-loss-of-continuity)
transport alone drives X(C) at 8R down to 0.021.

## Physical choices

[Moore, Townsley & Bildsten, §§3–5](https://arxiv.org/abs/1308.4193)
studied stratified helium layers and post-shock expansion. Their local front
curvature and stellar curvature are different. Here the stellar radius sets
the area factors of a two-dimensional annular sector. The shock can bend
across the layer. There is no imposed local front curvature, azimuthal
convergence at the antipode, transmitting C/O substrate or self-gravity.
[Shen & Moore, §2](https://arxiv.org/abs/1409.3568) found important effects
from pollution and proton-catalyzed burning. Compare pure He with 90/5/5
He/C/O at fixed basal density and temperature, then repeat with the
he-burn-19am network, whose explicit reactions include
¹²C(p,γ)¹³N(α,p)¹⁶O. The network change affects other rates too.

[Shen & Bildsten, §4, Figs. 3–10](https://arxiv.org/abs/1305.6925) compared
reacting and inert spherical implosions. A reflected shock can occur in
either. Here an initially stationary shell between 20R and 22R has density
A times that of the uniform 50/50 C/O interior, at the same temperature.
There is no thermal ignition kernel in the core, gravity or sustained piston.
Outflow only at 22R limits continued driving. The focus is exactly spherical,
a favorable idealization. Use the inert run to check focusing without
exothermic feedback. A separate coast run has identical compression and
burning through the first outgoing probe, then switches reactions off.

## Discretization

The standalone C++23 fixture uses OctoII's Helmholtz EOS, HLLC flux,
network, shock detector and reaction cap. It advances first-order Godunov
hydro then a constant-volume burn. The planar cold cutoffs are 0.21 GK for
He and 1.1 GK for C/O. The shared cap limits both fractional thermal energy
and net isotope conversion per sound crossing. A cap of 1 is a deliberately
loose sensitivity control. The project default is 0.1. Report shortened
reaction clocks. No failed inversion or network solve is counted as a quench.

* Shell coordinates are basal arc s and height above radius b. The domain
  spans 12R in s and thickness H. The bottom R by R patch is heated once at
  constant density, using cell centers. The initial isothermal atmosphere
  has gravity g = g_b (b/r)². From the pressure at the base face solve
  P(ρⱼ,T) + ρⱼ gⱼ Δr/2 = P_lower and set P_upper = P_lower − ρⱼ gⱼ Δr.
  Stop if the pressure becomes inadmissible. The base and s = 0 reflect.
  The other two sides let material leave and prevent inflow. Cutting off
  a layer at finite pressure can influence the flow.
* Following the pressure reconstruction idea in
  [Käppeli & Mishra (2016), §2](https://www.aanda.org/articles/aa/pdf/2016/03/aa27815-15.pdf),
  both sides use the shared reference face pressure plus the local pressure
  perturbation. For a nonpositive reconstruction use the local pressure
  times the equilibrium face/center pressure ratio. Subtract the equilibrium
  face impulse and apply (δP + ρv_φ²)/r − δρ g radially. Areas per axial cm
  are Δr and r Δs/b, volume r_center Δr Δs/b. Transport angular momentum
  with the radial face lever arm and energy including the fixed potential
  Φ = g_b b (1 − b/r). The spherical case instead uses r² and Δ(r³)/3 per
  steradian and subtracts the cell pressure from both momentum fluxes.
* Advect composition, disturbed-material fraction and heat per gram with
  the HLLC mass flux. Check mass, fuel, total energy including boundary work
  and nuclear heating, disturbed mass and transported heat including
  escape. The largest normalized residual must be below 10⁻⁹.
* Local ratio-two AMR starts coarse outside the seed. Split entire columns
  ahead of any detected shock or pressure excess above 1% using a four
  or eight finest-cell buffer. Constant injection conserves the parent
  integral. The children need no reflux because each face is shared on
  a single timestep. No coarsening. The fixed-interface controls keep
  the first 4R or 8R and the initial perturbation fine, the rest coarse.
  Radial zoning in the annulus remains fixed. These controls do not
  exercise production DG, HPX, GPU, subcycling
  or regridding of the binary.

## Event measurements

R denotes the seed width for He and 1/20 of the initial implosion radius
for C/O. Probe at 4, 6, 8 and 10 R. The annulus tracks the outer 2 P₀ crossing
in the first radial row. The core requires inward compression above 1.05 P₀
inside 10R, then a central rise above 2 P₀. Track an outward compressive
face with over 10% pressure drop starting inside 2R and advancing by at most
four fine cells per step. Check that the central pressure maximum precedes
the first probe and has declined. Save central ρ, T, P, X(C), heat and
reflection radius. Every n steps and on the final step, record the cells
immediately outside
2, 4, 6, 8 and 10R independently of shock tracking. The shell records
X(He), T and P. The core records X(C), T, P, radial velocity, advected
heat, current heating rate and drive-shell mass fraction. A zero
reflection radius can mean that the tracker lost continuity. A later
pressure or fuel change at a fixed station cannot by itself repair a
missing passage, since burnt material can flow across a station.

Measure travel at the first shell row's radius or at the radial shock face.
Subtract trapezoidal upstream motion between probes, sampling up to four
cells ahead. Require less than 1% seed, over 95% of the original fuel
fraction and less than 10¹⁶ erg/g cumulative heat there. Upstream C/O may
already be compressed. Check for compressive shock jumps near the front
independently of the reaction mask. In fresh material with over 10¹⁷ erg/g
advected heat, find the lag to a 25% He or 50% carbon depletion. Record
the peak current heating rate in fresh material within 1.5R, and mass-weighted
composition, heat and seed in the 0.5–1.5R band behind the wave.

Use the [common planar evaluator](../tests/detonation/front.hpp).
For each interval convert whole-domain net heat increment ΔQ to a planar
equivalent by multiplying ΔQ/ΔM by ρ₀ times upstream-relative distance.
ΔM is initial column mass times swept basal arc in the shell, or change
of enclosed mass in the core. This global quantity includes delayed heating
elsewhere. Require increasing swept mass, local ongoing heating and a lag
under R in addition to the shared speed, ash and heat checks. A candidate
must outrun its matched complete coast by over 5% with at least 10¹⁷ erg/g
more final band heating to be called separated. An incomplete coast is
reported separately. These thresholds are diagnostic choices.

[Katz & Zingale (2019)](https://arxiv.org/abs/1903.00132) demonstrated strong
resolution sensitivity in a related ignition problem. Compare spacings,
timestep, cap, mask and mesh independently. A missing fourth passage makes
the reported speed unavailable (zero sentinel). Negative tests measure
failure to satisfy this finite-distance criterion within 12R/c₀ for He
or 40R/c₀ for C/O. Do not infer a physical ignition radius from a switch
between failure and success.

## Reproduce

Use one CPU and one fresh build directory per configuration. The adjacent
[planar project](../tests/detonation/CMakeLists.txt) supplies the pinned
Microphysics, chemistry and embedded Helmholtz targets. Set the mathlib
include location for your checkout. On an offline host supply
`FETCHCONTENT_SOURCE_DIR_MICROPHYSICS` and
`FETCHCONTENT_SOURCE_DIR_AMREX_HEADERS` from matching caches.

```sh
export TMPDIR=/var/tmp
b=$(mktemp -d /var/tmp/octoII_shell_XXXXXX)
for m in Debug Release He19; do
    net=aprox13
    mode=$m
    if test "$m" = He19; then net=he-burn-19am; mode=Release; fi
    cmake -S tests/helium_shell -B "$b/$m" -G Ninja \
        -DCMAKE_CXX_COMPILER=g++-13 -DCMAKE_BUILD_TYPE="$mode" \
        -DCMAKE_CXX_FLAGS="-fno-fast-math -ffp-contract=off" \
        -DCMAKE_CXX_FLAGS_DEBUG="-O0 -g0 -fno-omit-frame-pointer -fsanitize=address,undefined -fno-pie -no-pie" \
        -DOCTOII_NUCLEAR_NETWORK="$net" -DMATHLIB_INCLUDE_DIR="$HOME/workspace/mathlib/include"
    cmake --build "$b/$m" -j1 --target shell
    ctest --test-dir "$b/$m" -R '^Shell[.]' --output-on-failure
done
s=tests/helium_shell/series.py
python3 -B "$s" "$b/Release/shell" "$b/controls" --levels 2 4
python3 -B "$s" "$b/Release/shell" "$b/core8" --kinds co --levels 8
python3 -B "$s" "$b/Release/shell" "$b/shell8" --kinds he --levels 8
python3 -B "$s" "$b/Release/shell" "$b/scansC" --kinds co --groups geometry sensitivity --levels 4
python3 -B "$s" "$b/Release/shell" "$b/scansHe" --kinds he --groups geometry sensitivity --levels 2
python3 -B "$s" "$b/He19/shell" "$b/network" --kinds he --levels 2 --groups live geometry
```

Run a single case with the following positional arguments, in cgs.

```text
shell he n R rho T Tseed CFL f uniform|amr|early|edge4|edge8 live|coast|inert mask|open b H g_b XHe [radial_n [dt]]
shell co n R rho T A     CFL f uniform|amr|early|edge4|edge8 live|coast|inert|interrupt mask|open [dt]
```

Use even n for n finest cells per R. The annulus has round(H n/R) radial
rows by default. Even radial_n from 2 to 64 overrides n for the radial
grid only. Zero follows n. The unmasked control still detects jumps. Output contains one row
per passage, time histories and a final result including the shortest
hydro step in seconds (`min_dt`). Heat totals are erg per
axial cm in the annulus and erg per steradian in the core. Band q and
the travel-weighted interval mean q are erg/g. Distances and times are
cm and s, peak rates erg/g/s. A missing lag is encoded by the front
position. Each series writes to a new directory, with exact arguments,
input SHA-256 identifiers, plain-text histories, a summary CSV and the
live/coast decision for each complete control set.

The series uses R = 200 km, b = 5000 km, H = 400 km, g_b = 5 × 10⁸ cm/s²
and basal density 10⁶ g/cm³ for He. The central density for C/O is
10⁷ g/cm³ and R = 100 m. Both start at 10⁸ K. Seed the He patch at
2 GK or use a C/O density ratio of 1.5. The weaker controls use 0.4 GK
and 1.1. The reference CFL numbers are 0.6 for He and 0.15 for C/O.
The independent timestep checks use 0.3 and 0.075 respectively.

### Independent source and grid controls

The fixture also measures how much fuel the network removes **after
transport**. For each cell the increment is ρV times the difference
between its initial and accepted network mass fractions for He or C.
Rejected trials do not count. Net production has negative sign. The
domain sum `consumed` must account for the difference between initial
fuel and remaining plus escaped fuel within the same 10⁻⁹ tolerance.
Heat and fuel loss are in erg and g per axial cm or per steradian.

After the first passage, each probe reports two signed sums for the
preceding interval, `new_loss` and `new_heat`. Sample the current step's
reaction increments in cells within 1.5R behind the tracked front with
less than 1% seed. Exclude cells straddling the previous passage boundary.
For C/O, include only cells wholly beyond the previous **enclosed mass**.
This excludes old ash carried out by expansion. For He require the basal
cell's lower arc coordinate to exceed or equal the previous crossing.
This selects a new location. Radial flow and advection prevent treating
that arc as a material label. Neither sum is a whole-column yield.
`samples` counts qualifying cell updates, `shocked` counts how many
were tagged by the sensor even if the mask was open, and `gaps` counts
steps without a tracked crossing. `launch_gaps` counts misses between
the first detection and 4R. `pending_gaps` covers the unfinished interval
after the last passage. No missing segment is interpolated.

At each fixed station, `burn2` through `burn10` accumulate the signed
abundance decrement X_before − X_after at every network step since
startup, even during loss of tracking. Between any two station records,
subtract the increase in this sum from X_earlier − X_later to obtain
the contribution from transport. The sample is always the cell just
outside the specified face. Constant injection preserves X on refinement
but the cell width changes. This sum can exceed unity as new fuel moves
through the cell. It does not follow a parcel. A positive value identifies
local consumption even when the instantaneous rate is zero at output.
It cannot recover a missing shock or a coast that never switched.

A former fallback used laboratory displacement for an interval with
nonpositive swept mass or nonpositive relative travel. It vetoed the
candidate but could still report a speed including that displacement.
Such an interval now sets `frame=0`. The combined speed is unavailable.
The archived summaries alone do not say whether a listed run hit this
fallback.

Use `--matched` to run live, coast and inert with the same initial data
and numerical parameters for each named variant. The reference C/O
pulse here is A = 3. The original `--groups controls` keeps A = 1.5.
In matched mode `weak` uses A = 1.5 or 0.4 GK, and `cold` uses 0.25 GK.
`half_dt` halves CFL unless a fixed step was specified. The optional
`--dt` is in seconds and a CFL violation stops the run. Choose a common
stable step for a strict space-only comparison. `--radial` sets target
rows per R, independently of basal zones per R. It uses the same nearest
integer row count for the requested H. For H = 2R, the examples keep
the seed on cell faces.

```sh
python3 -B tests/helium_shell/check_series.py
s=tests/helium_shell/series.py
exe="$b/Release/shell"
python3 -B "$s" "$exe" "$b/paired" --matched reference half_dt cap unmasked weak
python3 -B "$s" "$exe" "$b/environment" --kinds he --matched cold half_g thin mix
python3 -B "$s" "$exe" "$b/arc" --kinds he --levels 2 4 8 --radial 8 --matched reference half_dt
for nr in 2 4; do
    python3 -B "$s" "$exe" "$b/depth$nr" --kinds he --levels 8 --radial "$nr" --matched reference half_dt
done
```

The (8,8) endpoint is shared by both grid sweeps. These commands specify a
larger study than the measured subset below. `pairs.csv` records
the original pair decision, whether shutoff occurred, all three mean
speeds and the live-minus-coast difference in cm/s. It independently
reconstructs the three live interval speeds and their spread from the
printed positions, times and upstream velocities. Empty speeds indicate
unavailable measurements. `local_source=1` requires positive net loss and
positive local heating in **each** interval. Zero means at least one
interval lacks that evidence. A gap or missing transit leaves it blank.
Require both a separated candidate and this independent source evidence
before considering finite-distance support. Even then, test persistence
under refinement. A success in this experiment cannot demonstrate merger
ignition.

The bound in [detonation.hpp](../include/detonation.hpp) is

    max(|Δe|/e, ½ Σᵢ |ΔXᵢ|) ≤ f min(1, Δt cₛ/ℓ).

Here ℓ = min(Δs r/b, Δr) in a uniform annulus. At equal spacings it
equals Δr. In the short-step limit, halving CFL leaves the bound per
second unchanged at fixed state, whereas halving both widths doubles
it. Keeping Δr = 25 km in the arc sweep holds ℓ fixed and preserves
the basal row, vertical seed extent and hydrostatic profile. The
complementary depth sweep keeps Δs fixed. The bound need not be active.
See [Kushnir & Katz §3.1](https://arxiv.org/pdf/1912.06151#page=4)
on broadening and [Brady & Zingale](https://arxiv.org/abs/2505.07918)
on shock suppression. [Moore et al. Fig. 6](https://arxiv.org/pdf/1308.4193#page=5)
vary gravity at fixed basal density to investigate post-shock expansion.
Their geometry and overlying column differ from this truncated annulus.
No published calculation with this exact annulus and pulse pair was found.

### Compression error in the C/O control

The original C/O control with CFL 0.6 failed during central compression.
Reproduce it with

```sh
"$b/Release/shell" co 4 1e4 1e7 1e8 1.5 0.6 1 amr inert mask
```

At step 164 the central cell reached 2.3085 × 10⁷ g/cm³ and
2.3845 × 10¹⁷ erg/g after transport, outside the Helmholtz inversion
range. This happened with reactions off. The uniform reactive case
also failed at CFL 0.6. The uniform inert case finished at CFL 0.3.
The lower reference CFL leaves the EOS and front criteria unchanged.
The runner rejects a failed solve without flooring energy or temperature.

## Equilibrium anchors

`--profile /path/to/primary.data` reads an outer-to-inner OctoII DWD
equilibrium model. It takes the radius and enclosed mass at the outermost
core face, He thickness to the outermost face, and the innermost He zone
density, T and composition as **base-face anchors**. Use the innermost
C/O zone for the separate uniform implosion. This reconstruction assumes
equal C and O fractions and uses an isothermal layer. It does not replay
the radial table, tidal distortion or time-dependent impact conditions.
It rejects unsupported compositions and inadmissible atmospheres.
Replaying an impact requires a resolved parent profile, history and
inflow boundary data.

The [binary stability controls](merger_stability.md) give an isolated
primary base radius of 4,816.706 km and a thickness of 661.95 km. Near the
base they found 263,257 g/cm³ at 10,000,045 K. Mapping onto 625 km radial
bins gave 37,432 or 162,121 g/cm³ with a half-cell shift. Neither bin
average represents measured pre-ignition fuel. A refined replay cannot
recover the parent gradients lost at initialization.

Using the isolated primary (file SHA-256
`713dc8aa1d671f8007e1e4c156929959cdc1567354ebeb4c48dda84a0afe98ec`),
the n = 4 isothermal reconstruction lost hydrostatic support before the
outer face. This invalid initialization has no propagation classification.
At n = 8 the same full layer admitted a solution with 26 radial cells.
The pressure wave passed 8R, reached 9.27R and missed the final probe
by the end of the 1.745 s run. At 8R the band had X(He) = 0.999999
and q = 6.80 × 10¹¹ erg/g. There is no four-probe speed for this case.
The central anchor at 3.391 × 10⁷ g/cm³ gave a peak of 3.800 × 10²⁵
dyn/cm² without heating. To repeat without the table, run

```sh
"$b/Release/shell" co 4 1e4 33908728.494241424 10000051.187879805 1.5 0.15 1 uniform live mask
for n in 4 8; do
    for height in 33097491.09195319 66194982.18390638; do
        if [ "$n" = 4 ] && [ "$height" = 66194982.18390638 ]; then continue; fi
        "$b/Release/shell" he "$n" 2e7 263256.9979340148 10000045.143986797 2e9 0.6 1 uniform live mask \
            481670638.90263003 "$height" 566317019.4164305 1
    done
done
```

Cutting the layer to 331 km while keeping the same base conditions gave
2292 and 2444 km/s at n = 4 and 8. The corresponding interval mean heats
were only 4.84 and 3.16 × 10¹⁴ erg/g. Neither pressure wave met the
burning criterion. This sensitivity test removes the outer half of the
layer and cannot stand in for the full profile.

## Controlled measurements

The runs below used one CPU, GCC 13, strict floating point, Helmholtz
and aprox13 unless otherwise noted. The hydrostatic, reactive refinement,
inert focusing and quiet reactive controls passed in ASan + UBSan Debug,
Release and he-burn-19am Release. Debug and Release emitted identical
histories at n = 2 for the live AMR core and inert AMR shell.

### Lateral propagation

| Cells/R | Δs (km) | Live D (km/s) | Range over three intervals | Coast D (km/s) | Inert reach/R |
|---:|---:|---:|---:|---:|---:|
| 2 | 100 | 4433 | 4046–4912 | 2337 | 2.01 |
| 4 | 50 | 5885 | 5123–6923 | 3202 | 2.45 |
| 8 | 25 | 7780 | 7147–8473 | 3783 | 2.89 |

The speed increased by 33% and then 32% under successive refinements.
Despite the separation from coast, the live wave accelerated too much for
the common criterion. At n = 8 the interval ratio was 1.185, above the
1.15 limit. The final lag had fallen to 0.46R and the last band had
X(He) = 0.473 and q = 7.96 × 10¹⁷ erg/g.
At n = 4 the last three lags were 1.13, 1.17 and 1.14 R. The last band
still had X(He) = 0.747 and q = 3.77 × 10¹⁷ erg/g. The shortest accepted
reaction duration was only 4.68% of a hydro step. Even the 0.4 GK seed
produced a pressure wave reaching 10R, with D = 5677 km/s at n = 4.
The colder 0.25 GK control stayed below the 2 P₀ detection threshold
for both n = 2 and n = 4. The n = 8 comparison used the live, inert
and coast modes. The command above also requests the 0.4 GK case.

Coarse n = 2 speeds in km/s show sensitivity to the seed environment.
All ten failed the propagation test. The sign of the pollution effect
depends on the network at this resolution.

| Network | Pure | 90/5/5 | Half H | Half g | Twice b |
|---|---:|---:|---:|---:|---:|
| aprox13 | 4433 | 4583 | 6055 | 4480 | 4513 |
| he-burn-19am | 4546 | 4462 | 6313 | 4683 | 4629 |

At n = 2, halving the timestep gave 4609 km/s, disabling the shock mask
gave 6608 km/s and both adaptive buffers gave 4433 km/s. Fixed interfaces
at 4R and 8R gave 4077 and 4649 km/s. With the project cap of 0.1 the
pressure signal reached only 2.32R. At n = 4 the 0.1 cap allowed a
transit at 2524 km/s, with interval speeds of 1829–3119 km/s. Halving
the timestep with cap 1 gave 6033 km/s at n = 4 and 7771 km/s at n = 8.
The finest speed changed by 0.11% under timestep halving compared
with 32% under spatial refinement. The interval ratio remained above
1.15, so the half-step run also failed the front test.
These changes with resolution limit what can be inferred about
geometry and composition.

```sh
"$b/Release/shell" he 4 2e7 1e6 1e8 2e9 0.6 0.1 uniform live mask 5e8 4e7 5e8 1
for n in 4 8; do
    "$b/Release/shell" he "$n" 2e7 1e6 1e8 2e9 0.3 1 uniform live mask 5e8 4e7 5e8 1
done
```

### Which part of the speed trend changes after shutoff?

This is an audit of the rounded aprox13 measurements at `be100525`.
All speeds here are upstream-relative 4R–10R means in km/s. For a given
mesh the coast follows the live history through 4R. Subtract its speed
from the live speed on **that mesh** before differencing across meshes.

| Δs = Δr (km) | Live | Half CFL − live | Coast | Live − coast | Dmax/Dmin | Basal projection of live |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 4433 | +176 | 2337 | 2096 | 1.214 | 4389 |
| 50 | 5885 | +148 | 3202 | 2683 | 1.351 | 5856 |
| 25 | 7780 | −9 | 3783 | 3997 | 1.186 | 7761 |

* The live increments are +1452 and +1895. The half-CFL increments
  are +1424 and +1738. Neither contracts. The diagnostic ratio
  log₂(|D₁₀₀ − D₅₀| / |D₅₀ − D₂₅|) gives −0.38 and −0.29.
  A positive-order leading-error extrapolation has no support here
  ([NASA grid convergence tutorial](https://www.grc.nasa.gov/www/wind/valid/tutorial/spatconv.html)).
  The ±1 km/s rounding uncertainty of a difference between two rounded
  entries is small compared with the final grid change. Interval spread
  measures changing speed along the path. Neither spread nor timestep
  sensitivity is a confidence interval for a terminal velocity.
* Of those live increments, +865 and +581 persist in coast. The increments
  of the live-minus-coast difference are +587 and +1314 (up to 2 km/s
  from rounding). The finest change depends strongly on the response to
  burning **after** 4R. Launch histories already differ across grids and
  shutoff changes the subsequent flow. This subtraction cannot apportion
  a causal fraction to the nuclear rates or to any particular guard.
* The projected speed divides the measured relative speed by
  1 + Δr/(2b), converting both motion and upstream drift to basal arc.
  This small metric correction cannot remove the trend. The sampled
  fuel state still changes with row height. The final depletion lag
  falls from about 228 to 92 km, or 4.54 to 3.67 local arc cells.
  The pressure wave gets closer to consumed fuel while the measured
  reaction layer remains sensitive to the grid.
* At 100 km removing the shock veto changes the speed by +49%, halving
  H by +37% and halving g by +1.1%. Halving H also places the top
  boundary at the heated patch and truncates the column. At 50 km
  reducing the seed to 0.4 GK changes the speed by −3.5%, whereas the
  project cap reduces it by 57%. The unmodified primary anchor at
  25 km has no fourth passage. Its small heat at 8R excludes treating
  that pressure signal as the strong reference front. These one-grid
  sensitivities cannot be used as fine-grid corrections.

The final pure-He band has depleted fractions of 0.253 and 0.527 on
the 50 and 25 km grids. Its heat per gram of material increases by
a factor of 2.111 while depletion increases by a factor of 2.083.
The ratio q/(1 − X(He)) changes by just 1.36%, from 1.490 to 1.510
× 10¹⁸ erg per gram of missing helium. These are ratios of advected
band means. The [planar 48-cell/R result](detonation_convergence.md)
has a similar ratio despite a different launch and geometry. Neither
ratio locates the heat source or determines a speed.

For C/O at A = 3 the 50 to 25 m increment is +2657 km/s (+45%).
The half-CFL change at 25 m is +40 km/s. At 12.5 m there is **no**
third speed. Dividing fixed-station separation by the difference in
depletion times would mix infall, advection and burning. Neither the
hot central cell nor a late pressure peak recovers the missing coast
experiment. See [Seitenzahl et al. §3.2](https://arxiv.org/pdf/0901.3677#page=13)
and [Shen & Bildsten §4](https://arxiv.org/pdf/1305.6925#page=6) for the
importance of continued coupling to the shock beyond the initial transient.

### Focusing

At n = 4 the pulse reached 2 P₀ at 0.414 ms. The central pressure peaked
at 7.065 × 10²⁴ dyn/cm² at 0.445 ms. Halving the timestep gave
6.742 × 10²⁴ dyn/cm². Moving the stationary interface from 4R to 8R
changed the peak from 3.723 to 4.365 × 10²⁴ dyn/cm². AMR with the
four- and eight-cell buffers gave 7.538 and 7.503 × 10²⁴ dyn/cm².
Both split 40 columns. The pulse with A = 2 at n = 4 produced heat
and a reflected wave reaching 4.25R. That wave missed the second probe.
The default pulse at this resolution generated no nuclear heating.

For A = 1.5 the peak increased from 3.393 to 7.065 to 21.13 × 10²⁴
dyn/cm² as the cell width fell from 50 to 25 to 12.5 m. At the finest
spacing a small heat release appeared, 1.71 × 10²⁹ erg/sr. The inert and
live central pressure peaks agreed to eight significant digits. Neither
reflected wave reached 4R. A coast without a 4R passage never switched
off and provides no independent evidence.

Stronger pulses at n = 4 produced outward pressure waves with speeds
in km/s as follows. For incomplete transits the table gives maximum
detected radius instead.

| A | Peak live P (dyn/cm²) | Live | Coast | Inert | Shortest live reaction step / hydro step |
|---:|---:|---:|---:|---:|---:|
| 2.5 | 6.01 × 10²⁵ | 8167 | 9.25R | 6R | 6.86 × 10⁻⁴ |
| 3 | 1.04 × 10²⁶ | 8506 | 6447 | 7.75R | 7.28 × 10⁻⁵ |
| 4 | 2.57 × 10²⁶ | 8606 | 6939 | 6532 | 1.29 × 10⁻⁶ |

All three live cases had a final carbon depletion lag of 1.375R and
X(O) above 0.45 in the last band. At A = 4 even the inert shock
crossed all probes. The last upstream sample in the live run failed
the fresh-fuel check. The minimum reaction durations show severe
limiting in these implosions. These data cannot establish a
self-sustaining carbon front.

At A = 3, halving the timestep at 25 m changed D from 8506 to 8546 km/s.
Spacing mattered much more. At 50 m D was 5849 km/s and the mean
interval heating was only 4.08 × 10¹³ erg/g. At 12.5 m the central
pressure peaked at 4.732 × 10²⁶ dyn/cm² at 0.315 ms. The tracker
lost the outgoing shock at 2.375R. The shortest accepted reaction
duration was 4.88 × 10⁻⁷ of a hydro step. Treat this case as unresolved.

The fixed stations at 12.5 m reveal why. Each row gives the first
sample with X(C) below 0.25 and the time of the station's highest
pressure after the central maximum. Times are rounded to the nearest
microsecond. Velocities are positive outward.

| Inner face | First X(C) < 0.25 (µs) | Velocity then (km/s) | Post-focus pressure peak (µs) |
|---:|---:|---:|---:|
| 2R | 307 | −4825 | 338 |
| 4R | 347 | 2844 | 348 |
| 6R | 370 | 4626 | 371 |
| 8R | 390 | 5698 | 391 |
| 10R | 409 | 6451 | 410 |

At 2R carbon was already depleted in infalling gas before the center
reached 2 P₀ at 311 µs. Farther out, the sequence is consistent with
outward burning after the peak. At 10R the recorded heating rate was
2.47 × 10²³ erg/g/s at the crossing. At 4R and 8R it was zero at the
first depleted sample. The inert run had no heating or carbon depletion.
These Eulerian histories cannot distinguish propagation into fresh
fuel from transport of ash at every station. The missing 4R shock
passage also prevents an independent shutoff test. The 1179 live
station records added no change to the original center or result
records, which matched byte for byte.

Repeat these additional controls with

```sh
for n in 2 4; do
    "$b/Release/shell" he "$n" 2e7 1e6 1e8 2.5e8 0.6 1 uniform live mask 5e8 4e7 5e8 1
done
for amplitude in 2.5 3 4; do
    for mode in live coast inert; do
        "$b/Release/shell" co 4 1e4 1e7 1e8 "$amplitude" 0.15 1 uniform "$mode" mask
    done
done
for n in 2 8; do
    "$b/Release/shell" co "$n" 1e4 1e7 1e8 3 0.15 1 uniform live mask
done
"$b/Release/shell" co 8 1e4 1e7 1e8 3 0.15 1 uniform inert mask
"$b/Release/shell" co 4 1e4 1e7 1e8 3 0.075 1 uniform live mask
```

## Matched source and resolution tests

We repeated the standalone experiments on Sagan with GCC 15, aprox13 and Release
`-O3 -DNDEBUG -fno-fast-math -ffp-contract=off`. AMReX 015c14b6 and
Microphysics 99b9b47c match the pinned trees. The reference runs used
23437da3 plus the fixture changes, including shared physical constants.
The interruption and sensitivity runs used 933932da plus those
changes and the interruption option. The reference binary had SHA-256
`3026ac879ee3862a13c9f2a3447213d42cbb7baec3416d25ef5d3386867cb6b5`.
Each `inputs.json` records its executable digest. Debug with ASan and UBSan
and the same floating-point flags exercised `Shell.Controls`.

Across 31 triplets (93 runs), the largest normalized budget residual
was 1.51 × 10⁻¹³. Reconstructing relative distances from the passage
logs reproduced every available transit within 10⁻⁷ relative error.
One additional C/O run interrupted the source after tracking failed.
The only separated candidate was the unmasked 25 m C/O case.

Run `--levels 2 4 8 --matched reference` for both fuels.
Each case has its own coast and inert runs. A dash denotes no
valid transit. All speeds refer to the upstream gas in km/s. N is the
number of cells per R and each interval runs from one probe to the
next at 4, 6, 8 and 10R. The intervals are correlated samples of the
same wave. No independent replicate or statistical error is implied.

At 100 km the last helium band has substantial advected heat
(4.48 × 10¹⁶ erg/g) even though all 24 eligible basal cell updates
are shock-masked and their network heat and helium loss are zero.
This combination is possible because the band includes previously
heated material. It cannot establish an attached reaction zone.
At 50 m the C/O live and shutoff speeds differ by less than
0.03 km/s. Local carbon loss vanishes in the last two intervals.
Compression alone accounts for a signal of this speed.

### Where the energy is released

The table reports accepted source increments summed over the new part
of each passage, requiring a seed tracer below 1%.
Each entry is fuel mass removed / nuclear energy delivered, in g and erg
per axial cm for the shell or per steradian for the core. The triplets
below are from `--matched reference`. The launch used 2 GK for He and
A = 3 for C/O. All available passages here had zero missed steps.

| Fuel | Spacing | 4→6R | 6→8R | 8→10R | Tagged updates / selected updates at 8→10R |
|---|---:|---:|---:|---:|---:|
| He | 100 km | 1.48e19 / 9.74e36 | 3.79e18 / 2.28e36 | 0 / 0 | 24 / 24 |
| He | 50 km | 2.89e19 / 4.10e37 | 3.00e19 / 4.45e37 | 3.79e19 / 5.71e37 | 70 / 96 |
| He | 25 km | 3.16e19 / 4.72e37 | 3.18e19 / 4.78e37 | 3.64e19 / 5.50e37 | 161 / 404 |
| C | 50 m | 9.72e12 / 2.13e30 | 0 / 0 | 0 / 0 | 0 / 69 |
| C | 25 m | 7.45e19 / 2.94e37 | 2.38e12 / 4.02e32 | 0 / 0 | 136 / 208 |

For the final interval in He, normalize the local loss by
ρ_inner Δr (x₁₀ − x₈), the original fuel per axial cm in a basal
strip of this length. Here x includes the radial metric. This ratio
rises from zero to 0.196 to 0.367 as the cell width falls. The raw
50 and 25 km losses look similar because the row thickness halves.
These are source sums divided by fixed reference masses. Fuel can
move into or out of the row, so the ratios do not give Lagrangian
burn fractions. The fraction of sampled updates vetoed by the mask
is 100%, 73% and 40% in the same interval. Finer grids leave more
of the reaction zone outside the veto. All three waves still fail
the existing propagation test.

At 25 m the C/O wave runs 2060 km/s faster than coast and has an
interval speed ratio of just 1.094. The 10R band contains depleted
carbon (X = 0.339) and 1.15 × 10¹⁷ erg/g of advected heat. Even the
instantaneous specific heating rate in the 1.5R band peaks at
1.31 × 10²³ erg/g/s. Yet none of the 208 eligible updates in the last
interval releases heat outside the 8R mass surface. The peak can come
from gas already enclosed at the preceding probe or the excluded cell
straddling that surface. Expansion can bring this material back into the
sampling band. Continuing reactions elsewhere can accelerate a shock.
Neither the speed excess nor the hot band shows a coupled carbon front
in fresh fuel. This conservative selection can miss a narrow zone within
the straddling cell. It does not prove that a physical front is impossible.

### Carbon depletion without a continuous track

For the 12.5 m, A = 3 run, take the first output at each station with
X(C) < 0.25. Subtract `burnN` from 0.5 − X(C) to recover the net
transport contribution. A negative value indicates replenishment by
flow. Times are measured from launch, rounded to 0.1 µs. The output
cadence is eight hydro steps, so this gives an upper bound on the first
crossing time, with no interpolation. These numbers use the current
build. For example the 6R velocity is now 4640 km/s.

| Station | Time (µs) | X(C) | Local net loss | Transport loss | Velocity (km/s) | Rate at sample (erg/g/s) |
|---:|---:|---:|---:|---:|---:|---:|
| 2R | 306.9 | 0.2084 | 0.4079 | −0.1163 | −4824 | 1.51e23 |
| 4R | 346.8 | 0.1795 | 0.1582 | 0.1623 | 2844 | 0 |
| 6R | 369.9 | 0.0797 | 0.1939 | 0.2264 | 4640 | 2.52e23 |
| 8R | 390.1 | 0.0886 | 0.1590 | 0.2524 | 5700 | 0 |
| 10R | 408.9 | 0.0385 | 0.1923 | 0.2692 | 6451 | 2.47e23 |

The early carbon loss at 2R is local even before central focus. At 4R
and 8R the instantaneous rate vanishes at first sampled depletion, yet
the accumulated network loss is positive. Transport contributes over
half the measured depletion at every station from 4R on. The data rule
out pure ash advection, but leave the role of compression unresolved.

The live pulse peaks at 315.0 µs. Tracking ends at 2.375R and the
run records 7254 missing steps after first detection. `unlinked4`,
`unlinked6`, `unlinked8` and `unlinked10` report the first time in
seconds that a converging jump at the exact probe face satisfies the
pressure test after launch but lies more than four fine cells beyond
the maximum tracked reach. Zero indicates no such rejection. The four
times are 338.9, 362.8, 383.3 and 402.3 µs. A compression signal exists
at each face. Its identity across the gap is unknown. We retain zero
tracked passages and no speed, and do not count coast as a shutoff.

### Source interruption after loss of continuity

[Shen & Bildsten](https://arxiv.org/pdf/1305.6925#page=6) used shock
and composition trajectories to distinguish decoupling from ignition.
[Brady & Zingale](https://arxiv.org/abs/2505.07918) compared permitted
and suppressed burning at compressive jumps. We found no published
equivalent to interrupting this particular pulse at a jump rejected
by a tracking rule. Here that interruption tests the importance of
continued nuclear energy input when ordinary coast never switches.

```sh
"$b/Release/shell" co 8 1e4 1e7 1e8 3 0.15 1 uniform interrupt mask
```

Use this secondary control **only for C/O**. Turn off all reactions
after the first unlinked jump at 4R, only if no tracked passage has
occurred. The program fails if the event is absent, or if integrated
heat or fuel loss changes after shutoff. It never credits this event
as a passage or allows an interrupted run to qualify as a candidate.

All 540 output lines before the interruption record match the live
history exactly, excluding the runner's command line.
At 338.89 µs, total heat and carbon consumption freeze at 4.8674 × 10³⁸
erg/sr and 5.3521 × 10²⁰ g/sr. The live run ends at 2.9653 × 10⁴⁰
erg/sr and 2.3911 × 10²² g/sr. In both runs the maximum tracked
radius remains 2.375R. At 6, 8 and 10R, the first rejected jumps now
occur at 367.6, 396.3 and 424.5 µs. They are 4.8, 13.0 and 22.2 µs
later than with continued burning. Thus ongoing reactions change the
outgoing compression substantially, but a compression reaches all
these faces even after shutoff.

At 8R, X(C) falls below 0.25 at 561.2 µs and reaches a sampled minimum
of 0.0211 with **zero** accumulated local carbon loss. Transport alone
can produce strong apparent depletion there. At 10R the interrupted
run bottoms out at 0.2764. This control makes the distinction between
advection and local consumption observable. It cannot identify a
self-sustaining detonation across a tracking gap.

### Independent arc, depth and timestep controls

The additional tests used the GCC 15 Release rebuild with the
interruption option (SHA-256
`35f28f3b61ac99ecfe89653e3f9e26da208e06eaa5885b41e0cd2d4e4fd0ea34`).
They keep the same passage gates. For the spatial comparison all
three modes take **exactly 0.75 ms** steps, below the CFL bound
checked at each update. Use the same T, ρ, gravity, H = 2R and 2 GK
patch as the reference. The table gives live / coast speeds in km/s. None of
the inert runs reaches the fourth probe.

| Basal arc Δs | Δr = 100 km | Δr = 50 km | Δr = 25 km |
|---:|---:|---:|---:|
| 100 km | 4662 / — | 4795 / 2146 | untested |
| 50 km | 6126 / 3286 | 6046 / 3176 | 6170 / 3154 |
| 25 km | untested | 7494 / 3508 | 7796 / 3792 |

The 100 km square-grid coast peaks at 9.81R and misses 10R.
For square grids the two live increments are +1384 and +1750 km/s.
The corresponding order estimate is −0.34. A fixed hydro timestep
retains the strong spatial trend. At 25 km the interval spread is
7129–8513 km/s, still outside the stationary-speed gate. The final
interval has 169/427 eligible updates masked and positive helium loss.

The dominant change is along the arc. Holding Δr = 50 km fixes
the basal hydrostatic state and radial seed sampling. Reducing
Δs from 100 to 50 km then adds 1250 km/s. With Δr = 25 km,
reducing Δs from 50 to 25 km adds 1625 km/s. Both comparisons
also hold the limiting length ℓ = Δr fixed. In the latter, the
fraction of vetoed updates in the last eligible band falls from
176/225 to 169/427 and the depletion lag falls from 1.15R to 0.47R.
Coast adds 638 km/s while the live excess over coast adds 987 km/s.
Resolution affects both the compression history and the burning.

In contrast, changing only Δr from 50 to 25 km adds 125 km/s at
Δs = 50 km and 302 km/s at Δs = 25 km. At Δs = 50 km the full
depth sequence is nonmonotone. These contrasts depend on the order
of refinement. Rounding contributes up to 1 km/s per difference,
much smaller than the variation with the other grid direction.
The pressure threshold uses the local basal cell. Its reference
P₀ changes from 2.621 to 2.733 to 2.791 × 10²² dyn/cm² along the
depth sequence, another reason to isolate the arc.

Changing the fixed step from 1.5 to 0.75 ms at 100 and 50 km
moves the live speeds from 4652 to 4662 (+0.22%) and from 5974 to
6046 (+1.20%). On the 50 km grid coast falls from 3218 to 3176 km/s.
Coast never finishes at 100 km with either fixed step. In particular,
completion of a weak pressure transit is itself timestep sensitive.

For C/O with a common 125 ns step and A = 3, **all three** 50 m
histories stall at 9.5R after three passages. At 25 m the live and
coast speeds are 8545 and 6405 km/s. The live central pressure peaks at
9.37 × 10²⁵ dyn/cm², about 10% lower than with CFL 0.15, while D rises
just 0.46%. The last 318 eligible updates still have zero carbon loss.
The finest 12.5 m CFL run requires a step as short as 45.1 ns, so the
125 ns series stops at 25 m. It provides no three-grid order estimate.

For scale, consider just the finite sampling of arrival time. For
continuous monotone crossings bracketed in successive hydro outputs,
the two endpoint delays each lie between zero and one timestep. The
measured transit duration can then be off by up to one step. Holding
the measured relative distance fixed, an N-step duration gives at most
D/(N−1) change in D from timing alone. The 0.75 ms square He cases
span 341, 266 and 206 steps, giving about 14, 23 and 38 km/s. The 125 ns
C/O transit spans 544 steps, giving 16 km/s. These conditional scales
exclude correlated changes in position and upstream motion, tracker
failures, finite volume error and sensitivity to burning controls.
Physical speed uncertainty therefore remains undetermined.

### Matched sensitivity checks

At 100 km with aprox13, each row changes one launch or numerical
input and repeats live, coast and inert. No inert run completes and
no live run qualifies. “All” means positive local net loss and heating
in each of the three intervals. “Some” means at least one interval
lacks that evidence. It carries no speed or ash requirement.

| Change | Live (km/s) | Coast (km/s) | Local source |
|---|---:|---:|---|
| Reference | 4433 | 2337 | Some |
| CFL 0.3 | 4609 | 2187 | Some |
| Mask off | 6608 | 3164 | All |
| Cap 0.1 | — | — | No 4R passage |
| 0.4 GK seed | 4197 | — | All |
| 0.25 GK seed | — | — | No detection |
| Half g | 4480 | 2137 | Some |
| Half H | 6055 | 4601 | Some |
| 90/5/5 | 4583 | 2140 | Some |

Reducing H raises the coast speed by 2264 km/s, more than the
1622 km/s increase when burning continues. The new top boundary
coincides with the outer edge of the heated region. Removing the
shock veto also accelerates coast, but by only 827 km/s against
2175 km/s live. Unmasked burning is a sensitivity test. It gives
the largest live speed and largest interval ratio (1.57) in this
set. Applying the project cap leaves the compression at 2.32R.
The 0.4 GK live signal reaches the last probe but its coast stops
at 8.77R. At 10R in the weak run just one of 27 sampled
updates escapes the mask and X(He) in the band is still 0.94.
This sweep cannot bound a merger ignition threshold.

At 25 m, with the same A = 3 unless indicated, the reference and
half-CFL C/O cases both lack fresh carbon loss in the final interval.
Opening the mask changes the result qualitatively.

| Change | Live (km/s) | Coast (km/s) | Inert reach/R | Decision |
|---|---:|---:|---:|---|
| Reference | 8506 | 6446 | 7.75 | Fails |
| CFL 0.075 | 8546 | 6396 | 7.50 | Fails |
| Cap 0.1 | 6203 | — | 7.75 | Fails, coast stops at 8.75R |
| Mask off | 10496 | 6983 | 7.75 | Separated candidate |
| A = 1.5 | — | — | 2.00 | No 4R passage, no heat |

With the mask off, the three speeds are 10097, 10670 and 10793 km/s.
The post-4R lags are all 0.875R. The final band has X(C) = 0.106,
X(O) = 0.250 and q = 3.885 × 10¹⁷ erg/g, versus 6.68 × 10¹² erg/g
in coast. Net carbon loss in new mass is 4.61, 6.03 and 5.90 × 10²⁰
g/sr. Each interval releases heat without tracking gaps. This is a
positive finite-distance experiment with an important limitation.
The sensor tags 212/310, 184/229 and 170/191 of the sampled updates.
These counts measure overlap with the numerically broadened shock.
They do not measure the fraction of energy released inside the shock.
The positive result depends on letting reactions proceed there.

On the neighboring grids with the same open mask, 50 m gives
5849 km/s live and coast, with no local source in the final interval.
At 12.5 m the tracker reaches only 2.25R despite a peak pressure of
3.147 × 10²⁶ dyn/cm². The jumps at 333.3, 354.4, 372.9 and 390.3 µs
are all unlinked. There is no fourth passage, hence no refined speed
or independent shutoff. The isolated success at 25 m does not
establish a converged carbon detonation. The 12.5 m failure to track
does not establish extinction either.

### Reproducing the measured subset

Use the standalone Release configuration above with `g++-15`.
Use a fresh directory for each call. For the interrupted run, use
the [separate command](#source-interruption-after-loss-of-continuity).

```sh
s=tests/helium_shell/series.py
exe="$b/Release/shell"
python3 -B "$s" "$exe" "$b/medium" --kinds he co --levels 2 4 --matched reference
python3 -B "$s" "$exe" "$b/fineHe" --kinds he --levels 8 --matched reference
python3 -B "$s" "$exe" "$b/fineCO" --kinds co --levels 8 --matched reference
python3 -B "$s" "$exe" "$b/space" --kinds he --levels 2 4 8 --dt 0.00075 --matched reference
python3 -B "$s" "$exe" "$b/along" --kinds he --levels 2 8 --radial 4 --dt 0.00075 --matched reference
python3 -B "$s" "$exe" "$b/deep" --kinds he --levels 4 --radial 8 --dt 0.00075 --matched reference
python3 -B "$s" "$exe" "$b/shallow" --kinds he --levels 4 --radial 2 --dt 0.00075 --matched reference
python3 -B "$s" "$exe" "$b/heTime" --kinds he --levels 2 4 --dt 0.0015 --matched reference
python3 -B "$s" "$exe" "$b/coTime" --kinds co --levels 2 4 --dt 1.25e-7 --matched reference
python3 -B "$s" "$exe" "$b/hePerturb" --kinds he --levels 2 --matched half_dt unmasked cap weak cold half_g thin mix
python3 -B "$s" "$exe" "$b/coPerturb" --kinds co --levels 4 --matched half_dt cap unmasked weak
python3 -B "$s" "$exe" "$b/coMask" --kinds co --levels 2 8 --matched unmasked
```
