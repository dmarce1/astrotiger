# Seeded helium shell and converging C/O shocks

These are **two independent initiation experiments**. The shell base reflects.
The core pulse is prescribed and has no calibrated relation to shell burning.
Neither experiment injects a perturbation into the unseeded DWD driver. A
positive pair here cannot establish a double detonation in the binary.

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
  the HLLC mass flux. Check mass, total energy including boundary work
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
reflection radius. Every n steps, record the cells immediately outside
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
shell he n R rho T Tseed CFL f uniform|amr|early|edge4|edge8 live|coast|inert mask|open b H g_b XHe
shell co n R rho T A     CFL f uniform|amr|early|edge4|edge8 live|coast|inert mask|open
```

Use even n for n finest cells per R. The annulus has round(H n/R) radial
rows. The unmasked control still detects jumps. Output contains one row
per passage, time histories and a final result. Heat totals are erg per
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
