# How fast do the radial oscillations decay?

**The star's breathing motion damps in all four runs.** The RMS radius
oscillation shrank by 28.82–28.83% between the first and last complete
peak-to-trough measurements. They span 0.107 to 0.859 rotations. An
exponential fit to the eight measured amplitudes gives about **37% decay
per rotation**. The limiter accounts for a small part of that change.

![All four impulses produce nearly the same oscillation. Radius, velocity and density amplitudes decline while differences between treatments stay below 150 parts per million.](results/nodal_hermite_radial.png)

## Comparing the four trajectories

All runs completed one rotation, $T=2\pi/0.09=69.81317007977319$ in code
units, or about $16.887\,t_{\rm dyn}$. The mean period between like-signed
radius extrema was $3.629\,t_{\rm dyn}$, giving about 4.65 pulsations per
rotation. The endpoint falls between peaks. Directly comparing the initial
and final velocities would overstate the damping.

| Projection | Density limiter | First radius amplitude | Last radius amplitude | Observed loss | Fitted loss per turn |
|---|---|---:|---:|---:|---:|
| Previous | On | 0.000538833 | 0.000383490 | 28.829% | 36.963% |
| Previous | Bypassed | 0.000538841 | 0.000383545 | 28.820% | 36.952% |
| Mixed | On | 0.000538832 | 0.000383476 | 28.832% | 36.967% |
| Mixed | Bypassed | 0.000538840 | 0.000383531 | 28.823% | 36.955% |

Each amplitude is a fraction of the initial RMS radius. Switching the
density limiter on increased the **observed** loss by 0.0091 percentage
points in both projections. Switching from the previous to the mixed
projection increased it by about 0.0026 percentage points for either
limiter setting. The paired limiter effect changed sign early on.
By the last measurement the limited amplitudes were 143–144 parts per
million below their bypass controls. Using the sampled extrema directly
changes the observed loss by less than 0.00012 percentage points and the
fitted loss by less than 0.010 percentage points. Digits in the table
show the paired numerical differences at this resolution.

Two additional observables show the same trend. The signed radial
motion lost 28.55–28.56% in its measured amplitude and central density
lost 26.95–26.96%. Their fitted losses per rotation were about 36.5%
and 34.5% respectively. All twelve amplitude sequences decreased
monotonically. The fitted rates depend on the time interval and observable.

## Where did the motion go?

Near the last inward velocity peak at $16.33\,t_{\rm dyn}$, the total
radial kinetic energy was 49.05–49.07% of the initial kick energy.
The component proportional to radius accounted for 42.12–42.13% of the
kick energy. Roughly seven percent of the initial kick energy was therefore
still in **other radial motion** at that instant. This is evidence that
the velocity profile changed along with its amplitude. The kick can
excite several modes of a rotating star. The present data do not separate
phase mixing, exchanges with tangential motion or pressure and gravity,
and irreversible numerical heating. In particular the energy outside
the original velocity pattern cannot all be counted as dissipation.

Each trajectory completed 1,638 steps of $t_{\rm dyn}/97$ and a clipped
last step, with ten stages per step. There were no retries, fallbacks,
positivity cuts, thermal shortfalls, speed caps or redistributions.
The previous and mixed limited runs recorded 2,200,745 and 2,201,165
limiter hits respectively. Bypassed runs had zero. Across the four
histories, the maximum absolute fractional balance residuals, accounting
for escaped gas, were below $1.51\times10^{-16}$ for mass,
$2.39\times10^{-15}$ for total energy including gravity, and
$1.06\times10^{-16}$ for angular momentum. The largest escaped mass
fraction was below $1.67\times10^{-19}$. Good total energy balance allows
the energy of a particular oscillation to decrease.

## Measuring a breathing oscillation

The [unperturbed control](nodal_hermite_rotation.md) tested secular spin
drift. Here we excite the recovered rotating equilibrium with an outward
velocity proportional to distance from the center, following the type of
test in [Price et al., §5.8.1](https://www.cambridge.org/core/journals/publications-of-the-astronomical-society-of-australia/article/phantom-a-smoothed-particle-hydrodynamics-and-magnetohydrodynamics-code-for-astrophysics/182F569916933E20686B8032111A6182).
The [driver](nodal_hermite_radial.cpp) fits the equilibrium **before**
the kick so the well-balanced reference stays unperturbed.

For $t_{\rm dyn}=\sqrt{R_{\rm LE}^3/(GM)}$ we use
$\Delta\mathbf v=\alpha\mathbf x$ with $\alpha=10^{-3}/t_{\rm dyn}$.
At the Lane–Emden radius this is 0.1% of the dynamical velocity, about
$8.84\times10^{-4}$ in code units. Each wet node keeps its density and
internal energy and receives the corresponding momentum and kinetic energy.
The two impulses each added about $4.5083\times10^{-6}$ energy units. The
measured changes agreed with $K_{\rm kick}=\alpha^2 Q_0/2$ within
$2.5\times10^{-11}$ relative. Initial mass was unchanged and the largest
fractional change in $L_z$ was $1.8\times10^{-18}$.

With $Q=\int \rho r^2\,dV$ over the gas in the domain we measure

* The fractional change in RMS radius $\sqrt{(Q/M)/(Q_0/M_0)}-1$.
* Signed radial motion $D=\int \rho \mathbf x\cdot\mathbf v\,dV/(\alpha Q_0)$.
  This equals one after the impulse. Rigid rotation contributes zero.
* The mean fractional density change at the eight copies of the central node.
* Radial kinetic energy $K_r=\int \rho v_r^2\,dV/2$. The kinetic energy
  in the best instantaneous velocity fit proportional to radius is
  $K_{\rm coh}/K_{\rm kick}=D^2 Q_0/Q$. The analysis reconstructs $Q/Q_0$
  from the RMS radius and retained mass, up to the measured mass residual.

Following the amplitude analysis in [Cerdá-Durán, §3](https://arxiv.org/pdf/0912.1774#page=5),
take the largest excursion in each successive interval of one sign.
Exclude peaks at either endpoint. Estimate the vertex from a
[parabola through three samples](https://dsprelated.com/freebooks/sasp/Quadratic_Interpolation_Spectral_Peaks.html)
using the actual sample times. Each amplitude is half the distance between
neighboring opposite extrema, assigned to their midpoint. The middle panel
divides these by the first complete amplitude for each observable. The
bottom panel uses the unnormalized radius amplitudes, showing
$10^6(A_{\rm on}/A_{\rm bypass}-1)$ for each projection and
$10^6(A_{\rm mixed}/A_{\rm previous}-1)$ with both bypassed. Positive
values mean more oscillation remains in the numerator.

The fitted factor per turn is $\exp(bT)$, with $b$ the least-squares slope
of log amplitude against time and $T$ the rotation period in matching units.
These are descriptive slopes. Adjacent amplitudes share an extremum and
this single resolution cannot establish a converged damping time.

## Reproducing the measurement

The four MrCharlie trajectories use the [pinned long-run configuration](nodal_hermite_long.md#how-to-reproduce-the-run).
Each projection constructs its own rotating $n=3/2$ polytrope, then copies
the perturbed state for the two limiter choices. The bypass forces only the
density limiter factor to one. It multiplies the entire antidiffusive flux.
The angular momentum and positivity treatments remain enabled. The states
advance independently, with separate gravity evaluations. The stellar
setup uses $16^3$ cubic DG elements, a $32^3$ gravity mesh, 64 independent
reciprocal degree-three James channels with 24 symmetric cycles, SIMD
smoothing and SIMD HLLC surface fluxes. Each spherical seed matched the
serial gravity evaluation bit for bit.

Use Python 3 to validate the [histories](results/nodal_hermite_radial.csv.gz)
and print the diagnostics. The optional chart requires Pillow and DejaVu Sans.

```bash
python3 -B benchmark/nodal_hermite_radial.py benchmark/results/nodal_hermite_radial.csv.gz \
    --plot radial.png
```

The original startup check required a fractional pressure change below
$10^{-11}$. The previous projection stopped before step one at
$1.0647\times10^{-11}$ in cold surface gas where internal energy is a
small difference. For that run we checked positivity and bounded the
absolute internal energy change by eight double epsilons times total gas
energy at each node. The measured maximum ratio was $4.084\times10^{-16}$.
The mixed run passed the original check at $5.709\times10^{-12}$ and
continued with that binary. Only this startup diagnostic differs between
the two driver versions. The [archival patch](results/nodal_hermite_radial_mixed.patch)
reconstructs the exact mixed source in scratch space.

For a rerun, use the Bash setup in the linked long-run instructions
through the flags and environment exports. It extracts `c35acbe`, overlays
the stellar driver and three headers from `76eb121`, and replaces the
two transfer headers for the mixed projection with `3ddccc6`. Keep the
archived gravity library fixed. We checked the compiler dependencies
against these revisions. GCC 13.3 compiled the two drivers on MrCharlie.
The previous run used CPUs 0,3,4,24,27,28 and the mixed run used
5,9,10,29,33,34. Set `cpus` to six reserved logical CPUs for serial
reproduction of the two pairs.

```bash
cp benchmark/nodal_hermite_long.hpp "$out/"
cp benchmark/nodal_hermite_radial.cpp "$out/previous.cpp"
patch -s -F0 -o - benchmark/nodal_hermite_radial.cpp \
    <benchmark/results/nodal_hermite_radial_mixed.patch >"$out/mixed.cpp"
printf '%s  %s\n' \
    55ffcf94a3b16b788725c623eb2328c4f7d119b1eba4c246bd3899415e3f6dc2 "$archive/libgravity.a" \
    7898dce4797285613c34d5f9c9804da37a6cf4c4ac29117f636876dcb93b6f26 "$out/nodal_hermite_long.hpp" \
    11476f7a029e3e5e86201b65cbff4adc2a7e420b8f1b4396e73c9f82e6468d9e "$out/previous.cpp" \
    f39b6dca90edde54fcf3c1f28543f9a9ff99d81fb2255bcfce6fd03ab4feedbe "$out/mixed.cpp" | sha256sum -c -
for method in old mixed; do
    source="$out/previous.cpp"
    if [[ $method == mixed ]]; then source="$out/mixed.cpp"; fi
    taskset -c "$cpus" g++ "${flags[@]}" -I"$out" -I"$out/old/benchmark" \
        -I"$out/$method/include" "$source" "$archive/libgravity.a" -lfftw3 -o "$out/$method/radial"
    taskset -c "$cpus" "$out/$method/radial" "$method" >"$out/$method.csv"
done
python3 -B benchmark/nodal_hermite_radial.py "$out/old.csv" "$out/mixed.csv" \
    --output "$out/radial.csv.gz" --plot "$out/radial.png"
```
