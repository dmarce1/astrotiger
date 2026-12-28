# Does the limiter damp the star over a full rotation?

**We found no consistent spin-down from limiting in either projection.** Relative to the bypass controls, the limited stars finished faster by $3.17\times10^{-16}$ and $5.10\times10^{-15}$ of the initial spin. The mixed filters triggered 6.12% more limiter interventions than the previous projection. With the limiter on, the mixed star gained a small amount of kinetic energy over the turn.

These are four trajectories of a recovered equilibrium at one resolution, with no imposed perturbation. Small differences accumulate. The experiment cannot separate roundoff from truncation error, measure the decay rate of an excited mode or exclude slower damping over many rotations.

The [radial perturbation experiment](nodal_hermite_radial.md) measures how the amplitude decays after a small outward velocity kick using these same four configurations.

![Kinetic loss and spin changes with and without the limiter, followed by the paired kinetic and thermal differences through one turn](results/nodal_hermite_rotation.png)

## End of the turn

The numerical entries are in units of $10^{-15}$. Positive kinetic loss means $K$ decreased from its initial value. Positive spin change means the star rotated faster. Each column uses its own initial value as denominator.

| Projection | Density limiter | Kinetic loss | Spin change | Change in $L_z$ | Change in $I_z$ |
|---|---|---:|---:|---:|---:|
| Previous | On | +2.885 | −2.586 | −0.299 | +2.286 |
| Previous | Bypassed | +2.243 | −2.902 | +0.660 | +3.562 |
| Mixed | On | −5.258 | +1.904 | +3.355 | +1.451 |
| Mixed | Bypassed | +2.611 | −3.197 | +0.586 | +3.784 |

With the previous projection, the limited star ended with less kinetic energy than its control even though its spin was slightly higher. Its moment of inertia increased less. For the mixed projection, the limited run's increase in angular momentum and smaller increase in inertia both contributed to its higher spin.

For cylindrical radius $s$, define $I_z=\int\rho s^2\,dV$ and $\Omega_{\rm eff}=L_z/I_z$. With $\ell=\Delta L_z/L_{z0}$ and $i=\Delta I_z/I_{z0}$, the signed relative change in spin is $(\ell-i)/(1+i)$. Let $K_{\rm rel}$ denote the kinetic energy relative to rigid rotation at $\Omega_0$. Completing the square for the initially rigid star gives

$$
K = K_{\rm rel} + \Omega_0 L_z - \tfrac12\Omega_0^2 I_z,\qquad
\frac{K_0-K}{K_0} = i-2\ell-\frac{K_{\rm rel}}{K_0}.
$$

The largest absolute residual of the normalized identity was $2.82\times10^{-30}$. We also checked the inner and outer regions separately, motivated by the sensitivity of surface angular momentum to resolution in [Stergioulas, Font & Kokkotas, section 6](https://arxiv.org/pdf/gr-qc/9904009#page=9) for a different stellar model. Inside and outside a fixed cylinder of radius $R_{\rm LE}/2$, the largest absolute fractional spin changes across the four histories were $1.34\times10^{-14}$ and $8.29\times10^{-15}$ or less. Matter can cross this cylinder.

## Did the differences accumulate?

The paired loss is $(K_{\rm bypass}-K_{\rm limited})/K_0$. The paired thermal gain is $(U_{\rm limited}-U_{\rm bypass})/K_0$. Positive values mean the limited star has less kinetic energy or more internal energy than its control. All energy entries below use $K_0$ as denominator.

| Diagnostic | Previous | Mixed |
|---|---:|---:|
| Final paired kinetic loss | +6.43e−16 | −7.87e−15 |
| Largest absolute paired kinetic loss | 7.68e−15 | 1.04e−14 |
| Changes of sign in paired kinetic loss | 16 | 23 |
| Linear slope of paired kinetic loss per turn | +9.27e−16 | −7.58e−15 |
| Final paired thermal gain | −8.45e−15 | −1.64e−15 |
| Largest absolute paired thermal gain | 1.62e−13 | 1.53e−13 |
| Final integrated absolute difference in kinetic energy density | 5.87e−13 | 6.07e−13 |
| Final integrated absolute density difference / initial mass | 3.95e−14 | 3.02e−14 |

Both projections had **negative average paired kinetic loss in the final quarter**, −2.21e−16 and −6.06e−15. The mixed case shifted toward more kinetic energy with limiting in the second half. In the previous case the difference oscillated and had reversed again at the endpoint. Least-squares slopes describe these two correlated histories. They should not be extrapolated.

Local differences grew while their signed contributions largely canceled. The largest mass-weighted RMS departure from the initial rigid velocity field was $5.46\times10^{-13}$ of the initial rotational RMS speed. Both limited runs ended slightly cooler than their controls. Internal energy also responds to pressure work and changes in binding energy. Across the four runs, the maximum absolute residual of $(\Delta U+\Delta K+\Delta W+E_{\rm escaped})/K_0$ was $2.48\times10^{-13}$. This is comparable to the thermal excursions, so they do not isolate irreversible heating.

| Limiter diagnostic | Previous | Mixed |
|---|---:|---:|
| Eligible face decisions over all stages | 1,302,808,320 | 1,302,808,320 |
| Hits | 2,529,198 | 2,683,968 |
| Withheld density increment at most one local ULP | 623,504 | 625,976 |
| Withheld density increment over 64 local ULPs | 64,137 | 71,099 |
| Maximum local ULPs | 224.15 | 248.00 |
| Gross withheld transfer / initial mass | 2.028e−16 | 2.230e−16 |

The 37.5% increase in hits in the [clipped trial](nodal_hermite_limiter.md) and 1.10% increase over [three dynamical times](nodal_hermite_long.md) illustrate how sensitive the count is to the interval. Many local changes exceed one representable spacing. The gross sum measures withheld internal transfers. It does not measure escaped mass or dissipated energy.

## Run and verification

We ran both degree-three projections on MrCharlie through $T=2\pi/0.09=69.81317007977319$ in code units, about $16.887\,t_{\rm dyn}$. Both used $16^3$ cubic Gauss–Lobatto elements, a $32^3$ gravity mesh, 64 independent reciprocal James channels with 24 fixed symmetric cycles, SIMD HLLC fluxes and SIMD smoothing. Each projection constructed its own rotating $n=3/2$ polytrope in vacuum. Within each pair the two states started identically, used the same reference and step sizes, and solved their own gravity at each stage. Bypassing forces only the density limiter factor to one. This factor multiplies the entire antidiffusive flux. Angular momentum projection and the other corrections remain enabled.

* Each trajectory completed 1,638 steps of $t_{\rm dyn}/97$ followed by one shortened step to the common physical endpoint. All steps had ten stages, with no retries, fallbacks, positivity cuts or thermal shortfalls.
* Both [histories](results/nodal_hermite_rotation.csv.gz) reproduced all 292 reference rows per projection, field for field on their shared columns. Each includes one separate clipped check excluded from totals and trends. The first spherical field matched the serial implementation bitwise. We did not repeat the full evolution serially.
* Across all four runs, relative balance errors stayed below $1.92\times10^{-15}$ for mass, $9.23\times10^{-15}$ for total energy and $7.46\times10^{-15}$ for vector angular momentum, each normalized by its own initial magnitude. Escaped energy and axial angular momentum were zero.
* The [earlier definitions](nodal_hermite_long.md#reading-the-diagnostics) still apply. The new columns track time, turns, spin, inertia, axial angular momentum, the change in $W=\tfrac12\int\rho\phi\,dV$ divided by $K_0$, and escaped axial angular momentum and energy divided by $L_{z0}$ and $K_0$, respectively. The driver subtracts the nodal values in extended precision before summing.

## Reproduction

To check the archived histories and redraw the figure, run

```bash
python3 benchmark/nodal_hermite_rotation.py benchmark/results/nodal_hermite_long.csv \
    benchmark/results/nodal_hermite_rotation.csv.gz --plot turn.png
```

Omit `--plot` for a standard-library-only check. Plotting requires Pillow and DejaVu Sans. Reading the archive on MrCharlie and writing it out again reproduced the compressed CSV, summary and plot byte for byte.

To rerun the simulation, first use the [pinned setup and compilation commands](nodal_hermite_long.md#how-to-reproduce-the-run) with the updated [driver](nodal_hermite_long.cpp). We used GCC 13.3 on MrCharlie and six CPU threads per projection. The previous projection comes from `c35acbe`, the mixed headers from `3ddccc6` and the stellar hooks from `76eb121`. The shared archived gravity library has SHA-256 `55ffcf94a3b16b788725c623eb2328c4f7d119b1eba4c246bd3899415e3f6dc2`. Changing it can change the floating-point history. For the full turn use the following commands in the same shell in place of the three-dynamical-time runs.

```bash
for method in old mixed; do
    taskset -c "$cpus" "$out/$method/run" "$method" --rotation > "$out/$method.turn.csv"
done
python3 benchmark/nodal_hermite_rotation.py benchmark/results/nodal_hermite_long.csv \
    "$out/old.turn.csv" "$out/mixed.turn.csv" --output "$out/history.csv.gz" --plot "$out/turn.png"
```
