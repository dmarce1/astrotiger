# Continuous HLLC shock control on a Mach 20 sphere

On 61³, the continuous transition reduced the final density mirror error by **14,200×** relative to the hard pressure switch. The large jump near t = 8 disappeared. The pressure rise still spans 1.47 cells and the nose pressure remains 4.64% below the stagnation reference.

![Relative density mirror RMS for three HLLC treatments on four meshes](results/bow_shock_continuous_mirror.png)

## Symmetry through 16 flow times

Each entry below is the relative RMS difference between cell-mean density and its two transverse reflections at t = 16. The measurement covers the central 15° cone through r = 1.35 R. The two rightmost columns use the same shock control outside the transition band.

| Cells | Original HLLC | Hard switch | Continuous |
|---|---:|---:|---:|
| 25³ | 7.24e−9 | 4.93e−10 | 5.30e−10 |
| 37³ | 1.31e−8 | 6.56e−9 | 4.58e−9 |
| 49³ | 2.74e−8 | 2.24e−9 | 1.58e−11 |
| 61³ | 2.07e−4 | 2.34e−5 | 1.65e−9 |

- **61³.** Sampling every 0.25 flow times after initialization, the hard switch peaked at 4.39e−5 at t = 10. The continuous run peaked at 1.08e−7 at t = 0.25 and stayed below 4e−9 at all samples from t = 7.25 onward.
- **Late growth.** The continuous 61³ error rose from 3.81e−11 at t = 15 to 1.65e−9 at t = 16. The two radial layers bracketing the shock midpoint accounted for only 0.38% of the squared mirror difference at t = 16, down from 99.56% with the hard switch. The [longer run](#follow-up-through-32-flow-times) follows the subsequent rise and decay.
- **Other meshes.** The final mirror error decreased by a factor of 142 on 49³ and by 30% on 37³. It increased by 7.5% on 25³, a difference of 3.72e−11. On all three meshes both controlled runs had their largest post-initialization sample at t = 0.25.

## Follow-up through 32 flow times

The late increase in the continuous 61³ run continued briefly. The relative mirror RMS rose by a factor of 64 from t = 16 to the highest sample in the extension, 1.06e−7 at t = 19. A smaller peak reached 2.75e−8 at t = 27.25. Every sample from t = 30 through t = 32 was below 5e−9. The final value was 49 times smaller than the peak. We see no sustained growth over this interval for this seed.

![Relative density mirror RMS, sampled every quarter flow time through t = 32](results/bow_shock_continuous_61_long.png)

The final error was 32% above its t = 16 value. Recomputing the RMS from the saved density field gave 2.18e−9. Its spatial distribution changed considerably.

| Flow time | Mirror RMS | Squared difference in first two wall layers | Squared difference in the two shock layers |
|---:|---:|---:|---:|
| 16 | 1.65e−9 | 49.05% | 0.38% |
| 32 | 2.18e−9 | 0.33% | 93.32% |

At t = 32 only 0.18% of the squared difference lay in the [eight columns and two layers associated with the old cutoff](bow_shock_61.md). The two snapshots cannot locate the t = 19 peak. From t = 16 to t = 32 the axial standoff changed by −1.24e−6 R and the pressure width changed by +0.000047 cells. Relative mass and energy balance errors remained below 3e−14 at all samples.

The t = 16 output retained the cell means only. We ran again from the same initial state using the same executable on MrCharlie, with 24 OpenMP threads in place of 12. All 65 overlapping samples matched exactly at the precision written for mirror RMS, standoff, nose pressure, minimum thermal fraction, slope RMS and the rescaling count. Only the mass and energy balance diagnostics differed in their rounding. This is the continuous solver at `9d38bec`, with the original compression test.

To reproduce the [129 samples](results/bow_shock_continuous_61_long.csv) directly, run from the repository root with an available thread count. The driver takes 7,808 SSPRK2 steps at Δt = 1/244.

```sh
work=$(mktemp -d)
git archive 9d38bec include benchmark/bow_shock_dg.cpp | tar -x -C "$work"
g++ -std=gnu++23 -O3 -fopenmp -march=native -ffp-contract=off -DNDEBUG \
    -I"$work/include" "$work/benchmark/bow_shock_dg.cpp" -o "$work/bow"
OMP_NUM_THREADS=1 "$work/bow" 61 32 1e-6 "$work/long61" 4
```

## Acoustic compression on 61³

The [merged solver](../include/euler_state.hpp) at `49ff4bd` requires the normal velocity drop to exceed 6% of the larger sound speed. This applies to [transverse neighbor pairs](../include/transverse_shocks.hpp) and to both the partial and full normal flux corrections. The earlier continuous solver (`9d38bec`) accepted any positive drop. Both use the same linear pressure transition from 1.98 to 2.02 and a separate transverse pressure ratio test of Q > 2.

![Density mirror RMS in time and the radial distribution of the final squared difference](results/bow_shock_acoustic_61.png)

The acoustic criterion reduced the **largest sampled mirror error after t = 16 by a factor of 39.6** and the final error by 27.9%. It gave the smaller error at 63 of the 64 samples in the shaded interval. The exception was t = 31.75.

| Relative mirror RMS | Any compression | Acoustic threshold |
|---|---:|---:|
| Largest sample for 7 < t ≤ 16 | 3.95e−9 at 8.75 | 9.55e−9 at 8.5 |
| At t = 16 | 1.65e−9 | 5.11e−10 |
| Largest sample for 16 < t ≤ 32 | 1.06e−7 at 19 | 2.67e−9 at 19.5 |
| At t = 32 | 2.18e−9 | 1.57e−9 |

The acoustic criterion allowed a larger transient around t = 8.5. Over the entire run both solvers had their largest sample after initialization at t = 0.25, about 1.08e−7. The improvement is concentrated in the second half of this seeded simulation.

At t = 32 the layers bracketing the pressure midpoint contained 97.67% of the remaining squared mirror difference, up from 93.32%. Inside 1.14 R the relative RMS fell from 6.07e−10 to 1.19e−10. The standoff increased by 1.05e−6 R and the 10–90% pressure width decreased by 0.000042 cells. Both runs had a nose pressure error of −4.64% to two decimals. Recomputing the mirror error from each final density field reproduced its reported RMS. The acoustic run's sampled mass and energy balance errors stayed below 3.1e−14.

### Reproducing the acoustic run

Both 32-flow-time runs used GCC 13.3 on MrCharlie with the same seed, 7,808 SSPRK2 steps, 24 OpenMP threads and identical CPU placement. The [acoustic history](results/bow_shock_acoustic_61.csv) and the [earlier history](results/bow_shock_continuous_61_long.csv) each contain 129 samples. The four-mesh `--continuous` command below remains pinned to the earlier solver. For the acoustic run use the merged driver and headers together.

```sh
work=$(mktemp -d)
git archive 49ff4bd include benchmark/bow_shock_dg.cpp benchmark/bow_shock_sensor.hpp | tar -x -C "$work"
g++ -std=gnu++23 -O3 -fopenmp -march=native -ffp-contract=off -DNDEBUG \
    -I"$work/include" "$work/benchmark/bow_shock_dg.cpp" -o "$work/bow"
"$work/bow" --check-corners
OMP_NUM_THREADS=1 "$work/bow" 61 32 1e-6 "$work/acoustic61" 4
```

Adjust the thread count to the available allocation. On MrCharlie we used `OMP_NUM_THREADS=24`, `OMP_PROC_BIND=true`, `OMP_PLACES=cores` and `taskset -c 0-23`.

## Shock structure

![Density in angular slices near 1.12 sphere radii for the eight new runs](results/bow_shock_continuous_angles.png)

A symmetric spike can have zero mirror error. The angular roughness measure also captures the grid-aligned ridges visible with original HLLC. It uses centered second differences of density in the cone through r = 1.14 R, normalized by four times the RMS density. Each pair below gives **original / continuous** values at t = 16.

| Cells | Angular roughness | Standoff / R | Pressure width in cells | Nose pressure error |
|---|---:|---:|---:|---:|
| 25³ | 0.02044 / 0.001255 | 0.20076 / 0.20779 | 0.94 / 1.55 | −2.70% / −10.36% |
| 37³ | 0.02168 / 0.000690 | 0.20292 / 0.20459 | 0.99 / 1.47 | −1.10% / −7.57% |
| 49³ | 0.01327 / 0.000438 | 0.20254 / 0.20331 | 0.93 / 1.49 | −3.75% / −5.87% |
| 61³ | 0.00522 / 0.000291 | 0.20242 / 0.20255 | 1.28 / 1.47 | −3.69% / −4.64% |

Continuous control reduced roughness by factors of 16–31 relative to original HLLC. It retained the broader pressure rise and larger nose pressure deficit seen with the hard switch. Across the four meshes, replacing the hard switch changed standoff by at most 9.33e−6 R, width by less than 0.00014 cells and nose pressure error by less than 0.001 percentage points. Standoff and width use the 50% and 10–90% crossings of the axial pressure rise. The first axial cell is a proxy for wall pressure, compared with p₀ = 0.88198028.

## Checks

All four original HLLC runs reproduced the previous final cell means byte for byte and all 65 mirror samples exactly. Both builds passed the reflected-corner check. The uniform-flow and smooth-advection results matched the previous table byte for byte. Across the eight runs, the maximum sampled relative mass and energy balance errors including boundary fluxes were 7.91e−14 or less. The smallest cell-mean thermal fraction was 0.002765.

## Method and reproduction

The [61³ replays](bow_shock_61.md) identified pairs of reflected faces that repeatedly straddled the pressure ratio cutoff of 2. For compressive traces with pressure ratio Q = max(pL,pR)/min(pL,pR), the new [HLLC solver](../include/euler_state.hpp#L367-L388) uses

```text
w = clamp((Q − 1.98)/0.04, 0, 1)
F = (1 − w) F_normal_off + w F_normal_on
```

Both fluxes keep the same transverse flag. Normal control widens the wave bounds to cover both acoustic cones and uses a two-wave flux. All components, including the tracer, receive the same weight. The band is an empirical choice from the replays. [Simon and Mandal, Eqs. 49–50](https://arxiv.org/pdf/1803.04954#page=21) use continuous pressure weighting for selected HLLC corrections. Here we interpolate the complete flux on every face orientation from the first stage. The compression test and the separate transverse test on cell means remain Boolean.

We reran original HLLC (`0927edc`) and continuous shock control (`9d38bec`) with the [same P1 DG driver](bow_shock_dg.cpp), corrected corner limiter, Mach 20 inflow, γ = 5/3, SSPRK2 and Δt = 1/(4N). Each mesh used one density perturbation of at most 10⁻⁶ from MT19937 seed 12345. The hard-switch column and dashed curves use the [corrected-limiter archive](bow_shock_dg.md) (`b0ca724`). This comparison covers the spherical forebody through 16 flow times with that seed.

Run from the repository root with GCC, OpenMP, NumPy and Matplotlib in a fresh scratch directory.

```sh
OMP_NUM_THREADS=1 python3 benchmark/bow_shock.py --continuous /tmp/astrotiger_bow_continuous
```

The [runner](bow_shock.py) builds the two pinned fluxes and writes separate outputs for this study. Use `--only old`, `--only new` and `--only analysis` to split the work, or `--output DIR` to change the destination. The 25³, 37³ and 49³ pairs used GCC 15.2 on Sagan with 1, 1 and 2 threads per run respectively. The 61³ pair used GCC 13.3 on MrCharlie with 12 threads per run. Both members of each pair used the same flags and hardware. OpenMP reduction order can affect the last digits of the balance errors.

[Summary](results/bow_shock_continuous.csv) · [Time histories](results/bow_shock_continuous_history.csv) · [Smooth tests](results/bow_shock_continuous_checks.csv) · [Hard-switch histories](results/bow_shock_dg_history.csv) · [61³ density and angular cut](results/bow_shock_continuous.png)
