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
- **Late growth.** The continuous 61³ error rose from 3.81e−11 at t = 15 to 1.65e−9 at t = 16. The two radial layers bracketing the shock midpoint accounted for only 0.38% of the final squared mirror difference, down from 99.56% with the hard switch. The first two layers next to the wall accounted for 49.0%. This run establishes the improvement through t = 16 only.
- **Other meshes.** The final mirror error decreased by a factor of 142 on 49³ and by 30% on 37³. It increased by 7.5% on 25³, a difference of 3.72e−11. On all three meshes both controlled runs had their largest post-initialization sample at t = 0.25.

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
