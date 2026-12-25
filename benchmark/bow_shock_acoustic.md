# Acoustic compression in the Mach 20 bow shock

The [subsequent four-mesh comparison](bow_shock_transverse.md) lowers the transverse pressure ratio from 2 to √2 while keeping the acoustic compression test fixed.

The acoustic threshold reduced the final mirror error on 37³, 49³ and 61³. The largest reduction was on **49³**, where the error fell by a factor of 43.5. On 25³ the error increased by 11%. All four meshes finished with a smaller error than original HLLC.

![Relative density mirror RMS from t = 0 to 16 on all four meshes](results/bow_shock_acoustic_mirror.png)

## Symmetry

We reran original HLLC (`0927edc`) and the [merged solver](../include/euler_state.hpp#L366-L389) (`49ff4bd`) on each mesh. The dashed curves use the [previous continuous run](bow_shock_continuous.md) (`9d38bec`). Both controlled solvers blend the full normal flux across pressure ratios 1.98–2.02. The earlier solver accepts any positive normal velocity drop. The [acoustic test](../include/transverse_shocks.hpp#L15-L23) requires a drop greater than 6% of the larger local sound speed for the normal face states and for the transverse pairs of cell means.

The table gives relative density mirror RMS at t = 16. It measures differences from the two transverse reflections in the central 15° cone out to r = 1.35 R.

| Cells | Original HLLC | Any compression | Acoustic threshold |
|---|---:|---:|---:|
| 25³ | 7.24e−9 | 5.30e−10 | 5.88e−10 |
| 37³ | 1.31e−8 | 4.58e−9 | 1.36e−10 |
| 49³ | 2.74e−8 | 1.58e−11 | 3.62e−13 |
| 61³ | 2.07e−4 | 1.65e−9 | 5.11e−10 |

## How the error evolved

The largest post-initialization sample for both controlled solvers occurred at t = 0.25 on all four meshes. To isolate later growth, the next table uses the largest sample for **7 < t ≤ 16**, the same interval as the [61³ study](bow_shock_continuous.md). Samples are spaced by 0.25 flow times.

| Cells | Any compression | Acoustic threshold |
|---|---:|---:|
| 25³ | 7.55e−10 at 10.75 | 8.58e−10 at 12.25 |
| 37³ | 1.14e−8 at 13.5 | 7.23e−10 at 13.5 |
| 49³ | 2.62e−10 at 7.25 | 2.04e−10 at 7.25 |
| 61³ | 3.95e−9 at 8.75 | 9.55e−9 at 8.5 |

On 37³ the acoustic criterion reduced this peak by a factor of 15.8. On 49³ the reduction was 22%, much smaller than the change in the final sample. On 61³ the transient grew by a factor of 2.42 even though the final error fell by a factor of 3.23. In the [longer 61³ run](results/bow_shock_acoustic_61.png) the largest error for 16 < t ≤ 32 fell by a factor of 39.6.

## Shock structure

![Cell-mean density on angular slices near r = 1.12 R](results/bow_shock_acoustic_angles.png)

The mirror diagnostic misses symmetric stripes. Angular roughness measures centered second differences through r = 1.14 R, normalized by four times the RMS density. The standoff and width use the 50% and 10–90% axial pressure crossings. The nose pressure uses the first axial cell as a proxy for the wall value, compared with p₀ = 0.88198028. Each pair gives **original HLLC / acoustic threshold** at t = 16.

| Cells | Angular roughness | Standoff / R | Width in cells | Nose pressure error |
|---|---:|---:|---:|---:|
| 25³ | 0.02044 / 0.001257 | 0.20076 / 0.20779 | 0.94 / 1.55 | −2.70% / −10.37% |
| 37³ | 0.02168 / 0.000690 | 0.20292 / 0.20459 | 0.99 / 1.47 | −1.10% / −7.57% |
| 49³ | 0.01327 / 0.000438 | 0.20254 / 0.20331 | 0.93 / 1.49 | −3.75% / −5.87% |
| 61³ | 0.00522 / 0.000291 | 0.20242 / 0.20256 | 1.28 / 1.47 | −3.69% / −4.64% |

Compared with original HLLC, the acoustic solver reduced angular roughness by factors of 16–31. It retained the broader pressure rise and larger nose pressure deficit of the other shock-controlled runs. Adding the acoustic criterion to the continuous solver changed standoff by less than 1.1e−6 R, width by less than 0.00018 cells and nose pressure error by less than 0.009 percentage points on every mesh.

Both builds passed the reflected-corner, uniform-flow and smooth-advection checks. Recomputing the final mirror RMS from the saved cell means reproduced the history on each mesh. Across the eight runs the minimum thermal fraction was 0.002765, and the sampled relative balance errors including boundary fluxes stayed below 8e−14 for mass and 6.4e−14 for energy.

## Setup and reproduction

The [3D forebody driver](bow_shock_dg.cpp) uses the same body-fitted mesh, P1 DG, corrected corner limiter, SSPRK2, γ = 5/3 and Δt = 1/(4N) as the [earlier comparison](bow_shock_dg.md). We seeded the density with a perturbation of at most 10⁻⁶ from MT19937 seed 12345. These results cover one perturbation on each mesh.

The 25³ and 37³ pairs used one thread per run on Sagan with GCC 15.2. The 49³ and 61³ pairs used 12 threads per run on MrCharlie with GCC 13.3. Each pair used the same compiler, machine, flags and input parameters. The original HLLC fields matched the previous study byte for byte on all four meshes. Repeating the acoustic 49³ case on Sagan with two threads reproduced the MrCharlie final cell means byte for byte and all 65 mirror samples exactly. The 61³ run reproduced the first 65 mirror samples of the [32-flow-time run](results/bow_shock_acoustic_61.csv).

Run the [benchmark](bow_shock.py) from the repository root in a fresh scratch directory with GCC, OpenMP, NumPy and Matplotlib.

```sh
OMP_NUM_THREADS=1 python3 benchmark/bow_shock.py --acoustic /tmp/astrotiger_bow_acoustic
```

Adjust the thread count to your allocation. The runner supports `--only old`, `--only new` and `--only analysis` for separate runs. Use `--output DIR` to select a different destination. The earlier `--continuous` and `--dg` options still reproduce their respective comparisons.

[Summary](results/bow_shock_acoustic.csv) · [Histories](results/bow_shock_acoustic_history.csv) · [Smooth-flow checks](results/bow_shock_acoustic_checks.csv) · [61³ density and angular cut](results/bow_shock_acoustic.png) · [Previous continuous histories](results/bow_shock_continuous_history.csv)
