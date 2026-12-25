# Comparing M1, M2 and M3 radiation

The [comparison atlas](radiation_comparison.pdf) overlays the three closures on the same spatial coordinates at the same final time. It covers the ten [OctoTiger benchmarks](../radiation_campaign.md) and two additional problems shared by M1, M2 and M3. Each run uses the full physical light speed. Times are in seconds for the thermal spheres, shocks and blast, and in code units otherwise.

## Ensman boundary correction

The [original and vacuum profiles](ensman_boundary.pdf) compare both thermal spheres at full light speed. The original outer face copied the complete angular state if the net flux was outward. For M3 cooling at 980,000 s, this gave H/E = 0.00939 and P/E = 0.33745 at the edge, where H = F/c. A vacuum face with nonnegative intensity must have P ≤ H, since μ² ≤ μ for all outgoing directions. Copying the state retained inward radiation despite the small positive net flux. The exterior optical depth is only 5.95 × 10⁻⁸.

Changing only the outer radiation flux to the outgoing hemisphere increased the outermost M3 flux factor to 0.751. The temperature at r = 1.953125 × 10¹⁴ cm changed from 3,743 to 1,893 K. At that radius the new M1 and M2 values are 2,142 and 1,965 K. These are radiation temperatures. The closures and the thermal exchange were unchanged.

| M3 cooling at 980,000 s | Original outermost temperature (K) | Vacuum outermost temperature (K) |
| --- | ---: | ---: |
| 40 shells | 1,018 | 1,018 |
| 80 shells | 2,682 | 967 |
| 80 shells, half time step | 2,671 | 963 |
| 120 shells | 4,206 | 962 |

These runs use a Courant number of 0.25 except for the diagnostic at 0.125. Both the first shell and the last shell center change with resolution. The table checks boundary sensitivity, not convergence at a fixed physical point. Even on the corrected mesh the last interior cells are optically thick (χΔr ≈ 37 on the 80-shell grid), so a remaining difference near the surface can include discretization error.

## Reading the plots

- The first page gives one observable per problem. Each detailed page compares the full profiles above and signed differences from M1 below. For the two streaming problems the lower row instead shows errors against the exact translated cell averages. The values below each panel report the maximum absolute M3–M2 separation in the units of the upper plot.
- All curves join cell averages without smoothing. Marker spacing is for identification. A gray line denotes the stated reference. The Gaussian telegraph solution is the P1 comparison and is not exact for the higher closures. The equilibrium sphere uses the initial diffusion-limit profile.
- The 3D Gaussian plot averages the four lines parallel to x with y and z equal to ±1/32. Its integrated diagnostics use all 32³ cells. The streaming outputs store one row for each distinct plane. The oblique wave uses the phase index divided by 64.
- Temperatures labeled kK are in thousands of kelvin. The Ensman sphere edge is at 2 × 10¹⁴ cm. Luminosities are 4πr²F at the shell centers. The conservation check uses the numerical flux at the outer face. The shock profiles use 32 planar cells and a reflecting left wall.
- Different transport fluxes contribute to the separation of the curves. For example, the streaming problems use HLL for M1 and Lax–Friedrichs for M2 and M3. A smaller pairwise difference does not establish greater accuracy.
- The 1D pulse uses DG order 3. The moving-material comparison uses order 1 for all models. The supplement restores the default orders 1, 3 and 3, reusing the M1 profile. The remaining comparisons are first-order finite volume.

[Run diagnostics](diagnostics.csv) include the application checks, grid settings and step counts. [Pairwise differences](pairwise.csv) use equal weight per plotted sample, restricted to the displayed region for zooms. RMS is the square root of the mean squared difference. The coordinate is in the units on each plot.

## Reproduce

The six thermal sphere profiles were regenerated at `10df9e4` on Sagan. Their original cooling profiles were reproduced exactly on the parent `87f6fe9`. The other profiles are retained from `09669ab` (solver sources identical to `9376b8c`). Both Release builds used GCC 15.2, native CPU optimizations and 64 polar nodes for M2 and M3. The plotting dependencies are Python 3, NumPy and Matplotlib. Lato is optional.

From this comparison directory, point `ASTROTIGER` to the absolute path of the Release executable. A fresh output directory keeps the checked-in figures unchanged.

```bash
export ASTROTIGER=/absolute/path/to/build/astrotiger
export ASTROTIGER_RESULTS="$(mktemp -d)"
export ASTROTIGER_REVISION=10df9e4
bash tools/run.sh
python3 tools/plot.py
```

To reproduce the mixed-revision atlas, first run all cases with the original executable from `09669ab`. Then point `ASTROTIGER` at the `10df9e4` build, use the same results directory, and run `bash tools/run.sh ensman_{heating,cooling}_m{1,2,3}` before plotting. Adjust the revision label when testing another build. The driver runs one HPX worker per invocation and honors the process CPU mask. For parallel runs, give each invocation a disjoint list of suffixed case names and a distinct CPU. Wait for all jobs before plotting. Each run writes a CSV in `profiles/` and its console diagnostics in `logs/`. The supplementary runs go in `defaults/`. The plotter validates the profiles and writes the vector PDF, summary and per-problem PNGs, and two CSV tables. With the supplied raw profiles, only the plotting command is needed after pointing `ASTROTIGER_RESULTS` to their parent directory.
