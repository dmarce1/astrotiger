# Comparing M1, M2 and M3 radiation

The [comparison atlas](radiation_comparison.pdf) overlays the three closures on the same spatial coordinates at the same final time. It covers the ten [OctoTiger benchmarks](../radiation_campaign.md) and two additional problems shared by M1, M2 and M3. Each run uses the full physical light speed. Times are in seconds for the thermal spheres, shocks and blast, and in code units otherwise.

## Reading the plots

- The first page gives one observable per problem. Each detailed page compares the full profiles above and signed differences from M1 below. For the two streaming problems the lower row instead shows errors against the exact translated cell averages. The values below each panel report the maximum absolute M3–M2 separation in the units of the upper plot.
- All curves join cell averages without smoothing. Marker spacing is for identification. A gray line denotes the stated reference. The Gaussian telegraph solution is the P1 comparison and is not exact for the higher closures. The equilibrium sphere uses the initial diffusion-limit profile.
- The 3D Gaussian plot averages the four lines parallel to x with y and z equal to ±1/32. Its integrated diagnostics use all 32³ cells. The streaming outputs store one row for each distinct plane. The oblique wave uses the phase index divided by 64.
- Temperatures labeled kK are in thousands of kelvin. The Ensman sphere edge is at 2 × 10¹⁴ cm. Luminosities are 4πr²F at the shell centers. The conservation check uses the numerical flux at the outer face. The shock profiles use 32 planar cells and a reflecting left wall.
- Different transport fluxes contribute to the separation of the curves. For example, the streaming problems use HLL for M1 and Lax–Friedrichs for M2 and M3. A smaller pairwise difference does not establish greater accuracy.
- The 1D pulse uses DG order 3. The moving-material comparison uses order 1 for all models. The supplement restores the default orders 1, 3 and 3, reusing the M1 profile. The remaining comparisons are first-order finite volume.

[Run diagnostics](diagnostics.csv) include the application checks, grid settings and step counts. [Pairwise differences](pairwise.csv) use equal weight per plotted sample, restricted to the displayed region for zooms. RMS is the square root of the mean squared difference. The coordinate is in the units on each plot.

## Reproduce

The measured solver is AstroTiger `09669ab3ddf717579de4bd16a8667241a2666edd` on Sagan. Its source, headers and CMake configuration match the Release build from `9376b8c` used here. That build used GCC 15.2, native CPU optimizations and 64 polar nodes for M2 and M3. The plotting dependencies are Python 3, NumPy and Matplotlib. Lato is optional.

From this comparison directory, point `ASTROTIGER` to the absolute path of the Release executable. A fresh output directory keeps the checked-in figures unchanged.

```bash
export ASTROTIGER=/absolute/path/to/build/astrotiger
export ASTROTIGER_RESULTS="$(mktemp -d)"
export ASTROTIGER_REVISION=09669ab
bash tools/run.sh
python3 tools/plot.py
```

Run on the solver revision above for a direct reproduction. Adjust the revision label when testing another build. The driver runs one HPX worker per invocation and honors the process CPU mask. For parallel runs, give each invocation a disjoint list of suffixed case names and a distinct CPU. Wait for all jobs before plotting. Each run writes a CSV in `profiles/` and its console diagnostics in `logs/`. The supplementary runs go in `defaults/`. The plotter validates the profiles and writes the vector PDF, summary and per-problem PNGs, and two CSV tables. With the supplied raw profiles, only the plotting command is needed after pointing `ASTROTIGER_RESULTS` to their parent directory.
