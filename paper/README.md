# AstroTiger methods paper

[Main LaTeX source](astrotiger.tex) · [References](references.bib) · [Figure script](figures.py) · [Numerical data](data/)

The integrated AstroTiger code used here is `9376b8cc7411867f9197f0118fcc1b52a64a6a93`. The optional Helmholtz library was built from `c5ada4f1e10ee5eae159758b404b98187027ca81`. A subsequent commit adds the paper and its supporting files.

## Build the manuscript

From this directory, run the following with a full TeX Live installation including latexmk, pdfLaTeX, BibTeX, newtx, Source Sans Pro and Bera Mono. The three vector figures are supplied. The manuscript has no external figure downloads or shell escape.

```sh
mkdir -p output
latexmk -pdf -halt-on-error -interaction=nonstopmode -outdir=output astrotiger.tex
```

The resulting file is `output/astrotiger.pdf`. The PDF contains links to the cited works. Edit the section files included by `astrotiger.tex` and rebuild in the same way. To regenerate the vector graphics, install NumPy and Matplotlib and run `python3 figures.py` before latexmk.

## Reproduce one point

From the AstroTiger project root after the build described below, run

```sh
./build/astrotiger --hpx:threads=1 --hpx:bind=none \
  --run.problem=mms --run.mode=coupled \
  --grid.order=2 --grid.cellsPerAxis=8 --output.enabled=false
```

The tested build reported `steps=6 relative_l2=0.0009645892126375049` at time 0.05. This is the second-order, eight-cell point in the coupled panel of Figure 1.

## Reproduce the calculations

The raw solver output is regenerated separately from the supplied CSV tables. Use Linux with a C++23 compiler, CMake 3.25 or later, Ninja, HPX, HDF5 with C++ support, Silo, FFTW3, pkg-config and an installed GoogleTest package. Use Python 3.10 or newer with NumPy for the analysis. The build enables the full test suite, manufactured solutions, James gravity and the optional tabulated EOS. Set `HPX_DIR` to the directory containing `HPXConfig.cmake` if HPX is installed outside `$HOME/local/hpx/Release`. Sagan used an HPX build with CUDA support, which also requires a working CUDA compiler at configuration time. All measurements here were CPU runs.

Supply two local repositories containing the pinned commits. The first argument below must be a new directory on a filesystem with room for a build. The script uses Git archives, leaving both working copies untouched. Choose the worker count and CPU affinity to fit the host allocation.

```sh
JOBS=8 bash reproduce.sh /path/to/new-run /path/to/astrotiger /path/to/helmholtz
```

The script runs CTest, the gravity, beam, exchange and MHD cases, the separate SRHD comparison and the full manufactured-solution suite. These steps can take substantial time, especially fourth-order gas–radiation coupling on 32³ cells. The measured run launched the three independent manufactured-solution modes and two one-thread SRHD fluxes concurrently. The replay script runs them sequentially. No performance comparison uses those launch times.

The new directory contains `tests.xml`, `ctest.log`, the archived sources, the isolated build, a `measurements/` directory and reduced CSVs in `data/`. To repeat only the reductions, use

```sh
python3 collect.py /path/to/new-run/measurements --source /path/to/new-run/src \
  --out /path/to/new-run/data
```

The reducer also recomputes the SRHD errors in the measurement directory using the exact-solution routine shipped with the pinned code. Floating-point results can vary with compiler, processor and libraries. Compare values numerically. To use new CSV tables in the plots, copy them into a separate copy of this paper directory and run `python3 figures.py` there.

## Data and provenance

| Files in `data/` | Meaning and origin |
| --- | --- |
| `regression.csv` | The 1,088 test names and results from the combined CTest report in `tests.xml`, one directory above `measurements/`. Compiler-specific type names can differ. |
| `mms.csv` | Three modes × four DG orders × three meshes at time 0.05. Each case has an aggregate row and per-field rows. Rates compare with the preceding mesh. These runs use the integrated Gauss–Lobatto transport code. |
| `beams.csv`, `exchange.csv` | Rates reported by the M₂ and M₃ beam tests, then relative defects in the two reduced-speed exchange invariants computed with decimal sums of 64 printed cell means. The radiation range is the final maximum minus minimum cell-mean radiation energy. |
| `sod.csv`, `contact.csv`, `fronts.csv` | Six fresh relativistic Sod runs, centre samples on the 128² mesh and the exact contact and shock locations. Error integrals use all cells with 128-point Gauss quadrature on each smooth subinterval. |
| `alfven.csv`, `mhd.csv` | Quarter-period cell-mean errors of the out-of-plane components and final diagnostics from the three default magnetic runs. |
| `gravity.csv` | Static Poisson residuals and whole-cube relative errors for 18 combinations of boundary, stencil and mesh. |
| `hermite.csv` | Derived from the tracked `nodal_hermite_fields.csv` and `nodal_hermite_solve_sagan.csv` in `benchmark/results/`. Independent and single-solve measurements use solver revision `a642e4a`. The companion 132 stellar runs are in `nodal_hermite_independent.csv`. |
| `sphere.csv`, `switch.csv` | The 305 steps after flow time 8 from `bow_shock_damping_history.csv` and `bow_shock_damping_replay.csv`. The guarded control uses `a0f73ac`. The damped source and data are recorded in `96d47d7`. The peak analysis reads the wider time windows in the archived history. |

The last two rows use the existing benchmark archive. Replaying the reduction does not rerun the historical jobs. See `benchmark/nodal_hermite_independent.md` and `benchmark/bow_shock_damping.md` in the AstroTiger source for those procedures. The printed solver precisions bound the meaningful digits of the reduced data.
