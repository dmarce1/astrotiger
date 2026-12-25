# AstroTiger methods paper

[Main LaTeX source](astrotiger.tex) · [References](references.bib) · [Figure script](figures.py) · [Numerical data](data/)

The integrated AstroTiger code used here is `ceb84b6a97bd7f8b80196c6d277a585356839fcc`. The optional Helmholtz library was built from `c5ada4f1e10ee5eae159758b404b98187027ca81`. The paper is committed separately so that the revision in its header identifies the exact code that was tested. The source package contains the manuscript, the four vector figures, the reduced measurements and the scripts used to obtain them.

## Build the manuscript

From this directory, run the following with a full TeX Live installation including latexmk, pdfLaTeX, BibTeX, newtx, Source Sans Pro and Bera Mono. The four vector figures are supplied. The manuscript has no external figure downloads or shell escape.

```sh
mkdir -p output
latexmk -pdf -halt-on-error -interaction=nonstopmode -outdir=output astrotiger.tex
```

The resulting file is `output/astrotiger.pdf`. The PDF contains links to the cited works. Edit the section files included by `astrotiger.tex` and rebuild in the same way. To regenerate the vector graphics, install NumPy and Matplotlib and run `python3 figures.py` before latexmk.

## Reproduce one point

From the AstroTiger project root after the build described below, run

```sh
./build/astrotiger --hpx:threads=1 --hpx:use-process-mask \
  --run.problem=mms --run.mode=coupled \
  --grid.order=2 --grid.cellsPerAxis=8 --output.enabled=false
```

The tested build reported `steps=6 relative_l2=0.00096458921263749427` at time 0.05. This is the second-order, eight-cell point in the coupled panel of Figure 1.

## Reproduce the calculations

The raw solver output is regenerated separately from the supplied CSV tables. Use Linux with a C++23 compiler, CMake 3.25 or later, Ninja, HPX, HDF5 with C++ support, Silo, FFTW3, pkg-config and an installed GoogleTest package. Use Python 3.10 or newer with NumPy for the analysis. The build enables the full test suite, manufactured solutions, James gravity and the optional tabulated EOS. Set `HPX_DIR` to the directory containing `HPXConfig.cmake` if HPX is installed outside `$HOME/local/hpx/Release`. Sagan used an HPX build with CUDA support, which also requires a working CUDA compiler at configuration time. All measurements here were CPU runs.

Supply two local repositories containing the pinned commits. The first argument below must be a new directory on a filesystem with room for a build. The script uses Git archives, leaving both working copies untouched. Choose the worker count and CPU affinity to fit the host allocation.

```sh
JOBS=8 bash reproduce.sh /path/to/new-run /path/to/astrotiger /path/to/helmholtz
```

The script runs CTest, static gravity, beam and exchange tests, six standard heating and cooling spheres at 80 shells, both MHD fluxes, the separate SRHD comparison and the full manufactured-solution suite. The [Alfvén probe](alfven/compare.cpp) records the separate component errors on three meshes. Its CMake project takes the extracted source directory as an argument. The main build, the SRHD project and this probe are independent. These steps can take substantial time, especially fourth-order gas–radiation coupling on 32³ cells. The measured run launched the three independent manufactured-solution modes and two one-thread SRHD fluxes concurrently. The replay script runs them sequentially. No performance comparison uses those launch times. The one-worker HPX runs use the process mask. The combined CTest run used eight workers and the GNU 15.2 Release build on Sagan.

The new directory contains `tests.xml`, `ctest.log`, the archived sources, the isolated build, a `measurements/` directory and reduced CSVs in `data/`. To repeat only the reductions, use

```sh
python3 collect.py /path/to/new-run/measurements --source /path/to/new-run/src \
  --out /path/to/new-run/data
```

Run with Python assertions enabled. The reducer checks the regression inventory, beam and gravity diagnostics, matched HLLD errors, mesh sequence, field coverage and reported refinement rates. It also recomputes the SRHD errors in the measurement directory using the exact-solution routine shipped with the pinned code. Floating-point results can vary with compiler, processor and libraries. Compare values numerically. To use new CSV tables in the plots, copy them into a separate copy of this paper directory and run `python3 figures.py` there.

## Data and provenance

| Files in `data/` | Meaning and origin |
| --- | --- |
| `regression.csv` | The 1,132 test names and results from the combined CTest report in `tests.xml`, one directory above `measurements/`. Compiler-specific type names can differ. |
| `mms.csv` | Three modes × four DG orders × three meshes at time 0.05. Each case has an aggregate row and per-field rows. Rates compare with the preceding mesh. These runs use the integrated Gauss–Lobatto transport code. |
| `beams.csv`, `exchange.csv` | Rates reported by the M₂ and M₃ beam tests, then relative defects in the two reduced-speed exchange invariants computed with decimal sums of 64 printed cell means. The radiation range is the final maximum minus minimum cell-mean radiation energy. |
| `sod.csv`, `contact.csv`, `fronts.csv` | Six fresh relativistic Sod runs, centre samples on the 128² mesh and the exact contact and shock locations. Error integrals use all cells with 128-point Gauss quadrature on each smooth subinterval. |
| `alfven.csv`, `mhd.csv` | HLLD and HLL at identical resolution. The quarter-period wave probe gives mean absolute errors in density, the ratio of mean momentum to mean density, mean momentum and mean magnetic field. The final column averages the last two errors. The production diagnostics cover Brio–Wu, the full-period wave and Orszag–Tang for both fluxes. |
| `gravity.csv` | Static Poisson residuals and whole-cube relative errors for 18 combinations of boundary, stencil and mesh. |
| `thermal.csv` | Six fresh runs at physical light speed. The last column is the reduced flux in the last cell at the end of each run. The face uses outgoing half-range integration. |

## Archived controls

The following tables are reductions of records in the pinned code archive. Replaying the reduction does not rerun these historical jobs. The paths below are relative to the AstroTiger repository. Each report contains the original launch and measurement details.

| Files in `data/` | Source and revision |
| --- | --- |
| `equal_error.csv` | `benchmark/srhd_sod/README.md`, code `f83bd51`. Use the archived errors and median of five alternating runs per solver and grid. The table gives log–log interpolations at the four breakpoints and at a target of 0.010 for each field separately. |
| `helmholtz_runs.csv`, `helmholtz_sod.csv` | `benchmark/helmholtz_comparison/README.md`, instrumented `09669ab` with EOS `c5ada4f`. The HLL control used a patch and the Sedov run used an enlarged cache after step 300. The table reports the recorded point counts and cell-mean diagnostics. |
| `ensman.csv`, `ensman_flux.csv` | `benchmark/ensman_convergence/README.md`, `81d0eba` plus the fixed-core control patch recorded in `fddd0da`. These use the `outside` and `surface` windows after volume restriction to 80 common shells. The matched-flux ratio at 640 shells uses HLL for M₁ in the denominator. |
| `hermite.csv` | `benchmark/nodal_hermite_projection.md`. Old projection at `87f6fe9`, revised transfer recorded in `2fac310`. The matched binaries differ in the transfer header. The reducer uses the fields, solve times and 132 stellar records in `benchmark/results/nodal_hermite_projection*.csv`. It prints the peak balance errors across both versions. |
| `sphere.csv`, `switch.csv` | The 305 steps after flow time 8 from `bow_shock_damping_history.csv` and `bow_shock_damping_replay.csv`. The guarded control uses `a0f73ac`. The damped source and data are recorded in `96d47d7`. The peak analysis reads the wider time windows in the archived history. |
| `bow.csv`, `bow_seeds.csv`, `bow_resolution.csv` | `benchmark/bow_shock_adaptive.md`, matched four-mesh run on MrCharlie. The guarded `a0f73ac` and fixed `09669ab` drivers used `09669ab` headers. The adaptive driver in `b95e4f4` used `87f6fe9` headers. Peaks require the per-step instrumentation described in the report. The extra 49³ seeds cover the first window only. |

The earlier switch experiment is documented in `benchmark/bow_shock_damping.md`. It compares fixed damping with the guard. The printed solver precisions bound the meaningful digits of the reduced data.
