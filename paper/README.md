# OctoII: High-Order Adaptive Multiphysics Methods for Computational Astrophysics

[Main LaTeX source](octoII.tex) · [References](references.bib) · [Citation audit](citation_audit.md) · [Equation audit](equation_audit.md) · [Figure script](figures.py) · [Numerical data](data/)

[Color PDF](octoII.pdf) · [Black-and-white PDF](octoII-bw.pdf) · [Download the source and measurement archive](octoII-source.zip) · [Table 1 inventory](https://github.com/dmarce1/octoII/tree/0da474cdad02c8d17c079957913c5d63d8edc57e) · [Original solver release](https://github.com/dmarce1/octoII/tree/7a9bb30a237b0d17876b6000d5da96e2b5aef1a6)

This draft uses the [AAS manuscript format](https://journals.aas.org/manuscript-preparation/) for *The Astrophysical Journal*. First Author, Second Author, their affiliations, and the non-deliverable email addresses are placeholders. Before submission, replace the author records, running head, and PDF metadata in `octoII.tex`. Review the acknowledgments, software credits, and data availability statement with all authors.

[Table 1](guide.tex) groups solver choices by physical system. It distinguishes flux-limited diffusion (FLD) from the gray implicit Monte Carlo and ordinary diffusion solver (MCFLD). The [implementation index](methods.csv) has 823 entries. It starts with 80 chart entries linked to the paper sections and corresponding sources at `7a9bb30`. The [new material in Section 16](extensions.tex) and the additional index entries cover developments through 4bce3ccb. [Section 17](adaptive.tex) extends the review through 15415489, including the mesh and equilibrium comparisons. [Section 17.7](inventory.tex) documents the additional choices in Table 1 at 51f470a6, including three-dimensional P³M gravity, grain heating, and distributed nodal evolution. [Sections 17.8–17.10](transport_update.tex) discuss the methods at 96430f4c and subsequent numerical range checks, including the replacement of linear RK interpolation, adaptive radiation transport, temperature-dependent grains, MESA profiles and CPU and CUDA gravity. Section 17.11 follows the [stellar taper](https://github.com/dmarce1/octoII/blob/a1507b42d23ca6fb26c1aa266f268ec4b3b94e9e/README.md#L4154-L4178) and the [fine-step diagnostics](https://github.com/dmarce1/octoII/blob/a1507b42d23ca6fb26c1aa266f268ec4b3b94e9e/benchmark/amr_mhd_nested/substeps.md#L119-L169) through a1507b42. [Sections 17.12–17.15](tree_phase.tex) extend the inventory through c14c72c9 with TreePM, sublimation and condensation on overlapping grids, formyl isomers, parallel solvers, restart checks and comparisons of gravity and common-horizon searches. [Section 17.8](transport_update.tex) now gives the full coarse-step RK flux moments. [Section 17.16](tree_phase.tex) covers scaled periodic gravity, GPU smoothing, HPX scheduling and device placement, the in-tree block floating-point experiment and DG3 MHD restart through 2d13dcc9. [Sections 17.17–17.22](recent_methods.tex) extend the survey through 96873bd2 with patch timesteps, resistive MHD, star formation, grain nucleation, stellar rotation, radiation interfaces and weighted multigrid. [Sections 17.23–17.25](stellar_sources.tex) describe thermal white dwarfs, reactive gas with self-gravity, uniformly rotating relativistic stars and magnetic conversion of photons into pairs through bab497eb. The [earlier sections](recent_methods.tex) now include transverse shock detection, distributed star formation, methylene chemistry and the revised HPX exchange methods. [Section 17.22](recent_methods.tex) follows the CPU cloud density, periodic light-cone crossings and local FFTW plan handling through 73013dab. [Sections 17.26–17.29](coupled_sources.tex) cover the distributed benchmark tests, ignition controls, Type Ia tracer and radiation diagnostics, separate kinetic leptons and comoving thermal pairs through 66953d21. Table 20 gives selected hot-slab propagation tests from [the detonation study](https://github.com/dmarce1/octoII/blob/66953d2139ce18e1c6f90f1b9fbb513cbce9ee2f/DETONATION.md#L215-L252). [Sections 17.30–17.32](compact_updates.tex) compare composite Poisson fluxes, high-order distributed tests, relativistic refinement, cold fuel and binary conservation. [Section 18](magnetospheres.tex) separates force-free fields, charge transport and kinetic emission. The inventory includes dense fuel replay through 656b9bd0. Table 21 shows why conservation of total helium alone cannot establish convergence of a thin layer. The source URL in each row pins its revision. The inventory at `f98d04cc` includes [gap feedback, source integration, binary initial data, front tests, tracers and ejecta](source_clocks.tex). The dipole data are startup checks. The layered binary tests stop at equilibrium on the finer grid. The front, tracer, and box growth tests are independent controls. The same review covered the [debug reduced-flux assertion](https://github.com/dmarce1/octoII/blob/f98d04cc7e05d8691433ee349858400b1ea6643a/include/radiation_state.hpp#L423-L437) and [build flag checks](https://github.com/dmarce1/octoII/blob/f98d04cc7e05d8691433ee349858400b1ea6643a/tests/check_cmake_coverage.py#L15-L59), which do not add solvers. [Sections 21.1–21.5](solver_checks.tex) cover changes through fdf9a562, including reactive species storage, radiation and grain updates, restart arithmetic, pressure-front measurements, a one-way current and heating test, and the initialization and stability limits of rotating magnetized stars. Table 23 compares three reaction histories at a common age. [Sections 21.6–21.10](sources_and_signals.tex) extend the review through 338f224c with expanding gas and dark matter, stellar mass return and UV heating, pulsar sky maps, and updates to tracer sampling, packet restart tests and FLD startup. Table 24 measures local wave propagation under prescribed pair screening. These waves do not supply the sky maps. [Sections 21.11–21.15](reactive_controls.tex) extend the survey through f7cbeb04 with stellar hydrogen ionization and pressure, distributed white dwarf evolution, tests of front propagation, spectral bins and adaptive BSk24 encounters. Table 25 reports a historical restart experiment on one GPU shared between localities. The text distinguishes the archived controls from forecasts and synthetic tests. [Sections 21.16–21.19](surface_exchange.tex) cover the moving gray diffusion module, stellar traction, local discharges and ejecta export through 9fa7660e. [Sections 21.20–21.27](mapped_and_stellar.tex) cover mapped components, magnetic self-gravity, adaptive relativistic stars, surface reactions and fuel budgets. Section 21.16 includes the moving gray driver and portable restart through a0fb96be. Section 21.27 adds the orbital limiter at 0807ee59. [Sections 21.28–21.32](grouped_and_restarts.tex) cover moving multigroup diffusion, synchronized magnetic gravity checkpoints, spacetime gradients during coarsening, the onset of tracer burning and diagnostic comparisons at 1ee3000a. [Section 21.33](grouped_and_restarts.tex) describes signed orbital phase, radial sampling of the helium layer and versioned checkpoint controls at 80d89634. The regression cases use synthetic histories and profiles. [Sections 21.34–21.38](precision_checks.tex) cover isolated gravity, expanding meshes, moving FLD on GPUs, cut-cell packet positions, ejecta and decay diagnostics, and validation within a sweep through ad87ed0e. [Section 21.39](precision_checks.tex#L188) describes the [orbital budget diagnostic](https://github.com/dmarce1/octoII/blob/0da474cdad02c8d17c079957913c5d63d8edc57e/tools/supernova/orbital_budget.py) at 0da474cd. Its [synthetic tests](https://github.com/dmarce1/octoII/blob/0da474cdad02c8d17c079957913c5d63d8edc57e/tests/check_orbital_budget.py#L56-L225) check mesh coverage, tracer locations, angular momentum and signed mixing estimates. The archived binary comparisons retain their original revisions. Table 26 compares the gap voltage and pair yield at fixed rotation. Section 21.10 explains how to interpret profiling rows with no completed calls. Measurements retain the revisions on which they were obtained, including the 1,491-test baseline at `05f78fb`.

The [finite-volume WENO reconstruction](weno.tex), [magnetic fluxes and constrained transport](fluids.tex), [dust and drag heating](matter.tex) and [particle–mesh dark matter](particles.tex) illustrate how OctoII couples different representations. The [analytical checks](examples.tex) compare a reconstructed discontinuity, force attenuation and slip decay. Run `python3 figures.py transfers` to reproduce that figure using NumPy and Matplotlib.

The [equation audit](equation_audit.md) links all 225 numbered equations to the operators, analytical targets, and diagnostics used in the paper. Run `python3 check_equations.py` from this directory to check the equation inventory and selected algebraic identities independently of the solver.

The source ZIP includes the manuscript, both audits, fifteen vector figures, numerical inputs and reduction scripts. Both PDFs are supplied separately.

## Black-and-white edition

Run `bash print_edition.sh` in the extracted `paper/` directory with Python 3, NumPy, Matplotlib, pdfLaTeX and BibTeX. The archive supplies the AAS class, bibliography style and numerical inputs. The script rebuilds all 15 vector figures in a temporary directory and writes `octoII-bw.pdf`. It keeps links active in black. The limiter curves use solid and dashed lines, and opposite hatch directions distinguish the CUDA percentile bands. The color PDF and figure files stay unchanged.

## Reproduce the isolated fields and kernel comparisons

Run `python3 -B precision_tables.py | diff -u precision_rows.tex -` in this directory to verify Tables 27 and 28. The checks include the smooth degree 16 controls, the mass residual of the oblate spheroid, the order of the paired runs and the spectral batches that were too short to combine with the main sample.

- [Gravity records](studies/precision/gravity.csv) retain the measurement columns used for the table and its mesh checks. The original 40-row CLI measurements on MrCharlie have SHA256 `310bb4477adb019a44f4e031b7c36f1a882693895119df980c74cfb3a7a98f9b`. The executable `dec105c0` used [e295c710](https://github.com/dmarce1/octoII/tree/e295c7101b05628e6b80fcdbcd5f0ffe4cebb56e) with the [smooth profile changes](https://github.com/dmarce1/octoII/commit/af6f4f339b148262d602565430b8dabd9af41c33). See the [driver and width sequence](https://github.com/dmarce1/octoII/blob/ad87ed0e2bd7dd2dec92eee80f68016a386d1824/benchmark/literature_gravity.md#smooth-companions-for-g1-and-g2). Only the 16 degree 8 cases at base widths 16 and 32 were repeated with the integrated driver. The full sequence belongs to the original executable.
- [CPU pairs](studies/precision/sweeps.csv) reproduce the [timing log](https://github.com/dmarce1/octoII/blob/ad87ed0e2bd7dd2dec92eee80f68016a386d1824/benchmark/fpe_loops/sweep_pairs.tsv) with commas in place of tabs. The [experiment](https://github.com/dmarce1/octoII/blob/ad87ed0e2bd7dd2dec92eee80f68016a386d1824/benchmark/fpe_loops/README.md) compares `eec3e0ea` with the [sweep changes on e295c710](https://github.com/dmarce1/octoII/commit/21cafe318e0dacf45dc230cfdf01ee6bd2bccfc1). The table uses 96 pairs. The last four pairs use 512 spectral evaluations and are reduced separately.
- The [live 2LPT regression](https://github.com/dmarce1/octoII/blob/ad87ed0e2bd7dd2dec92eee80f68016a386d1824/tests/check_amr_live_lpt.py) distinguishes the migration test without chemistry and the early Abel restart. The full modern Abel case encounters a temperature below 1 K on cycle 4. The successful early test terminates at 2.1968 in simulation units.

## Reproduce the four-node gravity comparison

Run `python3 slabs.py | diff -u slabs.tex -` in this directory to check Table 19. [calls.csv](studies/slabs/calls.csv) contains the 20 original rows of [the measured sample file](https://github.com/dmarce1/octoII/blob/2b77eaf66dc9aa86e7efac5eb0d5d31b648eb0d8/benchmark/gravity_compare/qb_mg_fmg/samples.csv) selected by n = 256, sites = 64, workers = 4 and method other than warmup. Keep both passes. No call from the earlier halo and residual screening experiments enters this table.

[Job 1301345 on Queen Bee 4](https://github.com/dmarce1/octoII/blob/2b77eaf66dc9aa86e7efac5eb0d5d31b648eb0d8/benchmark/gravity_compare/qb_mg_fmg/README.md) used the 34b385fb Poisson files for the control and the study changes for the comparison. Both used tree reductions, spaced owners, coarse cutoff 16 and paired halos. The periodic case reduced smoothing on the finest grid, the isolated case on all nonbottom grids. The script checks the median of each set of three warm calls, residuals, field digests, packet counts, bytes, cycle counts and force-error comparisons. A smaller time at fixed resolution does not imply a smaller time at equal error.

The [nodal contact rates](https://github.com/dmarce1/octoII/blob/2d13dcc9a3e0c5c7a113e3cdf4d95e6142b56ec5/benchmark/nodal_amr_order.md) use the full-CFL MrCharlie study. The fine-spacing control at 81717206 supplies the older step count. The 64e95ba1 Sagan study used earlier code. The paper does not combine their errors into one convergence sequence. Radiation case counts compare the common manifests at 15415489 and 96430f4c. They count assignments, not test launches.

## Reproduce the adaptive mesh and stellar equilibrium comparisons

The following commands regenerate Table 18 and Figure 15. The table script also checks the endpoint orders, force solve times, radiation step ratios and matched A100 measurements in Section 17.

    python3 adaptive.py | diff -u detector.tex -
    python3 figures.py stellar_balance

The [input tables](studies/adaptive/) preserve the original test conditions. The links identify the source of each table.

| Input | Origin and scope |
| --- | --- |
| detector.csv | [Limiter study](https://github.com/dmarce1/octoII/blob/e970b3c2/benchmark/dg_limiters/mrcharlie.csv). Six pairs per case at a final time of 0.035, with a single pinned worker on a shared MrCharlie host. The speed ratio is the median of the paired ratios. |
| balanced.csv | [Magnetized BSk24 star](https://github.com/dmarce1/octoII/blob/15415489/README.md#L3962-L4018). Six rows transcribed from the numerical and analytic curl studies. The latter used 01d890aa. The signed central density changes are in parts per million. The orders 2.86 and 0.82 use the rounded endpoints. The time history estimates in the text come from the study. Table 17 describes the earlier calculation. |
| trees.csv | [Multigrid reductions](https://github.com/dmarce1/octoII/blob/71dcc36b/benchmark/gravity_compare/qb_multigrid/trees.csv). Job 1299349 used fae2fb65 with the study changes and hpxfft b65d666e. The script reads all 324 rows and compares 30 four-node configurations. |
| pressure.csv | [Diffusion step comparison](https://github.com/dmarce1/octoII/blob/68bcb286/benchmark/amr_radiation_moments/diffusion_steps.csv). Each of three meshes has 16 pairs of serial measurements on MrCharlie. |
| ampere.csv | [Device comparison](https://github.com/dmarce1/octoII/blob/b7ee7676/benchmark/cuda_hydro/ader_ampere.csv). The matched SM80 comparison uses fae2fb65 and its modified build. Four pairs at each of nine workloads are reported separately from the full sweeps. |

## Reproduce the interface and compact-object comparisons

From this directory, run the checks and regenerate Figure 14 and Table 17.

    python3 interfaces.py | diff -u stellar_drift.tex -
    python3 figures.py gravity_cost

The [records](studies/interfaces/) retain the original studies. The checks recompute magnetic orders, identify the fastest multigrid cutoff in each group, reduce three warm measurements per configuration, and check the pressure ranges and device comparisons. The stellar check verifies signs and ordering in the transcription. It does not independently evolve a star.

| Records | Origin |
|---|---|
| extended_samples.csv and extended_rates.csv | 002adc32, benchmark/amr_mhd_nested/diagnosis, full-period synchronization data from the 6fc9ece study. The separate stage check is in benchmark/amr_mhd_nested/substeps.md. |
| scaling.csv and cutoffs.csv | abacfae6, benchmark/gravity_compare/qb_multigrid, 7f36bea4 with the study changes, jobs 1298050 and 1298055. |
| bow_shock_shaped_standoff.csv | 2d560109, benchmark/results, settled and shaped bounds. |
| ader_pascal.csv | 0e9a07aa, benchmark/cuda_hydro, matched 1d7c55a inputs with the study fixes and the earlier 0759331 optimization. |
| stellar_drift.csv | Transcription of signed changes and step counts in the [9c3c0e6f stellar study](https://github.com/dmarce1/octoII/blob/9c3c0e6f/README.md#L3706-L3721). |

## Reproduce the December 27 update

In the paper directory, run the following with Python 3.10 or later. It needs only the standard library and the included records. The TeX file contains the four tables' numerical rows and cross-checks in comments.

    python3 update_tables.py > /tmp/octoII-tables.tex
    diff -u update_tables.tex /tmp/octoII-tables.tex

The [study records](studies/update/) preserve each experiment separately. The revision labels below identify the record or the source version as indicated. The new measurements do not supersede the older controls.

| Inputs | Scope and provenance |
| --- | --- |
| sedov, sedov_runs | Fourth-level extension 6c7a893, solver bf5a487. Original Sagan pairs and the new MrCharlie pair each use 200 radii. |
| radiation_dg, radiation_fv | Match problem, width, time, metric and reference for all 42 pairs from 70a93e7. DG uses 39a6096 on ebdbb6d, integrated as 1f12c5b. Queen Bee CPU, GCC 13.2. Larger unpaired extensions are excluded. |
| dg_burn*, dg_reacting*, shear_reference.py | Sagan default and tight runs plus the independent reference change recorded at 07add3b. The original reducer from tests/mms separates the mean from the spatial variance. |
| wave, bow_shock_settled_standoff | MrCharlie one-period nested constrained transport at 6fc9ece on a shared host, and the separate fixed-grid Mach-20 experiment 9b544f2 with 1b83836 headers. |
| amr_hydro_overlap, amr_radiation_overlap | MrCharlie HPX controls recorded at ccee24c and f562279. Use problem time for RK. For warmed radiation use the slowest locality in each uninstrumented repeat. |
| fft | One-node MrCharlie comparison fb9ed88 using 1286a4b plus hpxfft f562349fa230. The first three main8 cases compare periodic, padded isolated and an experimental channel exchange. |
| dg, dg_targets | CPU17, MrCharlie, six-pass repeats from c8eb05c. Retained kernels are the previous column, trial kernels the revised column. Do not pool tensor screening with the 200 matched cases. |
| ader_entropy | Paired four-step timings in 0759331. Frozen 1d7c55a plus endpoint changes and a control switch in one executable per host. Full physical CPUs and P400 or A100, three or five rounds per case. Transfer counts exclude device-local traffic. |

To rebuild the ZIP from its own extracted records, create a fresh directory with copies of the extracted records/measurements, records/src and records/tests.xml and the paper/data directory as siblings named measurements, src, tests.xml and data. Pass this directory as the first argument to package.py and a new destination as the second.

## Build the manuscript

Run the following in `paper/` with a full TeX Live installation, including latexmk, pdfLaTeX, and BibTeX. The source archive supplies all fifteen vector figures and the unmodified [AASTeX 7.0.2 class](https://journals.aas.org/wp-content/uploads/2026/06/aastex702.zip) and [AAS v7 bibliography style](https://journals.aas.org/wp-content/uploads/2025/07/aasjournalv7.bst), with their original license notices. A Git checkout reads the two support files from the same archive. The build requires neither network access nor shell escape.

```sh
export TMPDIR=/var/tmp
out=$(mktemp -d "$TMPDIR/octoII_paper.XXXXXXXX")
mkdir -p "$out/aas"
if [ -f octoII-source.zip ]; then
  unzip -joq octoII-source.zip paper/aastex702.cls paper/aasjournalv7.bst -d "$out/aas"
fi
TEXINPUTS="$out/aas:" BSTINPUTS="$out/aas:" \
  latexmk -pdf -halt-on-error -interaction=nonstopmode -outdir="$out" octoII.tex
printf '%s\n' "$out/octoII.pdf"
```

To regenerate the vector graphics, install NumPy and Matplotlib and run `python3 figures.py` before latexmk. To package the sources without an existing ZIP or local support files, pass `--aastex-dir` to `package.py` with the directory containing the two AAS files linked above. We use the 2025 v7 style because the v7.1 file in the class distribution appended a spurious year suffix to the single Chen et al. (2019) entry. The two He et al. (2024) articles require distinct suffixes.

## Rebuild the baseline tables from the source package

The downloadable ZIP includes a separate `records/` directory beside `paper/`. It supplies the measurements, a CTest inventory retaining five application diagnostics, and just the files the reducer reads from the pinned code archive. From the extracted `paper/` directory with Python 3 and NumPy, run

```sh
python3 collect.py ../records/measurements --source ../records/src --out ../check
diff -qr data ../check
```

With the original Python and NumPy versions these tables reproduce byte for byte. On other platforms compare the numbers with a tolerance. A Git checkout contains the reduced tables and scripts. Use the full replay below to produce the raw measurements from source.

## Measurements from later studies

The original methods snapshot is `210d90c509a79ab70214e2e0b3735021df25f671`. The measurements in [studies/](studies/) retain the revisions that produced them. A Git checkout or the source ZIP supplies these CSVs. No cluster access or solver build is needed to read them.

From `paper/`, run `python3 study_summary.py` to recompute the HPX gains and transfer savings, the paired SIMD ratios, the CUDA ratios and percentiles, the Alfvén timing medians, the Sedov profile differences and the two spherical radiation comparisons. The script uses the Python standard library. For the emitting sphere the script reports the arithmetic mean over shells. The archived errors in `catalog/notes.csv` use shell volumes, as in `src/literature_radiation.cpp`. The other eight radiation comparisons use the supplied integrated differences. Reproducing all ten from fields requires the full catalog outputs.

| Folder in `studies/` | Measurement and source |
| --- | --- |
| `sedov/` | Six 3D blasts from `bf5a487`, archived in `benchmark/sedov_rotation`. The stationary and rotating profiles use 262,144 directions at 200 radii. The convergence check for angular sampling is in that benchmark's README. |
| `hpx/` | `abb818d` on one Xeon Gold 5118 host. See `benchmark/hpx_patches.md` and `benchmark/amr_distributed.md`. The speedup plot uses 152 measured runs on one locality. Checkpoint comparisons and two-locality payload counts are separate experiments. |
| `cuda/` | Paired CPU and GPU timings at `2bd45fd`. Files `mr.csv` and `qb.csv` hold the individual rounds on MrCharlie and Queen Bee. The two systems use different CPUs. For each point, divide the median CPU time by the median GPU time. Take percentiles of individual paired ratios. The RK stage label in the original CSV denotes the spatial derivative, including transfers but excluding the RK combination, limiting and step selection. |
| `simd/` | Xeon Gold 5118, GCC 13.3, native instructions, twelve rounds. The 97 cases in `raw.csv` use a frozen `58572ac` with the AMR header from `95ba707` and the selected exchange change from `3e7f8cd`. The scalar and compiler controls use the reference driver. The stage supplement is separate. The measurements in `combined_raw.csv` compare `2385e08` before and after that exchange change. Gains are medians of paired ratios. |
| `catalog/` | Queen Bee CPUs, GCC 13.2. Files from `benchmark/literature_suite` include the 61-run manifest, inlet controls and ten gray comparisons. The six spherical profiles come from the corresponding final outputs. Run 58 cases on `909d7f1`. For the three R03 cases replace only `include/radiation_plane.hpp` and `src/radiation_plane.cpp` with their versions at `1c1f17d`. The benchmark README documents the separate inlet and underflow corrections. |
| `mhd/` | Fixed one-level Alfvén tests at `909d7f1` and the same source with the CT changes in `56f7ca6`. Three measured runs per case, one Sagan core. The archive includes all 72 elapsed times and numerical diagnostics. |
| `gravity/` | Mixed Hermite derivatives, control `c35acbe`, recorded in `3ddccc6`. See `benchmark/nodal_hermite_mixed.md` for the fit, directional waves, shifted sphere, controls and stellar settings. Both sphere positions contributed to the fit. |
| `helmholtz/` | Carbon Sedov results in `03b37d7` with five treatments per flux including smooth coupling. Keep the earlier four-treatment data in the baseline records for the original reduction. |
| `srhd/` | `benchmark/srhd_sod/solver_comparison` at `fd2d657`. Uses the same five rounds at `49e4a5e` as the mesh measurements below. Each solver matches a geometric mean of three errors before taking the adaptive-to-uniform time ratio. |

The rotating, expanding interface test is `RotatingHydro.ExpandingMixedFacesUseSelectedClock` in `tests/test_rotating_hydro.cpp` at `57a6479`. The continuum thermal exchange comparison is `Multigroup.ComptonApproachesBlackbodyEnergyTransferRate` in `tests/test_multigroup.cpp` at `0196c51`. The reported bounds are the regression tolerances. These checks postdate the earlier 1,491-test suite. The catalog predates normalization of the narrow M2 slab fit in `951b928` and the stalled cold-gas exchange correction in `210d90c`.

## Reproduce one baseline point

From the OctoII project root, set EXE to the absolute path of the historical executable from the pinned build below. Then run

```sh
"$EXE" --hpx:threads=1 --hpx:use-process-mask \
  --run.problem=mms --run.mode=coupled \
  --grid.order=2 --grid.cellsPerAxis=8 --output.enabled=false
```

The tested build reported `steps=6 relative_l2=0.0009645892126374946` at time 0.05. This is the second-order, eight-cell point in the coupled panel of the smooth convergence figure.

## Reproduce the baseline calculations

The script pins OctoII `05f78fb5b3809089d349874f463aa44da68865f5` and the optional Helmholtz library `c5ada4f1e10ee5eae159758b404b98187027ca81`. It reproduces the 1,491-test suite and the original data in `data/`. The later study files have their own provenance above.

The raw solver output is regenerated separately from the supplied CSV tables. Use Linux with a C++23 compiler, CMake 3.25 or later, Ninja, HPX, HDF5 with C++ support, Silo, FFTW3, pkg-config and an installed GoogleTest package. Use Python 3.10 or newer with NumPy for the analysis. The build enables the full test suite, manufactured solutions, James gravity and the optional tabulated EOS. Set `HPX_DIR` to the directory containing `HPXConfig.cmake` if HPX is installed outside `$HOME/local/hpx/Release`. Sagan used an HPX build with CUDA support, which also requires a working CUDA compiler at configuration time. All measurements here were CPU runs.

Supply two local repositories containing the pinned commits. The first argument below must be a new directory on a filesystem with room for a build. The script uses Git archives, leaving both working copies untouched. Choose the worker count and CPU affinity to fit the host allocation.

```sh
JOBS=6 MMS_THREADS=5 bash reproduce.sh /path/to/new-run /path/to/octoII /path/to/helmholtz
```

The script runs CTest, static gravity, beam and gray exchange tests, 12 multigroup and control profiles, six standard heating and cooling spheres at 80 shells, magnetic tests, 3D AMR, the uniform and adaptive SRHD comparisons and the manufactured-solution suite. Both MHD fluxes run with both divergence treatments. The [Alfvén probe](alfven/compare.cpp) measures individual component errors. The [contact probe](mixed_contact.cpp) links to the archived solver's AMR library. The [checkpoint checker](checkpoint_check.cpp) prints the leaf table and compares field bytes a row at a time. The [radial probe](radial.cpp) reads the density modes on 3D leaf patches. All four probes build from [one CMake project](alfven/CMakeLists.txt).

The [3D Sedov script](patches.py) uses a temporary directory for snapshots and checkpoints. It tests both RK and ADER with one and two refinements at base width 20. It repeats a stationary clustered run and a rotating octree run from cycle one, compares later checkpoints, and saves the active boxes, totals and update counts. Each patch row records its level and half-open index bounds in that level's units.

At base width 16 the same script compares a stationary grid with a quarter turn about (1,1,1) over the interval [0, 0.01] for both refinement depths. By default these four runs execute sequentially. Setting `ROTATION_CPUS` to a space-separated list of four different CPU numbers inside the allocation runs them concurrently with one worker apiece. The [adaptive wave script](adaptive.sh) uses HLLD for five pairs of synchronized and subcycled runs. Moving meshes are tested for regridding every four fine steps. The fixed meshes keep the initial tags. The two Sod builds need distinct directories because both produce programs with the same names. `reproduce.sh` sets `SOD_PATCH_AMR` independently in each.

The clean Sagan build used GCC 15.2, Release optimization with `-O3 -DNDEBUG`, native CPU instructions and six CTest workers. Independent measurements overlapped on separate CPUs. The two SRHD fluxes each used one worker. The manufactured runs started before the last standalone bow-shock benchmark was archived. The subsequent archive comparison and build confirmed identical solver inputs. The coupled study completed orders 1–3 with one worker. An execution time limit interrupted the largest case. We repeated the entire fourth order using five HPX workers. The 8³ and 16³ rows agreed byte for byte across the two runs. `MMS_THREADS` selects the manufactured solver worker count during replay and defaults to one. The timings in the paper come from separate, paired experiments.

After a complete run, create a new ZIP with `python3 package.py /path/to/new-run output/octoII-source.zip`. The destination must be a new file. The package keeps only the five CTest transcripts needed to reproduce the application examples. It shortens source paths in the beam diagnostic XML.

The new directory contains `tests.xml`, `ctest.log`, the archived sources, the isolated build, a `measurements/` directory and reduced CSVs in `data/`. To repeat only the reductions, use

```sh
python3 collect.py /path/to/new-run/measurements --source /path/to/new-run/src \
  --out /path/to/new-run/data
```

Run with Python assertions enabled. The reducer checks the regression inventory, beam and gravity diagnostics, both divergence treatments against the independent wave probe, mesh sequence, field coverage and reported refinement rates. It also recomputes the SRHD errors in the measurement directory using the exact-solution routine shipped with the pinned code. Floating-point results can vary with compiler, processor and libraries. Compare values numerically. To use new CSV tables in the plots, copy them into a separate copy of this paper directory and run `python3 figures.py` there.

## Baseline data and provenance

| Files in `data/` | Meaning and origin |
| --- | --- |
| `regression.csv` | The 1,491 test names and results from the combined CTest report in `tests.xml`, one directory above `measurements/`. Compiler-specific type names can differ. |
| `catalog.csv` | Selected numerical diagnostics from the square, free-fall cloud, binary, Ryu–Jones and opaque emitting-sphere tests in the CTest report. |
| `multigroup.csv` | `benchmark/multigroup.py` compares gray and one-band results, then compares three interacting bands with a transparent control for each angular rank. The last two columns apply only to M₁. |
| `amr.csv`, `leaves.csv`, `restart.csv` | Eight Sedov runs. Each row of the leaf table describes one active patch for a given layout and maximum level. The two integrators must give identical boxes. The restart table counts the patch table and six solution datasets. |
| `rotation.csv`, `radial.csv` | Four Sedov calculations on a 16³ base mesh with angular velocity zero or 50π(1,1,1)/√3. Two hundred radii use 32,768 and 262,144 equal-weight spherical Fibonacci samples each. Both counts remain available as controls. The published three-level figure uses the later study in `studies/sedov/`. |
| `mixed_contact.csv` | Subcycled contact at time 0.01 on two fixed levels. Volume-weighted absolute differences of analytic and numerical density means, base widths 4–32. |
| `mms.csv` | Three modes × four DG orders × three meshes at time 0.05. Each case has an aggregate row and per-field rows. Rates compare with the preceding mesh. These runs use the integrated Gauss–Lobatto transport code. |
| `beams.csv`, `exchange.csv` | Rates reported by the M₂ and M₃ beam tests, then relative defects in the two reduced-speed exchange invariants computed with decimal sums of 64 printed cell means. The radiation range is the final maximum minus minimum cell-mean radiation energy. |
| `sod.csv`, `contact.csv`, `fronts.csv` | Six fresh relativistic Sod runs, centre samples on the 128² mesh and the exact contact and shock locations. Error integrals use all cells with 128-point Gauss quadrature on each smooth subinterval. |
| `sod_amr.csv` | Six fresh patch runs, including both fluxes at base widths 32, 64 and 128 with synchronized stepping. The reducer integrates the piecewise solution on leaf intervals and checks agreement with the archived adaptive errors. |
| `adaptive_mhd.csv` | Ten full-period HLLD waves spanning two stepping modes, clustered and octree layouts, and moving and fixed refinement. The last two magnetic diagnostics give final modal divergence and normal trace jumps of the full field at face quadrature nodes. |
| `alfven.csv`, `alfven_fixed.csv`, `mhd.csv` | HLLD and HLL with CT and GLM at identical resolution. The fixed-step comparison uses HLLD and 272 steps per period. The quarter-period wave probe gives mean absolute errors in density, the ratio of mean momentum to mean density, mean momentum and mean magnetic field. The `mean_l1` column averages the last two errors. Divergence coefficients and normal jumps are separate diagnostics. The production diagnostics cover Brio–Wu, the full-period wave and Orszag–Tang for both fluxes. |
| `gravity.csv` | Static Poisson residuals and whole-cube relative errors for 18 combinations of boundary, stencil and mesh. |
| `thermal.csv` | Six fresh runs at physical light speed. The last column is the reduced flux in the last cell at the end of each run. The face uses outgoing half-range integration. |

## Archived controls

These tables use benchmark records in the pinned archive plus the wave timings and signed force diagnostics in [controls/](controls/). Replaying the reduction does not rerun these historical jobs. The paths below are relative to the OctoII repository. Each report contains the original launch and measurement details.

| Files in `data/` | Source and revision |
| --- | --- |
| `equal_error.csv`, `equal_time.csv` | `benchmark/srhd_sod/README.md`, code `f83bd51`. Use the archived errors and median of five alternating runs per solver and grid. The table gives log–log interpolations at the four breakpoints and at a target of 0.010 for each field separately. The second table inverts the comparison at equal time. |
| `patch_timings.csv`, `patch_equal_error.csv`, `patch_equal_time.csv`, `patch_ratios.csv` | `benchmark/srhd_sod/AMR.md`, solver `4633fe5`, archive `a1e3b91`. Thirty timed runs. Ratios divide HLLC by HLL and use medians. The geometric mean of three ratios is evaluated only where all three interpolations are defined. |
| `sedov_bounds.csv`, `sedov_profiles.csv` | `benchmark/helmholtz_comparison/density_bound` at `77d9286` and `39c0a15`. Two fluxes each with four carbon-blast treatments, including common limiting of density, momentum and energy. |
| `wave_cost.csv` | [Historical Alfvén records](controls/wave/README.md) at `ae79442`. Three timed pairs per fixed mesh. The reducer checks all 36 elapsed times against the reported medians and checks the cell counts. |
| `mesh_*.csv` | `benchmark/srhd_sod/mesh_comparison`, solver `49e4a5e` and archive `5eb6f72`. Five rounds on the same Sagan core for both meshes, 60 records in all. These ratios divide the adaptive result by the uniform result for a given flux. The reducer interpolates the error ratios at 30 s and the runtime ratios at an L¹ target of 0.010 and checks their geometric means. |
| `nodal_gravity_*_summary_sagan.csv` | Stellar timing summaries in `4b9e3aa`. The aggregate row gives the median of six paired ratios over ten cases. |
| `nodal_hermite_spectrum*.csv` | `benchmark/nodal_hermite_spectrum.md` at `c6b7a71`. The corrected first derivative row, compared with `efee1f5`. The force plot uses the centred and displaced 32³ sphere results. |
| `bow_shock_directional*.csv` | `benchmark/bow_shock_directional.md` in `0f92646`. Includes four meshes, seed and resolution comparisons, smooth waves and an instrumented history. |
| `helmholtz_runs.csv`, `helmholtz_sod.csv` | `benchmark/helmholtz_comparison/README.md`, instrumented `09669ab` with EOS `c5ada4f`. The HLL control used a patch and the Sedov run used an enlarged cache after step 300. The table reports the recorded point counts and cell-mean diagnostics. |
| `ensman.csv`, `ensman_flux.csv`, `surface.csv` | `benchmark/ensman_convergence/README.md`, `81d0eba` plus the study controls in `fddd0da`, `e3501ab` and `eba8fb2`. Fourteen of the 94 scientific runs used the local Taylor cache, with four additional validation repeats. These use the `outside` and `surface` windows after volume restriction to 80 common shells. The matched-flux ratio at 10,240 shells uses HLL for M₁ in the denominator. The separate fixed-layer table uses the 1,280-shell partition. |
| `hermite.csv` | `benchmark/nodal_hermite_projection.md`. Old projection at `87f6fe9`, revised transfer recorded in `2fac310`. The matched binaries differ in the transfer header. The reducer uses the fields, solve times and 132 stellar records in `benchmark/results/nodal_hermite_projection*.csv`. It prints the peak balance errors across both versions. |
| `hermite_tuned.csv` | `benchmark/nodal_hermite_odd.md` at `44d3603`. This second experiment compares the two-phase transfer at `d2029a8` with the tuned coefficients on centred and displaced 32³ spheres. |
| `force_budget.csv`, `force_stencil.csv` | Centred 32³ Hermite force study at `dd84c99`. The signed difference at the common peak compares degrees three and two. The fourth- and eighth-order lattice controls hold the transfer fixed. See below for the attribution. |
| `bow_shock_bounds.csv`, `bow_shock_bounds_seeds.csv`, `bow_shock_bounds_l1.csv` | `benchmark/bow_shock_bounds.md`, recorded in `f37a819` using headers from `1b83836`. Four primary runs and six additional seed trials. The field-dependent bounds remain optional. |
| `primitive_l1.csv`, `primitive_seeds.csv`, final column of `bow.csv` | `benchmark/bow_shock_primitive.md`, archived in `70473cb`. The standalone instrumented sphere driver used primitive slopes with adaptive corner damping. The final driver replayed the complete 25³ reference and the initial intervals on the larger meshes. |
| `sphere.csv`, `switch.csv` | The 305 steps after flow time 8 from `bow_shock_damping_history.csv` and `bow_shock_damping_replay.csv`. The guarded control uses `a0f73ac`. The damped source and data are recorded in `96d47d7`. The peak analysis reads the wider time windows in the archived history. |
| `bow.csv`, `bow_seeds.csv`, `bow_resolution.csv` | `benchmark/bow_shock_adaptive.md`, matched four-mesh run on MrCharlie. The guarded `a0f73ac` and fixed `09669ab` drivers used `09669ab` headers. The adaptive driver in `b95e4f4` used `87f6fe9` headers. Peaks require the per-step instrumentation described in the report. The extra 49³ seeds cover the first window only. |

The earlier switch experiment is documented in `benchmark/bow_shock_damping.md`. It compares fixed damping with the guard. The printed solver precisions bound the meaningful digits of the reduced data.

### Reproduce the gravity error attribution

The independent control fixes the compact centred density profile and changes either the Poisson stencil or the transfer. It uses the James modes and tuned transfer at `dd84c99`. In addition to the dependencies above, install SciPy and the FFTW3 headers. From the paper directory, replace the repository path and run

```sh
work=$(mktemp -d)
mkdir "$work/source"
git -C /path/to/octoII archive dd84c99 include src \
  benchmark/results/nodal_hermite_odd_fields.csv | tar -x -C "$work/source"
cp -r controls "$work/diagnostic"
(cd "$work/diagnostic" && bash run.sh "$work/source")
for table in force budget knots; do
    diff -u "controls/$table.csv" "$work/diagnostic/$table.csv"
done
```

The three tables reproduced byte for byte on Sagan. Compare numerical values on other platforms. The control calls the solver on the positive octant by reflection and permutation symmetry, and evaluates the analytic force on each nodal trace. The reported peak is the largest absolute Cartesian component. The fourth- and eighth-order lattice inverses share the same source and return filters. The eighth-order solve is a sensitivity test with its own discretization error.

In `budget.csv`, each row uses the same point for both degrees. The last column refers to the change in global mean square, which can be very small, even when the signed contributions at the peak are large. The attribution in the paper uses `percent_local_gap` for the 32³ case only. The terms start from Hermite interpolation with analytic knot values and derivatives (`plain`). They add the averaged source and reciprocal return (`paired`), boundary return rows (`gather_edge`), fourth-order stencil (`stencil`), source alignment (`phase`), boundary source rows (`source_edge`) and residual of the numerical solve (`solve`). The rows beginning with `phase_` subdivide the alignment term in different ways and must be excluded from this sum. The effective derivative terms at each of the two bracketing knots in `knots.csv` sum to the paired term.
