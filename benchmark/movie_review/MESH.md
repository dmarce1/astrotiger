# Solver grids in the movie review

A mesh edition shares its field edition’s frames, times and physical run.
An AMR companion has its own ID because it comes from a separate calculation.
The paired player checks frame count, rate and duration before publication.
The original fixed-grid MP4s stay intact. Only the mesh editions of archived
movies receive a new OctoII heading.

## Reading the grids

* A fixed grid has a cyan lattice on the spatial panel. To preserve contrast
  at high density, the legend gives the interval in cells between lines.
  The camera transforms follow the original film, including the double Mach
  zoom, the tilted magnetic section and the binary’s moving frame. The
  particle film shows the gravity mesh on positions. The Evrard section
  uses the spherical calculation’s radial shells. The photon bands share
  one spatial axis. Phase space and diagnostic curves have no spatial grid.
* AMR views use the solver’s leaf boxes at each output time, in the spirit of
  [Berger and Colella](https://www.sciencedirect.com/science/article/pii/0021999189900351)
  and the translucent level markings in
  [yt’s grid annotations](https://yt-project.org/doc/visualizing/callbacks.html).
  Level zero is the base grid. Each increment halves the cell width.
  The area and cell counts refer to the displayed plane. The active total
  includes the entire computational domain. A fixed placement of refinement
  bands can still contain several levels.
* The two manufactured Euler films are analytical fields, with no recorded
  solver mesh. The review retains them as references.
* These recordings use the case selection in `src/problems.cpp` and
  `src/mhd_run.cpp` at solver revision `f023d6e`. The 3D shock MHD runs use
  uniform first-order CT. The slope-limited patch solver supports 2D order 2
  for these shocks. Each planar companion uses its own 2D initial conditions.
  A 2D disk and a spinning sphere have different dynamics. The periodic
  3D Kelvin–Helmholtz companion uses the original transverse perturbation and
  samples the same z coordinate on a different grid.

## Recording AMR

Use a matching OctoII build and headers. The commands below reproduce the
solver version used for the review. Set `MOV` to the absolute directory
containing these recording scripts, `BUILD` to the configured and built
OctoII directory, `HPX` to the HPX prefix, and `MATHLIB` to the mathlib
checkout. Use a serial HDF5 and Silo installation, GCC with C++23 support
and a little-endian host. Run from the root of the solver source at
`f023d6e`. Use a fresh external scratch directory for `BIN`.

```sh
export TMPDIR=/var/tmp
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 APEX_DISABLE=1
bash "$MOV/build_mesh.sh" "$BIN" kh
bash "$MOV/build_mesh.sh" "$BIN" mhd
```

The script compiles only the needed explicit instantiation of each solver
with strict floating-point flags and links existing support libraries.
The drivers use one local mesh each. No distributed run is required.

Let `REVIEW` be an absolute output folder with the previous movies under
`movies`, and `WORK=$REVIEW/work`. Record each case in its own fresh
directory. Use only successful runs for the renderer.

```sh
mkdir -p "$WORK/mesh"
cd "$WORK/mesh"
mkdir kh mhd_blast mhd_rotor orszag_tang current_sheet
(cd kh && "$BIN/kh_amr" 24 1 .12 1.5 121)
(cd mhd_blast && "$BIN/mhd_amr" mhd_blast 24 2 .10 .2 91)
(cd mhd_rotor && "$BIN/mhd_amr" mhd_rotor 24 2 .10 .15 91)
(cd orszag_tang && "$BIN/mhd_amr" orszag_tang 24 2 .15 .5 121)
(cd current_sheet && "$BIN/mhd_amr" current_sheet 32 1 .08 10 121 hll)
```

After the case name, arguments give the base width, number of added levels,
threshold, final time and sample count. The default MHD solver is HLLD with
constrained transport. The current-sheet film uses HLL with constrained
transport and the benchmark’s original fixed refinement bands. Under HLLD
the 32² base run stopped after its t = 1 sample and the 16² base run after
t = 11/12. Both reported `No admissible patch MHD timestep`. Neither supplies
frames to the movie. Reconnection in this ideal MHD test is numerical.
See [Guillet et al., §5.4.2](https://arxiv.org/pdf/1806.02343#page=27).

Each binary frame contains one float64 time followed by three float32
planes, with x fastest. The last plane records cell level. The first two
give density and transverse velocity for hydro, or pressure and vertical
field in units of 1/√(4π) for MHD. Both use the conserved cell means.
The slice recorder checks overlap, coverage, finite values and periodic
conservation. The renderer checks dyadic alignment, level areas and time
ordering against the CSV. The finest raster repeats coarser cells only for
display. The visible edges follow leaf faces.

## Assembly

Use Python 3.10 or later with NumPy, Matplotlib, Pillow and FFmpeg with
libx264. Let `VOLUME`, `MMS` and `P2` point to the original media folders.

```sh
for case in kh mhd_blast mhd_rotor orszag_tang current_sheet
do
    python3 "$MOV/adaptive.py" "$WORK/mesh/$case" "${case}_amr" \
        "$REVIEW/movies" "$REVIEW/mesh"
done
python3 "$MOV/mesh_movies.py" "$WORK" "$REVIEW/mesh" \
    "$REVIEW/movies" "$VOLUME" "$MMS" "$P2"
python3 "$MOV/build.py" "$REVIEW/octoII-movies.html" \
    "$REVIEW/movies" "$VOLUME" "$MMS" "$P2" \
    --mesh "$REVIEW/mesh" --work "$WORK"
(cd "$MOV" && python3 -m unittest test_mesh test_premieres)
```

Use the optional revision and selection files described in [README.md](README.md)
when rebuilding an annotated review. The renderer expects the campaign outputs
in `$WORK/<case>` or Noh planes in `$WORK/planes`, plus
[the premiere records](PREMIERES.md) in `$REVIEW/premieres` with the
short binary controls in `early`. Run the paired assembly after any automated
field-only campaign publication. Use `--only` followed by movie IDs to
refresh individual fixed-grid editions.

## Reference limits

* The [Noh cold limit](https://www.sciencedirect.com/science/article/pii/002199918790074X)
  gives a shock radius of t/3. The spherical cut accounts for its half-cell
  offset. The charts integrate the reference over the same cells by Gaussian
  quadrature. The planar wall uses its finite upstream pressure. Its separate
  wall-heating study labels the three grid sizes.
* The [double Mach incident front](https://arxiv.org/pdf/1210.3544#page=15)
  is prescribed. The chart compares equal areas high above the wall.
* Before the first crossing, the fixed-box layer displacement obeys
  [Gabrielli et al., Eq. 54](https://arxiv.org/pdf/0812.4249#page=10).
  With zero initial velocity and 4πGρ = 1 the initial displacement scales
  as cosh(t). Evaluating the nearest pair at ±1/(2N) gives a separation
  in grid units of 1 − 0.05 sinc(1/N) cosh(t) using NumPy’s normalized sinc.
* The [thin-shell model](https://arxiv.org/pdf/1306.0010#page=25) is an
  approximation for radiation pressure. The actual gas has finite thickness.
  The [transport references](../volume_radiation_reference.py) distinguish
  steady-state, cell-averaged and ray-integrated quantities. They test both
  discretization and the effect of the radiation closure. Each graph labels
  archived study data and any later matched-grid runs.
* Point-source guides trace the unscattered front. A central slice cannot
  establish the energy integrated over a sphere. The original point and
  spherical Noh guides estimate time from the encoded progress bar. New cuts
  use saved times. No comparison curve is inferred from image colors.
