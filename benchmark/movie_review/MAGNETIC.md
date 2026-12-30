# Magnetic field lines in the MHD collection

For a line with an arrow, follow the tip to read the direction of the
magnetic field **in the displayed plane**. These are instantaneous spatial
streamlines. They do not track gas parcels or individual flux tubes over
time. The line seeds control readability, so line density is not field
strength. Where the projection vanishes there is no direction to plot.

## Construction

The original scalar movies did not save all the vector components needed
for this overlay. Regenerate the scalar and vector data together from the
solver. Each clean and mesh pair uses the same data, time, view and field
lines. Only the solver grid changes between the two presentations.

* In each Cartesian cut use the two components tangent to that cut, in
  displayed axis order. For the rotating current-sheet view the horizontal
  direction stays along x. Resolve the vertical component along the moving
  axis as By cos θ + Bz sin θ using the same cells as the scalar image.
* In the planar AMR runs store Bx alongside the pressure, By and refinement
  data from the same leaf traversal. Draw the recorded leaf boundaries.
  The common raster carries the piecewise leaf values for the tracer.
* Trace in both directions from each seed with normalized, bilinearly
  sampled vectors and fourth-order Runge–Kutta steps. Reverse the backward
  path before joining, so arrows always point along the field. Stop at the
  panel edge, near nulls and where the view already has enough lines.

This follows the normalized arc-length integration and bidirectional
streamline approach described for
[VTK's vtkStreamTracer](https://vtk.org/doc/nightly/html/classvtkStreamTracer.html).
The tracer here works directly on the recorded slices and needs no VTK
installation. Compare the field geometry in a two-dimensional example
with [Price's Orszag–Tang test](https://academic.oup.com/mnras/article/401/3/1475/1089493).

## Replay

The displayed films use the archived OctoII solver
`67a57ee092b4d3b8f6d17dc3191d1c9782d0b15b` and its matching libraries.
Point `O` at the directory containing that checkout as `src` and its build
as `build`. Set `MOV` to this directory, `MATHLIB` to the mathlib checkout,
`HPX` to the matching installation prefix, and `M` to a fresh working
directory. Use absolute paths. The simulations are local and CPU only.
Install the usual movie dependencies including Python, Pillow, NumPy,
Matplotlib and ffmpeg with libx264.

```bash
set -euo pipefail
export BUILD="$O/build" APEX_DISABLE=1
mkdir -p "$M"
cd "$M"
g++ -std=c++23 -O3 -march=native -DNDEBUG -fno-fast-math -ffp-contract=off -I"$O/src/include" -I"$MATHLIB"/include -MMD -MF uniform.d "$MOV/magnetic_planes.cpp" -o uniform
for case in "orszag_tang_3d 40" "mhd_rotor_3d 40" "mhd_blast_3d 40" "mhd_rotor_3d 80" "mhd_blast_3d 80" "current_sheet_3d 32" "current_sheet_3d 64";do
    read -r name n <<< "$case";test ! -e "$name.$n.bin"
    ./uniform "$name" "$n" > "$name.$n.log";tail -1 "$name.$n.log"
done
cd "$O/src"
bash "$MOV/build_mesh.sh" "$M" mhd
cd "$M"
for spec in "mhd_blast 24 2 .10 .2 91" "mhd_rotor 24 2 .10 .15 91" "orszag_tang 24 2 .15 .5 121" "current_sheet 32 1 .08 10 121 hll";do
 set -- $spec;target="$1"_amr
 mkdir "$target"; (cd "$target";../mhd_amr "$@" >run.log;tail -1 "$target.csv")
done
g++ -std=c++23 -O3 -fno-fast-math -ffp-contract=off -Wall -Wextra -pedantic -fPIC -shared "$MOV/magnetic_lines.cpp" -o lines.so
python3 -u "$MOV/test_magnetic.py" lines.so --uniform . --planar .
python3 -u "$MOV/test_mesh.py"
python3 -u "$MOV/magnetic.py" . new lines.so mhd_rotor_3d_80 mhd_blast_3d_80 orszag_tang_3d mhd_rotor_3d mhd_blast_3d current_sheet_3d mhd_blast_amr mhd_rotor_amr current_sheet_amr orszag_tang_amr
python3 "$MOV/build.py" mhd.html new/movies --mesh new/mesh
```

The AMR companion file `*.xy.bin.bx` starts with the same binary64 time
as the existing slice followed by a row-major binary32 plane. A missing
component or a mismatched frame time is an error. To combine these
movies with the rest of a review, use the new MP4 and PNG files for
both editions and the matching mesh JSON files.
