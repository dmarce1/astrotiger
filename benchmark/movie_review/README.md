# OctoII movie review

Build a single offline review page with Python 3.9+ and FFmpeg's `ffprobe`.
Pass one or more directories of finished movies, in order of preference.

```sh
python3 benchmark/movie_review/build.py /tmp/octoII-movies.html /path/to/volume_3d /path/to/mms
```

Open the generated file in a browser with H.264 playback. The player uses the
original MP4 bytes. Each movie needs a same-stem PNG poster or a
`<stem>_initial.png` poster. The builder selects the available entries from
[`catalog.json`](catalog.json) in order. Use a distinct ID matching each MP4
stem, including alternate cuts, so that annotations stay attached to the
right film. The template `review.html` needs the builder to supply the data.
Keep generated pages and media outside the source tree.

The [volume study](../volume_study.md) documents the 3D runs. The two
manufactured Euler movies show exact fields. The new ideas each link to
their scientific precedent and identify the additional work needed.

## Mesh editions and references

See [MESH.md](MESH.md) for the recording and assembly commands. In a paired
review, **Field** and **AMR mesh** or **Fixed grid** switch editions at the
same playback position. They share one note and decision. **↓ MP4** saves the
selected edition. **Insert time** distinguishes a mesh annotation.

**AMR** selects independent calculations with saved refinement levels.
**Theory** selects films with an analytical comparison or physical reference.
Expand **Compare with theory** below a film to hide or reveal curves by name
and inspect the numerical values with the slider. The axes stay fixed as
series are hidden. See **Analytic reference** for cases with a guide only.

## Reviewing

Use **Insert time** to pause and add the playback position to a note.
Following [ELAN's time-linked annotation model](https://www.mpi.nl/tools/elan/docs/manual/Pref_Introduction.html),
the reference is to media time. Simulation time appears in the frames and
can advance unevenly. Decisions are optional. Select one again to clear it.

Notes and decisions stay in the current browser's local storage, keyed by
entry ID. Keep the same file path and browser profile across revisions.
File storage support varies by browser. Use **Export notes** to copy or
download the review before moving the page, clearing storage or closing a
private window. This also works if the browser blocks local storage.
The page does not send feedback anywhere.

## Reviewing revisions

Use **New** to see films linked to ideas and standalone films marked
`"premiere": true` in the catalog. **Revised** shows new cuts of
existing movies. **Originals** keeps the references available. Changing
the filter leaves notes and exports intact. Jumping to a hidden movie
returns to **All**. The page links to originals with supplied revision
requests that have no corresponding cut yet.

Keep the original MP4s in the input folders. A revised cut has a new ID
and an `original` field that points to the earlier ID. Both cuts have
independent playback, notes and decisions. For a single new cut that
addresses two originals, `also` points to the second one.

Optionally pass `--revisions notes.json` to the builder. Supply a JSON
object mapping original IDs to requested changes, for example
`{"noh_3d":"double resolution"}`. Supplied entries start at **Revise**
only when the browser has no saved feedback for that ID. Clearing a
decision in the browser takes precedence too. These notes become part
of the offline HTML. Keep the file private when it includes feedback.

## Recording the revised cuts

Use a fresh, private working directory for each build. The three serial
drivers use OctoII's finite-volume steps, with no change to the
default grids of the regular benchmarks. Each stored frame contains a
little-endian double for simulation time followed by one or more arrays
of single-precision values. The solver evolves double-precision states.
In each plane the horizontal index varies fastest. The movies use a fixed
color scale for the entire run, including all four radiation models.

| Case passed to `campaign.py` | Cells | End time | Recorded quantities |
|---|---|---:|---|
| `noh_corner` | 144² | 2.4 | Density and cold-limit radial profile |
| `noh_3d` | 64³ | 0.6 | Near-central XY density and radial profile |
| `mhd_blast_3d` | 80³ | 0.2 | Gas pressure on XY, XZ and YZ cuts |
| `mhd_rotor_3d` | 80³ | 0.15 | Gas pressure on the same three cuts |
| `kelvin_helmholtz_3d` | 250 × 250 × 40 | 1.5 | XY density and transverse velocity |
| `rayleigh_taylor_3d` | 250 × 250 × 40 | 5 | XY density, five initial waves in x |
| `crossing_beams_3d` | 64 × 256 × 64 | 6 | M1–M4 radiation energy |
| `double_shadow_3d` | 60 × 36 × 36 | 1.2 | M1–M4 radiation energy |
| `point_source_3d` | 48³ | 1 | M1–M4 radiation energy |
| `emitting_sphere_3d` | 48³ | 5 | M1–M4 radiation energy |

The Noh curves use the distance of each cell center, including its z
offset in the spherical run. The figures show the inscribed radial
range. The Kelvin–Helmholtz and Rayleigh–Taylor boxes remain unit cubes.
Their vertical spacing in z is 1/40. The two Kelvin–Helmholtz requests
share one new movie, with both fields from the same cells and time.
The Rayleigh–Taylor run changes the wavelength in x from 1 to 0.2 and
keeps the original vertical forcing and transverse modulation.

From the repository root on a Linux host with GCC, C++23 and HPX, first
build the drivers. Set `HPX` to the HPX installation prefix. An HPX
installation with CUDA support may need its CUDA and CCCL include paths
in `CPATH`. The Cartesian radiation driver links HPX for the shared patch
library. The movie runs use a single process.

```bash
work=$(mktemp -d "$HOME/octoII-movies.XXXXXXXX")
mkdir -p "$work"
tools=benchmark/movie_review
flags=(-std=c++23 -O3 -march=native -DNDEBUG -Iinclude)
g++ "${flags[@]}" "$tools/hydro_slices.cpp" -o "$work/hydro"
g++ "${flags[@]}" "$tools/mhd_slices.cpp" -o "$work/mhd"
g++ "${flags[@]}" -O2 -Isrc -ffunction-sections -fdata-sections \
    -isystem "$HPX/include" -D_GLIBCXX_USE_TBB_PAR_BACKEND=0 \
    "$tools/radiation_slices.cpp" src/{volume_radiation,volume_radiation_setup}.cpp \
    src/{m2_closure,m3_closure,m3_slab,m4_closure,m4_slab,m2_transport}.cpp \
    src/{gaussian_pulse,constants,opacities,radiation,random,amr_parallel}.cpp \
    -Wl,--gc-sections -L"$HPX/lib" -Wl,-rpath,"$HPX/lib" -lhpx -lhpx_core -pthread \
    -o "$work/radiation"
```

Use Python 3.10+, Pillow with DejaVu Sans, NumPy, Matplotlib, FFmpeg
with libx264, and ffprobe. Keep the working and output directories
outside the checkout for production. The following example records two
films and includes an existing set of originals.

```bash
python3 "$tools/campaign.py" --work "$work" --output "$work/review.html" \
    --originals /path/to/volume_3d noh_corner double_shadow_3d
```

Pass more case names to extend a run. Provide the same original folders
and optional revisions file on each invocation. The script checks
simulation exit status, time alignment and end time, decodes every new
MP4, and refreshes the HTML atomically. It reuses completed series
marked with `.done` in the same work directory. Use a fresh directory
after changing the executable or run settings. A failed simulation leaves
its log for inspection and does not replace the existing movie.

See [Seven additional films](PREMIERES.md) for the new simulations, selection imports and playback diagnostics.
