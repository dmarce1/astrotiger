# Dark matter on the past light cone

This premiere follows a **fixed observer at z = 0**. Playback selects
different comoving distances on one past light cone. A 40 Mpc window
scans from 160–200 Mpc to 0–40 Mpc, then expands to 0–200 Mpc. The final
view holds for two seconds. Both editions have 288 frames at 16 fps.

## Recording

The standalone CPU recorder uses OctoII's 128³ 2LPT particles, seed 42,
σ₈ = 0.8, a 200 Mpc periodic box and the 128³ FFT gravity mesh. The run
starts at a = 0.02 and uses the same KDK evolution and crossing solver as
the dark matter driver. The native map still receives each crossing once.
A build-only copy of the map source also records the same NESTED pixel
and m/r² in the radial bin (i, i + 1] Mpc. Periodic images are included.
Only the recorder target contains this extra step.

[Fosalba et al.](https://arxiv.org/abs/0711.1540) describe retaining a
light cone as concentric all-sky maps. The
[SWIFT light-cone implementation](https://swift.strw.leidenuniv.nl/docs/LightCones/lightcone_healpix_maps.html)
also bins by distance at the actual crossing. A bin can be narrower than
one dynamical step. Here the last six steps yielded 200 one-Mpc bins.
Completed bins are written from far to near and their storage is released.
On a little-endian host, `layers.f64` is a headerless array of 200 rows
of 49,152 binary64 weights, ordered by NESTED pixel within each row.

## Rendering and verification

The renderer checks the radial sum against every native float32 pixel
before smoothing. Pass `--reference /path/to/lc.healpix.0.0` to require
exact agreement with a separate run as well. The seed-42 recording
had 8,765,700 crossings and reproduced all 49,152 pixels of the
independent MrCharlie run.

For a window of width Δr, the color is the window's angularly smoothed
sum of m/r² divided by Δr and by the full-sky mean of the unsmoothed
200 Mpc sum per Mpc. The logarithmic scale clips at ¼ and 4 times that
reference. The Gaussian acts on angular separations before Mollweide
projection, with FWHM 2.8°, a four-sigma cutoff and local normalization.
North is +z, the center is +x and longitude increases leftward. The grid
edition traces the actual sky pixels and two levels of their NESTED
hierarchy using [HEALPix](https://healpix.sourceforge.io/). The gravity
mesh itself lives in the three-dimensional periodic box.

## Reproduce from the repository root

Use a private build with the usual OctoII CPU dependencies, HPX, local
FFTW, CMake 3.19+, a C++23 compiler, Python with NumPy, SciPy, Pillow,
libchealpix, DejaVu Sans, FFmpeg with libx264 and ffprobe. Set HPX_DIR to
your HPX CMake package. Put generated products outside the checkout.

```sh
export TMPDIR=/var/tmp
work=$(mktemp -d /var/tmp/octoII_sky.XXXXXXXX)
tools="$PWD/benchmark/movie_review"
cmake -S . -B "$work/build" -DCMAKE_BUILD_TYPE=Release -DHPX_DIR="$HPX_DIR" \
  -DCMAKE_PROJECT_octoII_INCLUDE="$tools/lightcone/record.cmake" \
  -DCMAKE_CXX_FLAGS_RELEASE="-O1 -DNDEBUG" -DBUILD_TESTING=OFF \
  -DOCTOII_CUDA=OFF -DOCTOII_HELMHOLTZ=OFF -DOCTOII_BUILD_MMS=OFF
cmake --build "$work/build" --parallel 1 --target lightcone_movie
mkdir "$work/data"
(cd "$work/data" && "$work/build/lightcone_movie")
python3 "$tools/lightcone/render.py" "$work/data" "$work/film"
python3 "$tools/build.py" "$work/review.html" "$work/film/movies" --mesh "$work/film/mesh"
```

The last command builds an offline single-film review. For the full
gallery, include the two generated asset directories in the existing
movie and mesh collections. The premiere descriptor gives the field
and grid editions one shared review ID, `dark_matter_lightcone`.
