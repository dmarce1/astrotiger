# Carbuncle instability in a Mach 20 bow shock

The two panels use the same [sphere benchmark](../bow_shock.md), 61³
first-order cells and forward Euler steps. A uniform wind flows from right
to left. The wall reflects it and a bow shock stands ahead of the nose.
Watch for a density streak on the stagnation line, behind the shock.

The carbuncle is a spurious distortion of a strong shock on a grid.
[Dumbser et al.](https://www.sciencedirect.com/science/article/pii/S0021999103006570)
studied how the discrete shock structure affects stability.
[Simon and Mandal](https://arxiv.org/abs/1803.04954) studied how HLLC
antidiffusion can amplify disturbances and tested a pressure sensor.
This film uses [OctoII's own normal and transverse shock control](../../README.md#carbuncle-control).

## One revision, two flux choices

The recorder patch goes onto a scratch copy of the benchmark. The **on**
run passes the usual transverse flag and retains the normal pressure blend.
The **off** run skips the transverse detector and passes
`State::NormalShock{false}` at all faces, including the reflected wall.
Passing a bare Boolean false would still allow normal shock control.
Both builds retain the same Einfeldt bounds in the ordinary HLLC flux
and the same invalid-star fallback.

Each run starts from the identical perturbed density field, with MT19937
seed 12345 and amplitude 10⁻⁶. The full mesh spans 1 to 2.25 sphere radii
and ±60° along both angular coordinates. The frame shows a close view of
the nose. The central slice uses the actual cell means. The overlay
intersects the straight cell edges with the plane at zero latitude.

One frame per 16 steps gives 245 saved frames including both endpoints.
A circle marks the axis cell nearest 1.12 R. The trace is the percentage
difference of its density from the mean in the four immediately adjacent
angular columns at that radius, including the two out of plane. Curvature
alone can give a small nonzero result. This diagnostic can reveal a
symmetric spike even when the two halves mirror each other closely.

The pressure chart uses the wall-adjacent cell on the axis. For Mach 20
and γ = 5/3, the [normal shock relations](https://www.grc.nasa.gov/www/k-12/airplane/normal.html)
give p₂ = 0.749625 and M₂² = 403/1999 in the benchmark units. Isentropic
deceleration to rest gives the steady reference p₀ = 0.88198028.
The comparison includes the initial transient.

## Reproduce

With a C++23 compiler, patch, NumPy, Pillow, DejaVu Sans, FFmpeg and
ffprobe, run these commands from the repository root in an assigned slot.

```sh
export TMPDIR=/var/tmp OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
work=$(mktemp -d /var/tmp/octoII-bow.XXXXXXXX)
bash benchmark/movie_review/carbuncle.sh "$work/run"
python3 benchmark/movie_review/carbuncle.py "$work/run" "$work/pair"
python3 benchmark/movie_review/build.py "$work/check.html" "$work/pair/movies" --mesh "$work/pair/mesh"
```

The final command builds a separate one-film review copy. Include both
asset directories with the other movies for a full gallery build. The
renderer checks the recorder against the native final 3D dump and the
pressure history, tests conservation and decodes both streams.
