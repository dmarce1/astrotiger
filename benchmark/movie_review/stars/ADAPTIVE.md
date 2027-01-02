# Orbital encounter with adaptive refinement

The fixed-grid movie and the adaptive calculation use the same equal-mass
eccentric encounter. The existing cut ends at 0.9078663168 ms. These are
independent integrations. A saved equatorial slice does not contain enough
information to restart the three-dimensional evolution.

## Fixed-grid control

Use the same strict flags as [the original experiment](README.md). The extended
cut has a new review ID, with a vertical marker at the original end time.
The original has 96³ cells after reflection and half-turn symmetry. The
extended calculation has 56³ cells on the same stretched domain (590.65 km
across). Its central spacing is 1.447 km. Times are coordinate times.

Run these commands from the project root. Use the same scratch folder
for all sections. The code needs the BSk24 table supplied in the tree.

```bash
export TMPDIR=/var/tmp OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export OMP_DYNAMIC=FALSE OMP_PROC_BIND=FALSE
work=$(mktemp -d /var/tmp/octoII_merger.XXXXXXXX)
m=$PWD/benchmark/movie_review/stars
g++ -std=c++23 -flto=1 -fopenmp -O3 -march=native -fno-fast-math -ffp-contract=off \
    -ffunction-sections -fdata-sections -Wl,--gc-sections -Wall -Wextra -Isrc -Iinclude \
    -Idata/bsk24 src/{fo_ccz4,tov,bsk24,valencia}.cpp data/bsk24/bsk24_segments.cpp "$m/evolve.cpp" -o "$work/ns"
pushd "$work"
mkdir control long
./ns control/p 28 .98 200 20 .29 615 3 .32 >control/orb
./ns long/p 28 .98 200 20 .29 1296 3 .32 >long/orb
head -207 long/orb | cmp - control/orb
for ((j=0;j<=615;j+=3)); do cmp long/p.$j control/p.$j; done
python3 "$m/render.py" long/p long/orb bundle --extended --fps 18
python3 "$m/verify.py" long/p long/orb bundle --extended
popd
```

All 206 snapshots and diagnostic rows in the shorter repeat matched the
longer run byte for byte. The longer run accepted 1,296 steps and wrote
433 frames through 2.001845 ms. At 1.0102 ms the largest cell rest density
was 11.96 × 10¹⁴ g/cm³. It fell to 5.64 × 10¹⁴ at 1.5987 ms and reached
7.75 × 10¹⁴ at the end. This measures compression in a coarse calculation.
The peak rises 102% above its initial value. It does not diagnose a
horizon or predict the survival of the remnant.

Maximum absolute mass residual after accounting for atmosphere and outer
flux was 9.43 × 10⁻¹⁴ M☉. Signed atmosphere mass ended at −5.36 × 10⁻⁴ M☉,
net outward mass at −1.48 × 10⁻⁸ M☉ and the largest absolute cumulative
energy correction was 1.86 × 10⁻⁴ in code units. The largest sampled
Hamiltonian and momentum RMS values were 1.91 × 10⁻⁴ and 1.99 × 10⁻⁴.

## First-order adaptive calculation

For the ADER-DG runs, see [the recorder and validation limits](DG_MERGER.md).
The evidence below describes the original first-order recorder at 00154e70.
The new native solver owns the restriction check for both orders. The
first-order audit counts inadmissible child averages independently. The
historical counts and budgets below predate that change.

[Cook et al.](https://arxiv.org/abs/2311.04989) use octree refinement
in binary neutron star spacetimes to track the collision interface.
[Dietrich et al.](https://arxiv.org/abs/1504.01266) separate baryon errors
at changes of resolution from atmosphere effects. The calculation here
uses [OctoII's native relativistic AMR](../../../docs/relativistic_amr.md)
on one locality, with an evolving metric and fluid on the same active cells.
It uses first-order synchronized Godunov steps, distinct from the fixed
film's SSPRK3, limited linear reconstruction and stretched mesh. The
uniform comparisons below use the same Godunov solver as the AMR runs.

Both binary runs use 1+log slicing and an advective Gamma-driver shift
with f = 0.75 and η = 1/2.8. The lapse initially equals the product of
the isolated profiles. The AMR evolution keeps κ₃ = 0.5 and κ₁ = 0.1η.
The fixed orbital driver uses κ₃ = 1 and divides κ₁ by the local lapse
in its RHS. The fixed driver reconstructs spatial derivative variables.
The adaptive driver evolves the full first-order system. Differences
between the two films can reflect these choices as well as resolution.

The original [extended Bowen–York](https://arxiv.org/abs/1606.04881)
construction supplies transverse momenta of ±0.29 and a coordinate
separation of 20 in units with G = c = M☉ = 1. A separate octant solve
gives ψ. A four-point tensor product interpolant provides both ψ and
its derivative at every initial cell center. Thus the auxiliary fields
Pᵢ are −2 ∂ᵢψ / ψ and Aᵢ are the sum of the isolated logarithmic lapse
gradients. The binary has no equilibrium residual subtraction. We adjust
the common central density until the baryons on the initial leaves,
excluding the atmosphere, match the two isolated stars within 10⁻⁵.
The thermal index is 1.75. The isolated-star check evolves freely.

At initialization a circumscribing sphere tags cells that can intersect
each star. Subsequent sweeps use densitized baryon density D. Above
10⁻⁵ a block requests refinement. Below 5 × 10⁻⁶ it can coarsen subject
to sibling and balance constraints. All metric and fluid components are
transferred by the solver. No evolved cells are resampled from the seed.
The diagnostic ledger integrates the pre-step physical outer-face flux
and reports signed post-step atmosphere mass separately. Every accepted
regrid is checked for a jump in integrated D. The recorded constraint
norms use coordinate volume weights within a box of half-width 19 for
the binary or 9 for the isolated star. The reduction norm includes the
logarithmic lapse and conformal-factor derivatives, shift derivatives
and six independent half-derivatives of the conformal metric per axis.

## Short matched checks

The CLI takes an output prefix, base width, number of refinements, box
length, CTT half-width in cells, number of output intervals, regrid period
in steps, output time interval, CFL and problem. Zero levels gives uniform
evolution. Zero regrid period keeps the initial mesh fixed. Each history
includes the initial state. Matching output times need not imply matching
step counts. Use a fresh output directory.

```bash
export TMPDIR=/var/tmp
m=$PWD/benchmark/movie_review/stars
build="$work/build"
cmake -S "$m" -B "$build" -DBSK24_ORDER=1 -DCMAKE_BUILD_TYPE=Release -DCMAKE_CUDA_ARCHITECTURES=86
cmake --build "$build" --target bsk24_orbit -j1
pushd "$work"
mkdir tiny
for kind in single orbit; do
    for level in 0 1; do
        prefix="tiny/$kind$level"
        "$build/bsk24_orbit" "$prefix" $((24 >> level)) "$level" 48 24 3 2 .96 .55 "$kind" >"$prefix.txt"
    done
    python3 "$m/leaf_history.py" "tiny/${kind}1" --uniform "tiny/${kind}0"
done
popd
```

Each native binary file contains seven doubles for base width, levels,
length, time, step, separation and momentum. Each subsequent record
contains eleven doubles for x, y, cell width, level, proper rest density,
excess thermal pressure, lapse, two in-plane velocities, K and W. These
are active cells just above the equator. Their z coordinates equal half
the local width. The coverage audit checks dyadic alignment, disjoint
support and a complete tiling. The history distinguishes accepted 3D
regrids from net increases and decreases in total cell count. A regrid
can preserve that count and can also take place away from the slice.

## Checking proposed coarsening

The original unguarded control with an isolated BSk24 star on the same
two-level mesh failed its first regrid at step 2 (t = 0.24, Δt = 0.12).
The no-regrid run passed all eight steps. Their first two stored fields
were byte-identical. The orbital pilot also failed on the dynamic mesh.

[Zanotti et al.](https://academic.oup.com/mnras/article/452/3/3010/1751295)
use failed primitive recovery as a physical admissibility criterion in a
subcell limiter. [Kastaun et al.](https://arxiv.org/abs/2005.01821) address
primitive recovery with equation-of-state bounds. I found no exact BSk24
precedent for the following preflight on a proposed coarsening.

With two cells per block axis, a block contains exactly the eight
children that would restrict to one cell. Identify a child by its
x, y and z parity bits in that order, with x least significant.
Before requesting coarsening, compute the solver's conservative average
in child-number order, project the averaged geometry on a copy and check
ordinary primitive recovery. Retain the block if that would fail. The
solver takes a block maximum and also enforces neighbor and sibling
constraints. Rejected candidate counts therefore differ from actual
regrids. The optional `--audit-restriction` classifies how many rejected
states would require a cold energy correction. Its result never feeds
the evolution. The algorithm leaves both the data and the admission
thresholds unchanged.

For the matched isolated check, keep the same box, levels, spacing and
CFL as above. Output every 0.12 for eight intervals and compare regrid
period zero against two. Add `--audit-restriction` to the latter command.
The corrected isolated check at t = 0.24 retained 168 candidate averages.
The two matched experiments both wrote at t = 0, 0.96, 1.92 and 2.88,
after 0, 4, 8 and 12 steps. The uniform runs used 13,824 cells. The
isolated adaptive run kept 3,520 cells throughout. The orbit went from
3,968 to 3,520 active cells in two mesh changes away from the equator.
The maximum fractional difference in peak rest density between the
uniform and adaptive orbit was 4.46 × 10⁻⁵ over those four times. The
largest change in integrated baryon mass during a regrid was
1.33 × 10⁻¹⁵ M☉. All four sheets at both resolutions in each problem
covered the full 24 × 24 finest lattice exactly once.

## Following dense matter

Use the same executable for the two orbital calculations. The finest
width drops from 1.5 to 1 in code units while the box grows from 288 to
512. Both the outer boundary and resolution change, so a comparison at
the 41 common times is a sensitivity check. It cannot measure an order of
convergence. Peak density is the maximum proper rest density over the
entire three-dimensional mesh. Only the first cell layer above the
equator is drawn.

```bash
pushd "$work"
mkdir pilot fine
"$build/bsk24_orbit" pilot/orbit 12 4 288 28 40 4 .96 .55 orbit --audit-restriction >pilot/orbit.txt
python3 "$m/leaf_history.py" pilot/orbit
"$build/bsk24_orbit" fine/orbit 16 5 512 28 200 4 .96 .55 orbit --audit-restriction >fine/orbit.txt
```

The 200-step pilot reached 0.189139 ms. Eight 3D mesh changes produced
seven changes on the recorded sheet. Five increased the total number of
active cells, two reduced it and one preserved the count. The mesh used
13,600–16,960 cells. Of 68,272 low-density candidate averages, 39,236
would require a cold energy correction and stayed fine. The largest
mass jump on regridding was 1.11 × 10⁻¹⁴ M☉. After signed atmosphere
adjustments of −4.48 × 10⁻⁶ M☉ and net outward transport of 7.83 × 10⁻¹¹ M☉
the maximum residual was 2.28 × 10⁻¹⁴ M☉. The peak fell to 51.1% of its
initial value. Mass closure alone cannot rule out numerical diffusion.

## Six-level result and limits

The finer mesh ran 1,295 steps through t = 192 (0.94569408 ms).
The base grid is 16³, with a 756.0 km box and finest spacing of 1.477 km.
All 201 samples tiled the entire 512 × 512 equivalent lattice in the first
layer above the equator. The view spans 70.88 km. The solver recorded 92
topology changes, including 57 net increases, 29 decreases and six with
unchanged active cell count. In 46 pairs of successive frames the
equatorial sheet changed. In 43 of these the change appeared within the
displayed window. Counts ranged from 26,496 to 40,160 cells. The recorded
cells occupy their own footprints. Each version uses the same palette and
frame times. The overlay labels only the resolutions in view.

Of 751,188 candidates, 291,784 failed ordinary recovery. All would need
a cold energy correction on coarsening. Retaining fine resolution kept
the largest mass jump below 1.78 × 10⁻¹⁴ M☉. Signed atmosphere and outward
terms were −1.4322 × 10⁻⁴ and +1.3440 × 10⁻⁸ M☉ respectively. The largest
absolute budget residual was 7.11 × 10⁻¹⁴ M☉.

At 0.189139 ms the peak was 62.3% of its starting value on the finer
mesh, versus 51.1% in the pilot. The maximum absolute fractional peak
difference relative to the pilot was 23.93% over the 41 shared times.
The finer run's peak ranged from 60.1% to 108.2% of its initial value
and ended at 79.3%. At no time did the mean rest density of the cells
adjoining the origin reach 90% of the three-dimensional peak. Its highest
fraction was 3.945%. The fixed run passed its two-frame center test
at 0.66265 ms. This test is a diagnostic of central compression.

The finer AMR run reached sampled RMS maxima of 0.002035 (Hamiltonian),
0.000941 (momentum), 0.00337 (Θ) and 0.05770 (first-order reduction).
The last measure grew from 0.000504 to 0.05751. Minimum lapse reached
0.158. Given the constraint growth and disagreement in central density,
the AMR film demonstrates mesh behavior only. Neither a merger nor the
absence of a physical merger can be inferred from this calculation.

```bash
python3 "$m/leaf_history.py" fine/orbit
python3 "$m/leaf_movie.py" fine/orbit pilot/orbit bundle --fps 12
python3 "$m/verify_leaves.py" fine/orbit pilot/orbit bundle
popd
```

The extended fixed-grid cuts each contain 433 frames at 18 fps.
The mesh diagnostic cuts each contain 201 at 12 fps. Both editions
decode completely. The checks compare each lossless poster to its
source fields, verify agreement on the readouts and reject corrupt
input. The movies contain no extrapolated frames.

## Provenance

The tested OctoII base was `49515967` with the standalone recorder and
renderers in this change. Both runs used one Sagan CPU with contraction
disabled, one OpenMP thread and no accelerator. The CUDA architecture
argument in the CMake example is for local HPX package discovery only.
The target has nine C++ translation units. No gravity solver object is
linked. The only header change within either recorded input set through
`a6cf9405` adds a flag to the unused Newtonian `gravity::Result` type.

The extension film ID is `bsk24_4_remnant`. The AMR diagnostic ID is
`bsk24_5_orbit_amr`. The original `bsk24_3_orbit` remains independent.
The following SHA-256 prefixes identify the checked local artifacts.

| Product | Field | With mesh |
| --- | --- | --- |
| After contact | `ab55d0b30d9d0f6b` | `e176bfd64d4e93ab` |
| AMR diagnostic | `e8fb8638956ded07` | `6d4c85a14fb9e8ce` |

The fixed history and 433 snapshot checksums have manifest prefix
`4a036e44fb4f2b5f`. The two AMR histories and their 242 snapshots have
manifest prefix `90e631042f834548`. These manifests include relative
scratch paths. The binaries used for the extension and mesh test have
hash prefixes `deb9c5c1` and `418b1ae6`, respectively.
