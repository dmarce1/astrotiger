# RAMSES and Enzo CPU comparisons

Both sides run OctoII. The external codes provided the algorithmic references.

## Particle forces

[Teyssier (2002), §2.2.4](https://arxiv.org/pdf/astro-ph/0111367#page=5)
describes transferring acceleration with inverse cloud-in-cell (CIC) interpolation.
[RAMSES prepares corner addresses and weights](https://github.com/ramses-organisation/ramses/blob/2ed218ef0c5e95beb12327b539b030a66146a07e/pm/move_fine.f90#L425-L462)
and [uses them for all force components](https://github.com/ramses-organisation/ramses/blob/2ed218ef0c5e95beb12327b539b030a66146a07e/pm/move_fine.f90#L500-L508).

OctoII already calculates the six axis weights and indices once per particle.
Its original gather calls the scalar solver eight times. The trial passes that
same support to the full solver in one call and selects a centered difference
stencil once for all eight corners. It shares the finite differences with the
single-cell method. The second-, fourth- and sixth-order stencils still operate
on the potential, preserving the original memory cost. A separate force
mesh would require 24 extra bytes per 3D cell.
We found no exact precedent for this fused gather in the references.
The deposition and force loops still visit corners in the same order. Hermite
derivatives and generic fields such as slabs keep the scalar sampling path.
No reciprocal substitution, change of contraction settings, persistent
particle storage, HPX messages or CUDA changes are involved.

## Opacity lookup

[Bryan et al. (2014), §§6.1–6.2](https://arxiv.org/pdf/1307.2265#page=21)
describe Enzo's coupled chemistry and cooling. Its
[rate lookup](https://github.com/enzo-project/enzo-dev/blob/ff0939231ba3900ef579244f2084c6749da1e817/src/enzo/solve_rate_cool.F#L978-L1010)
derives an interval index from log temperature and reuses its interpolation
fraction for multiple rates. [Cannizzo, algorithm 8](https://arxiv.org/pdf/1506.08620#page=13)
uses a bucket index and an exact comparison to locate a value in a sorted array.

OctoII already indexes the OPAL grid arithmetically and shares one TOPS
cell between the two mass means. TOPS used separate binary searches for
its 39 density and 73 temperature coordinates. Each density node lies at
or just above the start of its own half-decade bin. Doubling the log density
before taking the floor avoids rounding a shifted input across a bin edge.
The stored node decides which side actually contains the argument.

Each temperature bin of width 1/64 decade contains at most one node.
A compile-time table maps each bin to its node or the next higher node.
One exact comparison completes the lower bound. The grid checks run at
compile time, and all clamping applies to the candidate index alone. The
original log values still determine both the snapping tolerance and
interpolation weights. The search preserves missing-cell errors, range
checks and the existing FMA for interpolation. The 326 one-byte entries
fit within the space saved by narrowing the two bounds and offset on each
temperature row. The generated table literals enforce representability.

## Results

Keep the single-call gather and both corrected lookup indices. On the
native build, five full particle steps improved from 37.32 to 20.63 ms
at second order and 49.32 to 31.68 ms at fourth order. Both won all 18
pairs. The single-cell controls moved very little, especially the strict
fourth-order case. The larger improvement is specific to gathering a
particle's eight forces.

The combined native opacity evaluation improved by a factor of 1.121
on unsorted states. With density already sorted, the gain fell to 1.048
and four pairs were slower. The density-only trial produced smaller gains
in every opacity workload. Its 1.013 ratio on sorted combined queries
leaves little headroom on that input order. No full radiation evolution
speedup is inferred from these lookups.

[Raw paired measurements](pairs.csv) were collected during an exclusive
CPU window on MrCharlie, 2026-12-27 11:15:37–11:16:02 CST. The process
was pinned to logical CPU 9. Sibling 33 was reserved and averaged 0.04%
busy. Aggregate CPU utilization was 0.46% in preflight and 2.30% during
the run. All five binary digests matched before and after the comparison.

The table gives median total milliseconds for the indicated call count.
Ratio is the median of **within-pair baseline time / candidate time**.
The driver alternated baseline-first and candidate-first for 18 rounds.
Counts and signatures agreed in every pair. The `density_` rows reuse
the native controls, with the density-only binary run after both other
variants on odd rounds and before them on even rounds.

| Case | Calls | Base ms | Trial ms | Ratio | Faster pairs |
|---|---:|---:|---:|---:|---:|
| `native_cell2` | 262144 | 2.699 | 2.650 | 1.018× | 16/18 |
| `native_cic2` | 131072 | 14.096 | 5.635 | 2.491× | 18/18 |
| `native_ordered2` | 131072 | 13.543 | 4.925 | 2.757× | 18/18 |
| `native_leapfrog2` | 5 | 37.320 | 20.633 | 1.813× | 18/18 |
| `native_cell4` | 262144 | 3.653 | 3.607 | 1.030× | 15/18 |
| `native_cic4` | 131072 | 18.010 | 8.758 | 2.059× | 18/18 |
| `native_ordered4` | 131072 | 17.280 | 7.761 | 2.225× | 18/18 |
| `native_leapfrog4` | 5 | 49.318 | 31.678 | 1.559× | 18/18 |
| `native_planck` | 131072 | 17.231 | 12.544 | 1.373× | 18/18 |
| `native_combined` | 131072 | 30.578 | 27.293 | 1.121× | 18/18 |
| `native_planck_sorted` | 131072 | 14.578 | 12.435 | 1.173× | 18/18 |
| `native_combined_sorted` | 131072 | 27.676 | 26.412 | 1.048× | 14/18 |
| `strict_cell2` | 262144 | 2.667 | 2.624 | 1.017× | 16/18 |
| `strict_cic2` | 131072 | 14.815 | 6.005 | 2.476× | 18/18 |
| `strict_ordered2` | 131072 | 14.090 | 5.335 | 2.640× | 18/18 |
| `strict_leapfrog2` | 5 | 37.822 | 22.287 | 1.699× | 18/18 |
| `strict_cell4` | 262144 | 3.630 | 3.623 | 1.002× | 12/18 |
| `strict_cic4` | 131072 | 18.434 | 10.050 | 1.846× | 18/18 |
| `strict_ordered4` | 131072 | 17.647 | 8.814 | 2.001× | 18/18 |
| `strict_leapfrog4` | 5 | 50.393 | 34.863 | 1.446× | 18/18 |
| `strict_planck` | 131072 | 17.046 | 12.499 | 1.364× | 18/18 |
| `strict_combined` | 131072 | 30.823 | 27.180 | 1.134× | 18/18 |
| `strict_planck_sorted` | 131072 | 14.722 | 12.327 | 1.195× | 18/18 |
| `strict_combined_sorted` | 131072 | 28.022 | 26.262 | 1.070× | 18/18 |
| `density_planck` | 131072 | 17.231 | 15.461 | 1.109× | 18/18 |
| `density_combined` | 131072 | 30.578 | 29.105 | 1.052× | 16/18 |
| `density_planck_sorted` | 131072 | 14.578 | 14.290 | 1.022× | 16/18 |
| `density_combined_sorted` | 131072 | 27.676 | 27.344 | 1.013× | 17/18 |

## Verification and footprint

MrCharlie, Intel Xeon Gold 5118, GCC 13.3.0, one CPU. The frozen comparison
used `97aefb0a550180f5ec6892cf89a819b086894a17` and the candidate patch.
Each build produced **18,478,716 identical bytes** against its corresponding
control on two runs. The density-only variant also matched in the native
build. After the box and cosmology updates in `22ea2be`, we rebuilt
gravity, multipoles and cosmology and compared the full output again.
The integrated results agreed within each setting. The earlier binaries
were kept separately for timing. At `543dfd9` the only further change
among the 93 compiler inputs was `radiation_exchange.hpp`. We rebuilt
the affected radiation unit and reran both suites in both settings,
including the added smooth FMM regression on both sides.

The standalone suites in `test_dark_matter.cpp`, `test_opal.cpp`,
`test_gravity.cpp` and `test_hermite_multipole.cpp` exercise seam wrapping,
force symmetry, momentum conservation, Friedmann restart and mismatch
rejection, invalid input, table holes, thermal exchange and gravity.
Both sides passed all 62 strict tests. With GCC's native contraction
defaults both passed 60 of 62. `Gravity.SimdRedBlackCyclesMatchScalar`
and `Gravity.SimdSmootherMatchesScalar` require exact agreement between
different smoother implementations. The two failure reports were identical
after removing test durations (5,126 bytes per build). The existing
thresholds remain unchanged. A new case checks periodic seams against
per-corner forces, including sixth-order smooth FMM in the final combined
run. Another checks the distinction between nominal and printed
half-decades, hole rejection and end snapping. No optional FFTW, James,
CUDA or distributed configuration was measured.

With eight corners, the full scalar gather goes from eight solver calls
to one and retains 24 differences for order two, 48 for order four and
72 for order six. TOPS replaces two binary searches with one correction
comparison per axis. The temperature metadata shrinks from 1,752 to
1,168 bytes, and the index occupies 326 bytes, saving 258 bytes in all.
The density path adds no table. GCC reports 32 bytes for the TOPS cell
stack frame on both sides. The particle kick and drift frames change
from 336 and 352 bytes to 208 and 240 bytes, respectively. The new
interpolator uses 176 bytes versus 96 for the old single-cell call.
The balance helper changes from 864 to 832 bytes. These are individual
frame sizes. In the native executable the sum of
text and read-only data grows by 72 bytes (212 strict). Process peak
resident size for the correctness driver was 11,520 KiB in all four
frozen builds. No dynamic instruction counters were collected. These
local CPU changes introduce zero additional network bytes or messages.

## Reproduction

Build the same [driver](probe.cpp) against each source tree. For example,
from each tree, with `driver` set to the same absolute path and `out` to
a different output directory for each revision, use Bash and GCC as follows.

```bash
export TMPDIR=/var/tmp
mkdir -p "$out"
# Use the probe's coordinate grid even when comparing a pre-library checkout.
grid="$(dirname "$driver")/../../data"
tables=("$grid/tops/grid.cpp")
if [[ -d data/opal ]]; then
    cmake -S data -B "$out/data-build" -DCMAKE_BUILD_TYPE=Release
    cmake --build "$out/data-build" --target opal_data tops_data
    tables=("$out/data-build/libopal_data.a" "$out/data-build/libtops_data.a")
fi
g++ -std=c++23 -O3 -DNDEBUG -march=native -pthread -Iinclude -Isrc -I"$grid" \
  "$driver" src/{gravity,gravity_multipole,gravity_fmm,constants,cosmology,dark_matter,opal}.cpp \
  "${tables[@]}" -o "$out/probe"
"$out/probe" --check > "$out/data"
```

For the strict comparison add `-fno-fast-math -ffp-contract=off` to both
builds. Compare `data` using `cmp` within each setting. The output includes
the three force components at 8,192 positions for periodic 8³ and 32³ meshes
(orders 2 and 4), smooth FMM and Hermite on 8³, five synchronized steps per
order with positions, momenta, mass, clock, scale factor, residual and
potential energy, and all three opacities at 131,072 states. It also probes
the Cartesian product of TOPS nodes at three compositions, perturbing each
axis separately by ±2 and ±4 × 10⁻¹² dex. It includes nominal half-decades,
temperature bin edges and finite arguments far outside the table. Negative
markers with exception messages identify rejected samples.

On an isolated physical core, alternate `--time` between the two binaries.
Each emits the case, call count, total nanoseconds and a hexadecimal
signature. Check the call count and signature before comparing times.
The driver excludes initialization, sorting and the initial solve. The
single-cell control sweeps 32³ eight times. CIC gathers sample 131,072
particles on 32³, in generated order and after sorting by cell. Leapfrog
advances 16,384 unequal masses for five steps on 16³ with an expanding
background. The Planck and combined opacity cases sample the same 131,072
states in generated order and sorted by density. The combined path includes
unit conversions, the OPAL mean and capped electron scattering.

For the density-only comparison keep the original three integer row
members and the temperature `std::ranges::lower_bound` search, adding
only the density lower bound and the revised `topsBracket` interface.
Use `--tables` to run only the four opacity cases. The primary comparison
uses the full candidate and the unchanged reference.
