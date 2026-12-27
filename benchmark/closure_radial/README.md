# Constant M3 retry and positronium radial moments

The probe compares a pair of headers against their versions in `22ea2be`.
Both binaries use the same gray solver objects, compiler and angular grid.
For the original experiment all other sources also came from `22ea2be`.
The probe is single-process and serial. It does not start a locality.

## Workloads

| Case | Unit | Input |
| --- | --- | --- |
| retry | cell | P2, mixed cubic moment 0.01, forced zero-slope retry |
| skew | cell | Same retry with mixed moment 0.03845007933160597, requiring a fit for the original center check |
| regular | cell | Nonconstant P2 control with no retry |
| radial | integral | All nine allowed continuum waves over six bound levels |
| dipole | dipole evaluation | Both allowed directions where applicable, including their interference |

The retry cases start each call with an energy curvature of 10⁶. The
center is negative through attempt 15. At attempt 16 the limiter sets the
higher modes to zero. This makes the 54 samples identical. The control
uses curvature 0.01. These timings measure cell preparation. They do not
project whole-simulation performance. Wall-clock savings depend on
the frequency of this retry. The WENO and beam boundary paths are separate.

Each radial sweep uses 131 momenta per level. The first four are zero,
10⁻³⁰, 0.001 and 0.005. The others solve the same photon energy relation
as the matching test at 127 points below the hard switch. The probe
bypasses the projection cache. It includes the Coulomb wave, moment seed
and normalization in every integral.

## Reproduce

From the repository root on a reserved worker with GCC and Python 3, run
the following commands. The scratch directory is fresh. The immutable
baseline supplies only the two headers under comparison.

```bash
set -euo pipefail
export TMPDIR=/var/tmp
root=$PWD
work=$(mktemp -d "$TMPDIR/closure_radial.XXXXXXXX")
mkdir "$work/base" "$work/trial"
git show 22ea2be:include/volume_radiation_dg.hpp > "$work/base/volume_radiation_dg.hpp"
git show 22ea2be:src/ps_radial.hpp > "$work/base/ps_radial.hpp"
flags=(-std=c++23 -DNDEBUG -O3 -march=native -fno-fast-math -ffp-contract=off
       -DOCTOII_M3_LATITUDES=64 -Iinclude -Isrc)
for f in m3_closure m3_slab; do
    g++ "${flags[@]}" -c "src/$f.cpp" -o "$work/$f.o"
done
for v in base trial; do
    g++ -I"$work/$v" "${flags[@]}" benchmark/closure_radial/probe.cpp \
        "$work/m3_closure.o" "$work/m3_slab.o" -o "$work/$v.probe"
    "$work/$v.probe" check > "$work/$v.bin"
    "$work/$v.probe" check | cmp - "$work/$v.bin"
done
cd "$work"
cmp base.bin trial.bin
python3 "$root/benchmark/closure_radial/pairs.py" 16 0.065 > pairs.csv
```

The binary check compares the changed cell, limiter flag, all packets,
all volume modes and traces. It includes both signs of skewness, a signed
zero, no trace, a boundary, the mean-only path, a partial retry, a regular
cell, vacuum and an inadmissible input. It also compares all three radial
outputs and the dipole rate and angular coefficient. The independent
quadrature references live in `tests/test_pairs.cpp` and
`tests/test_literature_radiation.cpp`.

The timing script calibrates the batch sizes once, alternates which binary
runs first in each pair and rotates the order of cases. The two retry
workloads can have different repetition counts to give the faster path
enough wall time. The other workloads use equal counts. Each invocation
warms up outside the clock. The output records call counts, elapsed
nanoseconds and hexadecimal checksums. Divide ns by count before taking
the ratio of baseline to trial in each pair. Report the median of these
ratios and the number of wins together with the individual medians.

## MrCharlie results, December 27, 2026

One Xeon Gold 5118 worker ran on logical CPU 17 with sibling 41 reserved.
GCC 13.3.0 used the strict flags above. Each time is the median per unit
over 16 paired batches. Speedup is the median of the 16 within-pair
ratios, so it can differ from the ratio of the two displayed times.
The [raw samples](pairs.csv) include the execution order and checksums.

| Workload | Baseline | Candidate | Paired speedup | Faster pairs |
| --- | ---: | ---: | ---: | ---: |
| M3 constant retry | 12.699 ms | 0.2370 ms | 53.64× | 16/16 |
| M3 skewed retry | 16.088 ms | 0.2952 ms | 54.48× | 16/16 |
| M3 ordinary control | 12.614 ms | 12.651 ms | 0.9997× | 6/16 |
| Radial integral | 2288.35 ns | 2283.38 ns | 1.0014× | 11/16 |
| Complete dipole | 3449.87 ns | 3443.14 ns | 1.0008× | 11/16 |

Only the forced M3 retries show a clear speedup. The ordinary control
was unchanged within the variation across pairs. For radial integrals,
paired ratios ranged from 0.957 to 1.029. For complete dipoles they
ranged from 0.868 to 1.161. We retained the shorter recurrence because
it removes an unused update, with no demonstrated wall-time benefit.

The limiter rejected the first 16 attempts with nonzero curvature. On its last
retry, one double-precision fit served all 54 quadrature points. The
more strongly skewed case also avoided a repeated fit for the center test.
The extended-precision recovery remains available after a failed fit.
The radial loop stops after the final two accumulated moments. Both
explicit FMAs and the order of all contributing terms are unchanged.

All 199,404 output bytes matched the baseline and repeated exactly
(SHA-256 `2bcd21d30da02e5b53e8b2f8a1700b3983b42240d00c721b2bf723b0bf63fd8a`).
Thirteen focused tests passed twice with each header set, including the
nine M3 tests, three literature radiation fixtures and the positronium
radial quadrature reference. These checks use the 64-latitude grid.
