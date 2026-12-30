# Production finiteness audit

This second pass covers every direct `isfinite(...)` occurrence in tracked
`include/` and `src/` files. The count includes multiple calls on the
same line, both qualified and unqualified. It excludes tests and benchmarks.
These are static source counts. A loop can execute one site many times, and
the compiler can eliminate or combine some checks.

[The inventory](sites.tsv) gives the argument and disposition of each
occurrence. Source locations refer to the two named commits. A suffix like
`.2` denotes the second call on that line. A dash marks an addition or
retirement between snapshots. A path before `#` records a move between files.
Run `python3 benchmark/fpe_audit/check.py` at the repository root with both
snapshots present to verify coverage.

| Decision | Original 51f470a6 | Before this pass 71146545 |
| --- | ---: | ---: |
| Still needed in Release | 986 | 1,008 |
| Moved to Debug in this pass | 109 | 115 |
| Already in Debug | 13 | 13 |
| Compile-time assertion | 0 | 1 |
| Retired by intervening dust changes | 3 | 0 |
| Total | 1,111 | 1,137 |

The original 13 earlier Debug sites include 12 from [the first pass](../fpe_cleanup.md)
and one existing guard in `include/real.hpp`. The second pass also covers
six new checks in `src/amr_planar_radiation.hpp`. It preserves the step
acceptance, rollback and restart decisions described in the inventory.

Counts understate work removed when the same validation was called more
than once. Grain energy lookup now reuses its interval, dust collisions
preflight before publishing, and MCFLD reuses the recoil velocity check
and the unchanged entropy tracer. Debug retains the consistency checks.

## Reproduction

Use two source trees containing the same inputs except for these changes.
Run the following from this benchmark directory. Set `BEFORE` and `AFTER`
to their absolute paths and `OUT` to a separate build directory.
On Sagan, put `OUT` under `/var/tmp` and set `TMPDIR=/var/tmp`.

```bash
set -eu
mkdir -p "$OUT"
for mode in before after debug; do
    root="$AFTER"
    flags="-O3 -DNDEBUG"
    if [ "$mode" = before ]; then root="$BEFORE"; fi
    if [ "$mode" = debug ]; then flags="-O1 -UNDEBUG"; fi
    g++ -std=c++23 $flags -march=native -fno-fast-math -ffp-contract=off \
        -fopenmp-simd -ffunction-sections -fdata-sections -Wl,--gc-sections \
        -pthread -I"$root/include" -I"$root/src" bench.cpp \
        "$root"/src/{constants,pn_exchange,lightcone_map}.cpp -o "$OUT/$mode"
    "$OUT/$mode"
done
python3 pairs.py "$OUT"
```

The harness checks invalid grain inputs in both builds and an invalid higher
moment in Debug. Timed work covers dust CFL speeds, tabulated grain internal
energy, light-cone projection and a nine-moment slab scattering solve. The
driver discards a warm-up pair, alternates execution order in twelve pairs
and requires matching hexadecimal checksums. Times exclude process startup
and input generation. The table reports median nanoseconds per call and
the percentage change between medians. The quartiles describe variability
in paired percentage changes.

## Measured results

MrCharlie, one thread pinned to CPU 16, GCC 13.3.0, baseline
`71146545` and candidate `c1a41c79`. Both sibling CPUs were idle during
the three-second preflight. No GPU workload was measured.

| Kernel | Before (ns) | After (ns) | Change | Paired change Q1 to Q3 | Faster pairs |
| --- | ---: | ---: | ---: | ---: | ---: |
| Dust CFL speed | 18.60 | 12.24 | −34.2% | −37.7% to −34.0% | 12/12 |
| Grain energy lookup | 23.48 | 15.49 | −34.0% | −34.9% to −33.3% | 12/12 |
| Light-cone projection | 58.83 | 58.16 | −1.1% | −2.6% to −1.0% | 10/12 |
| P8 scattering | 286.14 | 273.66 | −4.4% | −7.3% to −2.2% | 11/12 |

All hexadecimal sums matched across paired Release runs and a separate
Debug run. The grain lookup result includes reuse of the interval search.
The dust speed loop omits a redundant momentum test while retaining the
vacuum condition and the velocity check. The effects depend on the
frequency of each kernel in a simulation. The small light-cone change
is specific to this run.

The focused Abel, rotation and dust transport suites passed 30 of 30
tests in each build mode. Both modes covered all 65 edited production
files via host compilation or syntax checks and compilation of four CUDA
translation units for SM 6.1. The CUDA check used NVCC 12.0, C++17 and
GCC 8 as its host compiler. There was no device execution.
