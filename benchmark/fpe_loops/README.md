# Production loop checks

The [inventory](sites.tsv) follows the 345 production-loop occurrences from
the 986 retained sites on `05e27e4c`. An ID identifies a source occurrence.
Multiple calls on one line have distinct ordinals. Counts are independent of
the number of cells, packet events, retries, SIMD lanes or compiler optimizations.
Run `python3 benchmark/fpe_loops/check.py` from a checkout with that commit.

| Decision | Sites | Effect in optimized builds |
| --- | ---: | --- |
| Hoist or reuse | 45 | Check shared inputs before a sweep, reuse a result, or rely on an earlier acceptance check. |
| Debug | 8 | Drop a redundant diagnostic on the internal path. Public callers still validate arbitrary inputs. |
| Keep | 292 | A local value can change a decision. See the individual reason for each site. |

For example, a fixed M1 slab checks all seven scalar inputs before the cell
loop. A moving Cartesian medium shares the stage duration, light ratio, gas
index and molecular weight. Its density and opacities can change in every
cell. The solver checks those quantities locally. Both paths retain the cone,
heat and recovery decisions. GR transport constructs a broadcast frame once
per sweep, and still validates distinct metrics separately. The GR spectral
grid is checked before the redshift loop. The two Newton residual checks and
four M1 cone checks originally in `src/radiation.cpp` now live in
`src/cuda_radiation_exchange_detail.hpp`.

## Reproduce the CPU measurements

Use a clean before tree, an after tree with these changes and a separate
empty output directory. The same harness in the after tree builds both
versions. Use one fixed CPU for both versions and keep its SMT sibling idle.
Set `CPLUS_INCLUDE_PATH` for external project headers, including mathlib and
HPX if required by the checkout. Use a new output directory for each change
of inputs or flags. The build script reuses existing objects.

```bash
export TMPDIR=/var/tmp OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd "$AFTER/benchmark/fpe_loops"
for side in before after debug; do
    tree=$AFTER
    if [ "$side" = before ]; then tree=$BEFORE; fi
    for kernel in gray moment gr mc abel; do
        bash build.sh "$tree" "$OUT/$side" "$kernel" "$side"
        "$OUT/$side/$kernel" 256 | cut -d' ' -f2 > "$OUT/$side/$kernel.sum"
    done
done
for kernel in gray moment gr mc abel; do
    cmp "$OUT/before/$kernel.sum" "$OUT/after/$kernel.sum"
    cmp "$OUT/after/$kernel.sum" "$OUT/debug/$kernel.sum"
done
python3 pairs.py "$OUT" 14 gray=180000 moment=60000 gr=21504 mc=420000 abel=3800
```

The timer encloses the kernel driver including per-sweep setup. Each process
prints the duration and a hexadecimal checksum. After a warm-up per binary,
the runner alternates which binary goes first. Every timed checksum must equal
the first one for the same kernel and count. The reported change is the median
of the paired percentages, so it can differ from the ratio of the two medians.
Negative changes mean less time. These are CPU kernel timings. The matrix
does not measure whole simulations, multi-locality scaling or GPU speed.

## Paired results on MrCharlie

[Raw pairs](pairs.tsv) compare the kernel inputs at `8bfccb4b` and `a2c42dbb`
on one Xeon Gold 5118 core. The time columns are medians in ns per driver
iteration. Quartiles use linear interpolation. The last two columns show
median percentage changes split by run order.

| Workload | Before | After | Q1 | Median | Q3 | Faster pairs | Before first | After first |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Moving M1 elastic scatter | 370.110 | 355.000 | −9.68% | −4.02% | −3.78% | 13/14 | −9.47% | −4.01% |
| M2 zero-diagonal rate | 590.484 | 571.715 | −3.48% | −2.78% | −2.09% | 13/14 | −3.31% | −2.75% |
| GR gray and three-band M1, broadcast frame | 2278.569 | 1906.835 | −21.48% | −16.18% | −15.30% | 14/14 | −16.48% | −15.87% |
| MCFLD packet flight and Cartesian face | 51.027 | 47.694 | −6.44% | −6.02% | −5.93% | 14/14 | −6.29% | −5.97% |
| Abel alternating networks | 4395.336 | 4287.950 | −2.95% | −2.47% | −2.08% | 13/14 | −2.29% | −2.56% |

All 140 timed checksums matched within each workload. The size of the M1
improvement varied with run order. The short 256-iteration checks also
agreed across both optimized versions and the updated Debug version.

The correctness comparison used GCC 13.3 with C++23, native instructions,
strict floating point and contraction disabled. The static audit covers 345
sites. The focused suites passed 251 tests at `-O3 -DNDEBUG` and 252 at
`-O1 -UNDEBUG`. The GR suite has an additional Debug test. Nuclear code and
the volume sweep callers were compile-checked. The four CUDA translation
units for FLD and Euler were compiled in both modes for sm_61. No CUDA
runtime or end-to-end performance result is inferred from those builds.
