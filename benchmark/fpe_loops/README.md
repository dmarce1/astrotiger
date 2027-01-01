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

## Targeted follow-up on MrCharlie

Of the 45 sites marked for reuse, 19 still ran inside some loops with
shared inputs. This pass extends those hoists to the remaining callers.
The inventory still counts 45 distinct sites.

| Original IDs | Reuse in Release | Checks kept local |
| --- | --- | --- |
| 682, 684–686, 932–935 | One gray stage per moving slab sweep in six drivers | Local density and opacities |
| 683, 687–688, 936–938 | One M1 or moment step per fixed-density Cartesian trial | Gas admissibility and the variable-density hydro path |
| 496 | One opacity pair per coupled GR stage on CPU and during CUDA host packing | Individual thermal states and arbitrary materials |
| 865, 866, 868 | Common equation of state and light ratio per GR spectral sweep | Cell density and lapse-scaled trial duration, including retries |
| 189 | Face normal checked before sampling outgoing packets | Arbitrary input normals and Debug checks |

The higher-order DG lepton predictor still rejects inadmissible bins before
the solve. The exchange reuses that decision until the bins change. Public
calls still validate inputs, and projection can still reject the step. Gray GR pair
transport now rejects inadmissible M1 trials even at zero pair abundance.
Serial hybrid packet transport uses the layer as it stood on entry, so
callbacks can safely prepare the next step.

The slab cases vary density with elastic scattering. The fixed M1 case
holds density and opacity fixed and varies radiation energy. Each emission
iteration draws 16 outgoing packets. Each opacity iteration validates and
visits 32 materials. The spectral case evaluates the two-band GR collision
rate for one cell. The lepton case advances eight second-order DG cells
through streaming and collisions with four radiation groups.

Use the same harness from the updated tree for both source trees. Start
with an empty output directory, set `HPX_ROOT` to the HPX 2 installation
and set `BEFORE` to a checkout of `eec3e0ea`. Use a single fixed CPU for
the comparison and leave its SMT sibling idle.

```bash
set -euo pipefail
export TMPDIR=/var/tmp OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export CXX=g++-13
export CPLUS_INCLUDE_PATH="$HPX_ROOT/include" LIBRARY_PATH="$HPX_ROOT/lib"
export LD_LIBRARY_PATH="$HPX_ROOT/lib" APEX_DISABLE=1 HWLOC_COMPONENTS=linux,stop
export APEX_PIN_APEX_THREADS=0 OCTOII_CUDA=0 CUDA_VISIBLE_DEVICES=""
export UCX_VFS_ENABLE=n UCX_VFS_THREAD_AFFINITY=y HFI_NO_CPUAFFINITY=1
cd "$AFTER/benchmark/fpe_loops"
for side in before after debug; do
    tree=$AFTER
    if [ "$side" = before ]; then tree=$BEFORE; fi
    bash build.sh "$tree" "$OUT/$side" sweeps "$side"
    for case in slab1 slab2 slab3 fixed emission opacity spectral lepton; do
        "$OUT/$side/$case" 16 | cut -d' ' -f2 > "$OUT/$side/$case.sum"
        cmp "$OUT/before/$case.sum" "$OUT/$side/$case.sum"
    done
done

python3 pairs.py "$OUT" 12 slab1=180000 slab2=30000 slab3=18000 fixed=180000 emission=36000 opacity=14000
python3 pairs.py "$OUT" 12 spectral=8 lepton=4
```

### Results on one Xeon Gold 5118 core

[Raw timing pairs](sweep_pairs.tsv) use the same GCC 13.3 settings as above,
with the after sources based on `e295c710`. The tested inputs for these
workloads were unchanged between `eec3e0ea` and `e295c710`. The two
executables used CPU 22. Its SMT sibling was reserved during measurement.
Other cores remained available for concurrent work. Each new process
times the kernel driver, excluding program startup. Times are median
nanoseconds per iteration. Changes are paired percentages, with negative
values indicating less time.

| Workload | Before | After | Q1 | Median | Q3 | Faster pairs | Before first | After first |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Moving M1 | 444.095 | 444.419 | −0.06% | +0.08% | +0.09% | 5/12 | +0.02% | +0.08% |
| Moving M2 | 2360.121 | 2351.627 | −0.54% | −0.40% | −0.23% | 12/12 | −0.41% | −0.37% |
| Moving M3 | 6238.095 | 6273.901 | +0.33% | +0.55% | +0.76% | 2/12 | +0.63% | +0.53% |
| Fixed-density M1 | 423.255 | 416.582 | −1.79% | −1.60% | −1.46% | 12/12 | −1.60% | −1.60% |
| MCFLD emission, 16 packets | 3061.544 | 3033.191 | −1.42% | −1.05% | −0.67% | 10/12 | −1.06% | −0.95% |
| GR opacity, 32 points | 4709.031 | 4669.894 | −2.01% | −1.07% | +0.76% | 8/12 | −0.24% | −2.23% |
| GR spectral rate | 29129809.250 | 29152028.562 | −0.26% | +0.24% | +0.41% | 4/12 | +0.31% | +0.01% |
| DG lepton step, eight cells | 18543818.625 | 18687715.375 | +0.24% | +0.36% | +1.15% | 2/12 | +0.59% | +0.36% |

The first run reached the time limit after the six shorter workloads and
four complete pairs at 512 GR spectral evaluations. Their separate median
change was −0.88%. Those four pairs appear at the end of the data file.
The table uses 12 fresh pairs of eight spectral evaluations and 12 pairs
of four DG steps. The spectral timings were sensitive to batch size. The
two batches use the same executables and are reported separately.

All 100 completed pairs matched their respective warm-up checksums.
Fixed-density M1 and moving M2 took less time in every pair. Moving M3
and the DG lepton step took more time in ten of twelve pairs. The
opacity result varied by run order. These are kernel-level measurements
with concurrent work on other cores.

All eight 16-iteration checksums matched across both Release builds and
the updated Debug build. The focused suites passed 208 tests in Release
and 209 in Debug, including nine MCFLD P1 tests in each. The single-domain
GR parallel checks passed in both modes. These include rejecting a gray
pair trial with negative energy and retrying with a shorter step. The
serial tests also cover callbacks changing the caller's material layer.
The driver and CUDA host packing code passed compile checks. This study
does not measure GPU or multi-locality execution.
