# Distributed MHD owner scheduling

This experiment compares three launch paths at local AstroTiger revision
`3bf932c37acb418f1a4a03a3391f8681ec3a0f91`. It targets CPU patch interiors.
One HPX locality drives the mesh. Every active peer receives exactly one
request per stage and returns one reply. The console still owns all
interfaces, flux corrections, constrained transport (CT) synchronization,
admissibility and rollback.

## Decision

Keep the existing scheduling path. At three localities, early dispatch
reduced median paired whole-problem times in all three cases. Only the
3D GLM interval excluded zero, and the corresponding patch-phase interval
included zero. At two localities, early dispatch increased the 3D CT
whole-problem time in 11 of 12 trials. Consuming ready replies reduced
the patch time for 3D CT at three localities, but its whole-problem
interval still included zero. No workload showed clear reductions in
both the patch phase and the whole problem against control. Neither
change consistently reduced peak console memory.

These are measurements of the pinned source, before changes to the
floating-point build flags and the number of evolved modes in WENO.
The results support keeping both variants as experiments. A dispatch
rule gated on the number of active peers would need its own measurement.

## MrCharlie comparison

The exclusive run on December 27, 2026 used GCC 13.3 Release builds on a
dual-socket Intel Xeon Gold 5118. CPU IDs 6, 8 and 10 are different cores
on socket zero, with siblings 30, 32 and 34 reserved. The two-site runs
used CPUs 6 and 8. Each locality had one HPX worker. Before timing, all
four one-second host samples showed 100% idle, with at least 99.5% idle
on each reserved logical CPU over the sampling interval. No GPU was used.
The tests exercise multiple processes on one host. Network performance
across different machines was outside this comparison.

The frozen cases use synchronized Orszag–Tang on a base width of 32
with RK, and subcycled Alfvén waves on a base width of 8 with ADER.
Every case completed one warm-up and 12 interleaved triples, for 216
measured runs and 18 warm-ups. All variants matched on diagnostics, stage
count, remote cells, logical bytes and buffers for every workload.

The table gives the median paired change in percent. Each pair of
columns gives the time in patch terms and then the whole problem.
Negative values indicate less time.

| Sites | Case | Early terms vs control | Early problem vs control | Ready terms vs control | Ready problem vs control | Ready terms vs early | Ready problem vs early |
|---:|---|---:|---:|---:|---:|---:|---:|
| 2 | 2D CT RK | −2.14 | −0.84 | −0.21 | −0.09 | +3.58 | +1.16 |
| 2 | 3D GLM ADER | +1.82 | −1.44 | +3.45 | +4.26 | +1.43 | +1.92 |
| 2 | 3D CT ADER | +4.56 | +1.33 | −1.19 | −1.20 | −1.97 | −1.69 |
| 3 | 2D CT RK | +0.16 | −1.00 | +2.24 | +0.59 | +2.10 | +0.94 |
| 3 | 3D GLM ADER | −1.24 | −3.27 | −0.89 | −1.08 | +2.72 | +3.54 |
| 3 | 3D CT ADER | −4.41 | −2.78 | −4.28 | −2.21 | −1.49 | −0.23 |

For early dispatch on 3D GLM at three sites, the individual whole-problem
interval was [−7.59%, −0.21%] and the patch interval was [−10.00%, +1.05%].
For ready unpack on 3D CT at three sites the patch interval was
[−7.74%, −0.99%] and the whole-problem interval was [−4.50%, +0.58%].
For early dispatch on 3D CT at two sites the whole-problem interval
was [+0.38%, +5.03%]. See [the timing method](#timing-method) for the
interpretation of these intervals.

Peak console RSS is the largest measured high-water mark after warm-up.
Each row reports traffic per complete solve, shared by all variants.

| Sites | Case | Stages | Bytes | Buffers | Remote cells | Control KiB | Early KiB | Ready KiB |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 2 | 2D CT RK | 4 | 1893376 | 8 | 4352 | 54912 | 54912 | 55220 |
| 2 | 3D GLM ADER | 2 | 450032 | 4 | 312 | 54144 | 54144 | 54416 |
| 2 | 3D CT ADER | 2 | 1851488 | 4 | 560 | 56748 | 56824 | 56832 |
| 3 | 2D CT RK | 4 | 2526992 | 16 | 5808 | 54912 | 54912 | 55288 |
| 3 | 3D GLM ADER | 2 | 600128 | 8 | 416 | 54144 | 54144 | 54144 |
| 3 | 3D CT ADER | 2 | 2486368 | 8 | 752 | 56956 | 56832 | 57216 |

[Two-site samples](sites2.csv), [three-site samples](sites3.csv) and
[paired summaries](summary.csv) retain the absolute timings, counts,
memory, changes and intervals. [Binary hashes](binaries.sha256) identify
the three measured executables. [Verification](verification.csv) and
[fault results](faults.txt) come from separate correctness runs.

## Prior work

[Marcello et al.](https://arxiv.org/abs/2101.08226) describe overlapping
communication with work in OctoTiger. Its
[child multipole continuations](https://github.com/STEllAR-GROUP/octotiger/blob/623bf699f/src/node_server.cpp#L616-L639)
fill disjoint parts of an output array before a join.
[CosmicTiger's transpose](https://github.com/dmarce1/cosmictiger/blob/52e94b5cb/src/cosmology/fft.cpp#L692-L730)
launches individual reads and unpacks each ready box. Its
[staging code](https://github.com/dmarce1/cosmictiger/blob/52e94b5cb/src/gravity/global_fmm/gpu_staging.cpp#L254-L328)
keeps a shared predecessor during continuation attachment and waits outside
the exception handler on failure.

## Variants and dependencies

* **control** packs all jobs, launches in owner order, performs local work,
  joins and unpacks the complete reply table.
* **early** chains the active remote patches in ascending layout order per
  owner, reserves exact vector sizes and sends each finished job before
  packing the next. It retains the complete replies through the join.
  Relative to control this measures the index and traversal changes along
  with the earlier launches. Two localities have no second request to overlap.
* **ready** uses the same indexing and launch order as early. Its synchronous
  HPX continuations unpack replies directly into each owner's disjoint
  residual and electric-field arrays. Only completion sizes go into the
  final traffic accounting. Comparing ready with early isolates this change.

A waiting CT parent sends its frozen potential and partial residual before
its owner can reply. A skin prediction uses the original fields and writes
only the predictor storage. Other packs touch different patches, and local
interior work owns separate residuals. No outer vector changes size while
a reply can arrive. All continuations are drained before the interface
loop, retry or exception propagation. Empty replies request a physical
retry. A hard error during the join takes priority. An attachment failure
is saved before waiting on its shared predecessor outside the catch block.

## Verification

The focused executable links the production main, options, MHD driver,
MHD kernels, HPX actions, parallel loops, restart and output, with the catalog
restricted to Alfvén waves in two and three dimensions and Orszag–Tang.
Checks ran separately from exclusive timings on MrCharlie. The project
HPX-only guard and seven focused tests passed. At each of two and three
localities the existing checkpoint tool compared 18 cases plus four
restart continuations in all three builds. All 132 runs matched serial
checkpoints byte for byte at the dataset and attribute level. The candidates
also matched the distributed control. Diagnostics, remote cell counts,
request and response bytes and buffer counts agreed. The cases cover RK,
ADER, CT, GLM, synchronized and subcycled stepping, and both supported
two-dimensional polynomial orders.

A separate test-only launcher delays owner 1, exercises an idle peer, an
out-of-range launch after prior sends, attachment failure, local and remote
exceptions, an unpack exception, empty replies and truncated data. With
three sites the later peer unpacked first. Injecting negative density into
the first remote 2D CT patch on the second ADER tick triggered a retry.
The modes and potentials matched a serial step at `dt=5e-6` bit for bit.
The two attempts exchanged 8 buffers on two sites and 16 on three.

## Storage and traffic

The following counts describe the largest stage of each frozen workload.
Requests include shape vectors but exclude the 64-byte logical header per
active peer. Reply columns are double-vector bytes. The last two columns
include the new patch links and batch records, then the pending handle
array. Counts exclude transport framing, allocator slack and HPX internal
shared states. Those contribute to process memory.

| Workload | Sites | Waiting cells | All requests | Largest request | All replies | Largest reply | Index + batches | Handles |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 2D CT RK | 2 | 0 | 238272 | 238272 | 235008 | 235008 | 2224 | 16 |
| 2D CT RK | 3 | 0 | 317988 | 159432 | 313632 | 157248 | 2248 | 24 |
| 3D GLM ADER | 2 | 0 | 202160 | 202160 | 201600 | 201600 | 332 | 16 |
| 3D GLM ADER | 3 | 0 | 271472 | 138624 | 270720 | 138240 | 356 | 24 |
| 3D CT ADER | 2 | 280 | 547120 | 547120 | 434560 | 434560 | 332 | 16 |
| 3D CT ADER | 3 | 376 | 734704 | 375168 | 583552 | 297984 | 356 | 24 |

With P patches and S localities the candidate allocates 4P bytes for links,
24S for batches and 8S for future handles. The live job object is 112 bytes.
Early also keeps a 24S reply vector table. Control uses 112S bytes for the
job table, 8S for sizes, 24S for the reply table and 8S for pending handles.
Ready removes the retained table of replies, but HPX can still own several
payloads simultaneously. On the busiest three-site CT tick, requests can
therefore account for 734832 logical bytes including headers and replies
another 583552. A smaller packing buffer alone cannot establish a reduction
in peak RSS.

## Reproduction

From the repository root, process the two supplied sample files without
rebuilding or rerunning the solver.

```bash
cd benchmark/hpx_mhd
python3 summarize.py sites2.csv sites3.csv | cmp - summary.csv
cd ../..
```

Use an installed HPX with the same parcelport and launch support. Set
`HPX_DIR`, `HPX_RUN` (the executable hpxrun.py path), and if needed
`GTEST_SOURCE`. From a clone containing the pinned commit run the following
inside an appropriate CPU allocation. The script creates a fresh source
copy and applies the recorded variants there.

```bash
bash benchmark/hpx_mhd/reproduce.sh "$scratch/study"
cd "$scratch/study/src"
export HPX_LAUNCH="$PWD/benchmark/hpx_mhd/launch.py"
for SITES in 2 3; do
    export SITES
    bash benchmark/hpx_mhd/run.sh check
done
```

## Timing method

Use a quiet host, one physical core per HPX locality and an allocation that
excludes their SMT siblings. Within the same study tree, choose three
distinct allowed CPU IDs on one socket for `CPU_A`, `CPU_B` and `CPU_C`.
Set them to the actual reservation. The launcher pins each process to a
different core before HPX starts. It does not enforce a fixed rank order.

```bash
export REPEATS=12
for SITES in 3 2; do
    export SITES
    export MHD_PIN_WORKERS="$CPU_A,$CPU_B"
    if [[ $SITES == 3 ]]; then
        export MHD_PIN_WORKERS="$CPU_A,$CPU_B,$CPU_C"
    fi
    taskset -c "$MHD_PIN_WORKERS" bash benchmark/hpx_mhd/run.sh time > "sites$SITES.csv"
done
python3 benchmark/hpx_mhd/summarize.py sites2.csv sites3.csv > summary.csv
```

The study uses the same two clock reads around each distributed
`patchTerms` call in every build. `terms_s` sums this phase across stages,
including communication, local interiors, prediction and unpacking.
`problem_s` is the driver time inside `problems::run`, excluding process
launch. `console_kib` is the console process high-water RSS in KiB,
including runtime allocations and excluding separate peer processes.

Following [Hoefler and Belli](https://htor.inf.ethz.ch/publications/index.php?pub=222),
the CSVs retain individual measurements and their order. For each problem
and locality count, discard the warm-up triple (`rep=-1`), rotate the three
variants and reverse direction every three triples. Compare the paired
ratios as `100 * (candidate / reference - 1)`. Negative values indicate a
reduction. The marginal medians in `summary.csv` need not give the median
of paired ratios. With twelve observations the third and tenth ordered
changes give a 96.14% interval for the population median assuming independent
continuous measurements. These are unadjusted intervals for individual
contrasts. Repeated trials on a single machine can share noise, and
multiple comparisons increase the chance of an apparently favorable result.
