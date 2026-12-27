# Grouping CUDA hydro face directions

We use a 128 KiB limit on additional face storage for local 2D Euler
batches. This groups up to 1,092 cells. The six largest cases, one per
integrator and mesh type, use the original number of launches and serve
as controls. The other 18 cases test the change. Results compare four
complete steps, including setup, against `3ac1dda` with the same host
source and the previous device code. The only source change in the
timed candidate is `src/cuda_hydro.cu` from `10b520e`.

## What we measured

Every grouped case was faster in both run orders on each GPU. The
P400 change is small relative to host variation. The largest A100 gain
was on 64 cells with uniform SSPRK3 (1.13785×).

| GPU | 18 grouped sizes | Six serial controls | All 24 | All 24 vs `de832a8` |
|---|---:|---:|---:|---:|
| MrCharlie P400 | 1.00475× | 1.00178× | 1.00446× | 1.00624× |
| Queen Bee A100 | 1.05079× | 0.99983× | 1.03974× | 1.10277× |

Ratios are medians across sizes. Across the grouped sizes, the
median change in reference CPU time was +0.38% on the P400 host and
+0.42% on the A100 host. Of the serial controls, two on the P400
and three on the A100 had a ratio below one. The worst was uniform
ADER at 4,096 cells on the A100 (0.99147×). The two passes had
identical logical work counts across builds. Maximum scaled error
against the CPU was 1.11e-15 or less. This checks agreement within
tolerance, without claiming bitwise equality across builds.

MrCharlie ran CUDA 12.0 on CPU 21 (sibling idle) with GCC 13.3.
Queen Bee job 1292047 ran CUDA 12.9 on CPU 0 with GCC 13.2 and
an A100 PCIe 80 GB. Both CPU builds had eight native double lanes.
The P400 timing window was exclusive. The GPU suite passed natively
and under Compute Sanitizer on both the integrated MrCharlie build
(65 tests) and the pinned Queen Bee build (64 tests). The former
also passed the HPX-only check and all 398 problem tests.

[Results with the 128 KiB limit](bounded.csv) give per-pass GPU and CPU
times, speeds, transfer counts, work counts and peak bytes. Order 1 runs
`de832a8`, `3ac1dda`, then the candidate. Order 2 reverses this sequence.
Each comparison against `de832a8` includes earlier subcycle changes.
The local hydro face grouping alone saves no host transfers.

| Mesh and clock | SSPRK3 launches | ADER launches | Largest observed extra peak |
|---|---:|---:|---:|
| Uniform | 118 → 94 | 28 → 20 | 120 KiB |
| Synchronized AMR | 131 → 107 | 39 → 31 | 75 KiB |
| Subcycled AMR | 279 → 231 | 87 → 71 | 0 |

These counts apply to the grouped sizes. Each additional plane costs
120 bytes per cell. The solver allocates it before the first direction
is selected. A small partitioned or mass-recording batch can reserve
that plane without using it. In subcycling the larger endpoint packet
reuses the same storage. For SSPRK3 the summary occasionally has to
move past the face planes. That increased device-to-device copies from
36 to 40, by up to 83,968 bytes per four steps. ADER needed no extra copy.

## Why limit the size

[The initial 512 KiB trial](wide.csv) grouped all 24 cases. MrCharlie's
P400 median speed ratio was 1.00526×, with all 24 faster in both passes.
Queen Bee's A100 PCIe median was 1.03754×, with 21 faster in both passes.
The largest uniform ADER and synchronized AMR ADER cases lost in both
orders on the A100 (0.99336× and 0.99408×). Synchronized SSPRK3 at 1,440
cells varied from 0.95197× to 1.00732×. Peak storage grew by up to
480 KiB. We chose the smaller cap using those measurements, then repeated
the comparison. This also gives up a small gain for large subcycled cases.
No 3D speed measurement was made, so 3D keeps the existing path.
To reconstruct the wide trial, remove the `D == 2` condition in
`grouped_` and replace `(128 * 1024) / sizeof(Face<D, sr>)` with
`(512 * 1024) / ((D - 1) * sizeof(Face<D, sr>))`.

## Method

[Daiß et al.](https://arxiv.org/abs/2210.06438) aggregate fine-grained GPU work in
Octo-Tiger. At upstream revision `623bf699f`, see
`src/unitiger/hydro_impl/hydro_cuda_interface.cpp` lines 109–159 and
220–333 and the block indexing in `flux_cuda_kernel.cpp`. The AstroTiger
batch already spans patches. Its independent work at this point is the
set of coordinate directions. The experiment assigns each direction a
separate plane in a single face launch. One lift kernel then visits axes
in their original order, with one writer per modal coefficient. The
mortars still follow the same-level faces. This keeps completion and retry
points intact. Other approaches in Octo-Tiger include
[overlapping work with communication](https://arxiv.org/abs/2101.08226)
and [representing device completion as HPX tasks](https://arxiv.org/abs/2303.08058).

We ran four 2D order-three Euler steps with HLLC fluxes. Uniform meshes use
widths 8, 16, 32 and 64. Mixed meshes refine half of a periodic square once
and have 5n²/2 cells for n = 8, 12, 16 and 24. The fine half takes two
updates per coarse step in the subcycled run. A fresh solver cache for
each sample includes topology setup, initial upload, transfers, limiter,
clock management and synchronization in the measurement. Each build
checks modal results against its own CPU path and asserts that GPU
limiting and the appropriate interface work ran.

The two passes visited the same builds in opposite orders. Each pass
alternated a single pinned SIMD thread and one GPU for nine samples after
warmup, or five when the slower warmup exceeded 100 ms. A ratio above
one means a faster grouped run. For each pass divide the reference GPU
median by the grouped GPU median, then take the median of the two ratios
for each size. Small differences can fall within run-to-run variation.
The measurements cover a single GPU. There are no inter-locality messages.

The separately linked probe wraps successful CUDA runtime submissions,
explicit device copies and allocator requests during the first GPU
sequence. The peak counts simultaneously live requested allocation bytes.
Driver and runtime overhead are excluded. The timing binary uses the same
solver objects without interception. Host byte and call counts come from
the solver transfer counters. No CUDA graph replay was used.

## Reproduction

Use a scratch directory and the site environment for MrCharlie or Queen Bee.
Set `repo` to the repository root and `cpu` to one reserved logical CPU.
Set `JOBS` to the available build slots. The driver reads the site CUDA,
HPX, HDF5 and Silo settings for Slurm jobs. Its other defaults match
MrCharlie. The standalone benchmark contains the hydro cases and timing
logic extracted from the full CUDA study.

```bash
plan="$repo/benchmark/cuda_hydro"
for id in de832a8 3ac1dda; do
    mkdir "$id"
    git -C "$repo" archive "$id" include src | tar -xf - -C "$id"
    bash "$plan/run.sh" build "$id" "$id"
done
cp -a 3ac1dda bounded
git -C "$repo" show 10b520e:src/cuda_hydro.cu >bounded/src/cuda_hydro.cu
bash "$plan/run.sh" build bounded bounded
bash "$plan/run.sh" measure "$cpu" de832a8 3ac1dda bounded
REVERSE=1 bash "$plan/run.sh" measure "$cpu" de832a8 3ac1dda bounded
```

Each pass writes a fresh directory under `results/`. Recompute its table
with `python3 "$plan/compare.py" "$directory"`. The raw timing and probe
files retain per-run errors, device identity, compiler, CPU pin, memory
and work counts.
