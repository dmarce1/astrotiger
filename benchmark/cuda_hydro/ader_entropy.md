# Entropy and moment restoration in subcycled ADER

On Queen Bee at 655,360 leaves the A100 completed four advances in
369 ms, down from 583 ms with host corrections. The run on all 64
CPU cores took 524 ms. The new GPU path moved 354 MB across the host
link, down from 1,935 MB.

On MrCharlie at 40,960 leaves the Quadro P400 moved 22.2 MB instead of
120.4 MB but needed 6.4% more wall time. The 24-core CPU was faster at
every measured size. Moving the corrections to the device saves transfers
even on this card. It also puts the CFL scan, neighborhood lookups,
projection and moment reduction on the GPU. These measurements include
all those changes together and do not isolate any one kernel's cost.

## Four advances from a cold mesh

The [complete measurements](ader_entropy.csv) include the two CPU medians,
individual phase medians, transfer counts and the spread of the paired
ratios across rounds. Times below are median milliseconds. The CPU column
uses the reference measured alongside the new GPU path. GPU gain is the
old GPU time divided by the new GPU time. A CPU/GPU value above one favors
the GPU.

| Host | Base width | Leaves | CPU | GPU before | GPU after | GPU gain | CPU/GPU | Bytes saved |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| MrCharlie | 8 | 160 | 3.94 | 17.90 | 17.70 | 1.011× | 0.223× | 78.0% |
| MrCharlie | 12 | 360 | 6.08 | 37.98 | 38.64 | 0.983× | 0.157× | 79.2% |
| MrCharlie | 16 | 640 | 7.78 | 65.22 | 67.10 | 0.972× | 0.116× | 79.7% |
| MrCharlie | 24 | 1,440 | 12.03 | 143.84 | 149.89 | 0.960× | 0.080× | 80.1% |
| MrCharlie | 32 | 2,560 | 16.21 | 252.80 | 264.76 | 0.955× | 0.061× | 80.2% |
| MrCharlie | 48 | 5,760 | 27.42 | 559.00 | 592.93 | 0.943× | 0.046× | 80.3% |
| MrCharlie | 64 | 10,240 | 41.76 | 990.16 | 1,051.41 | 0.942× | 0.040× | 81.1% |
| MrCharlie | 96 | 23,040 | 86.19 | 2,209.28 | 2,350.46 | 0.940× | 0.037× | 80.9% |
| MrCharlie | 128 | 40,960 | 108.33 | 3,916.56 | 4,167.12 | 0.940× | 0.026× | 81.6% |
| Queen Bee | 8 | 160 | 3.45 | 1.64 | 0.97 | 1.691× | 3.569× | 78.0% |
| Queen Bee | 12 | 360 | 6.09 | 2.15 | 1.09 | 1.982× | 5.604× | 79.2% |
| Queen Bee | 16 | 640 | 6.97 | 2.99 | 1.21 | 2.472× | 5.769× | 79.7% |
| Queen Bee | 24 | 1,440 | 10.54 | 4.89 | 1.86 | 2.631× | 5.668× | 80.1% |
| Queen Bee | 32 | 2,560 | 11.80 | 6.93 | 2.47 | 2.813× | 4.788× | 80.2% |
| Queen Bee | 48 | 5,760 | 16.45 | 11.65 | 4.54 | 2.564× | 3.619× | 80.3% |
| Queen Bee | 64 | 10,240 | 21.33 | 16.50 | 7.12 | 2.316× | 2.994× | 81.1% |
| Queen Bee | 96 | 23,040 | 35.55 | 27.94 | 14.75 | 1.895× | 2.411× | 80.9% |
| Queen Bee | 128 | 40,960 | 43.91 | 47.65 | 27.06 | 1.761× | 1.622× | 81.6% |
| Queen Bee | 192 | 92,160 | 80.39 | 94.55 | 55.17 | 1.714× | 1.457× | 81.7% |
| Queen Bee | 256 | 163,840 | 124.87 | 155.19 | 106.08 | 1.463× | 1.177× | 81.6% |
| Queen Bee | 384 | 368,640 | 270.68 | 327.34 | 209.38 | 1.563× | 1.293× | 81.7% |
| Queen Bee | 512 | 655,360 | 523.56 | 583.23 | 368.86 | 1.581× | 1.419× | 81.7% |

A periodic 2D order-three Euler DG problem refines half the domain by a
factor of two along both axes. Each coarse step has two fine ticks.
Timing begins after grid initialization and includes the initial device
setup and upload, four entire advances and the final host read. GPU
timings include host orchestration and explicit transfers. Copy counters
exclude kernel arguments and device-local traffic. MB means 1,000,000 bytes.

The host path used 15 uploads and eight downloads over four steps.
The resident path used 11 uploads and nine downloads. Eight small reads
carry four wave bounds and four acceptance flags. The ninth publishes
all fields. With unchanged geometry and no host access between steps,
a warm coarse interval needs zero uploads and two reads totaling 12 bytes.
A retained writable field reference intentionally forces publication and
a rescan.

## Matched runs and correctness

Each machine uses one executable built from the frozen `1d7c55a` source
with the common endpoint and finite-rate changes and the resident
subcycle implementation. A benchmark-only switch selects the previous
host corrections in the same binary. The two paths alternate which goes
first as the width increases. Strict floating-point flags remain enabled.
Each CPU reference uses one HPX worker per physical core with native SIMD
where available. Patch-level and serial work remain part of the wall time.
The CPU and GPU run separately, with an untimed warm-up each, then three
or five paired rounds that alternate which device goes first. CPU timing
variation can move the CPU/GPU ratio independently of the GPU gain.

Outside the timed region, the comparison covers every final coefficient
of all five fields and six modes per leaf against the CPU and between GPU
paths. The acceptance limit is a maximum of
`abs(a-b) / max(1, abs(a), abs(b)) <= 1e-8`, with nonfinite values
rejected. The device uses a fixed reduction tree for the moment defects,
so it can round differently from the CPU patch sums. The
maximum scaled difference across 22 sizes on the two hosts was
4.48e-16 between GPU paths and 2.39e-15 against the CPU.
No before/after GPU state was bitwise identical.

The integration tests additionally cover 2D and 3D three-level hierarchies,
waiting corner donors, the maximum over fine siblings, a single constituent,
rollback after a rejected step, copies made before publication and retained
writable references. Split sources exercise the old packet path. See
[CUDA residency](../../docs/CUDA.md#device-residency) for the dispatch conditions
and additional device storage.
