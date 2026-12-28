# Pruned FFT gravity on MrCharlie

At 128³, fourth-order isolated gravity took **129.0 ms** on eight
localities. The [fully padded version](distributed.md#original-fully-padded-mrcharlie-comparison-2026-12-27)
took 236.2 ms. This is a **45.4% reduction** across the two runs.
Fourth-order periodic gravity took 34.7 ms, close to the previous 33.8 ms.
The new measurements use eight cores in one CPU package. The old tests
used CPUs 6–13 and an earlier build. This comparison includes placement
and code changes. The packet comparisons below all use the same placement
and executable.

[All 135 measurements](pruned.csv) include 48 tuning cases and 87
fresh scaling cases. All 87 match the original coverage. The largest
absolute changes in the reported relative L2 errors were 5.57e-17 for
potential and 3.21e-17 for force. These are differences in global error
norms. Separate field tests compare every cell, ghost and force against
the serial solver.

![Warm times on 128³ for periodic and isolated gravity](pruned_scaling.svg)

## Scaling and accuracy

Times are warm milliseconds. The last column gives the largest relative
force L2 error across the measured placements. FFT2 and FFT4 use second-
and fourth-order centered forces. Speedup compares one to eight localities.
For an accuracy requirement at least as strict as MG on these problems,
use **FFT4**. FFT2 has higher force error in every 3D comparison.

* **Periodic 128³** — FFT4 scaled 6.16× versus 1.92× for distributed MG.
  FFT4 was 10.48× faster at eight localities. At 32³ four localities were
  best for FFT and one was best for MG.
* **Isolated 128³** — FFT4 scaled 5.34×. Serial MG won on one core at
  every width. FFT4 beat that baseline by two localities at every width.
  Isolated MG has no distributed implementation here, so these data cannot
  establish an isolated MG scaling curve.
* **Setup matters** — on eight cores at 128³, isolated FFT4 took 272.1 ms
  to construct the kernel and plans, then 129.1 ms for the first solve.
  The corresponding periodic costs were 8.4 and 36.4 ms. Serial isolated
  MG took 7.6 ms to set up and 494.1 ms for its first solve.

### 3D warm solves

| Width | Boundary | Solver | 1 | 2 | 4 | 8 | Speedup | Force L2 |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 32 | periodic | FFT2 | 1.247 | 0.9686 | 0.7391 | 1.03 | 1.21× | 0.00641 |
| 32 | periodic | FFT4 | 2.677 | 1.648 | 1.176 | 1.247 | 2.15× | 4.93e-05 |
| 32 | periodic | MG | 9.545 | 17.37 | 23.53 | 45.31 | 0.21× | 0.00321 |
| 32 | isolated | FFT2 | 3.665 | 2.101 | 1.379 | 1.182 | 3.10× | 0.0116 |
| 32 | isolated | FFT4 | 6.504 | 3.608 | 2.245 | 1.664 | 3.91× | 0.000497 |
| 32 | isolated | MG | 5.27 | — | — | — | — | 0.00661 |
| 64 | periodic | FFT2 | 10.99 | 6.392 | 3.97 | 2.565 | 4.28× | 0.00161 |
| 64 | periodic | FFT4 | 22.46 | 12.68 | 7.045 | 4.319 | 5.20× | 3.09e-06 |
| 64 | periodic | MG | 73.31 | 90.99 | 69.76 | 84.45 | 0.87× | 0.000803 |
| 64 | isolated | FFT2 | 41.3 | 23.17 | 13.25 | 7.42 | 5.57× | 0.00291 |
| 64 | isolated | FFT4 | 67.53 | 36.8 | 20.92 | 11.87 | 5.69× | 3.2e-05 |
| 64 | isolated | MG | 45.01 | — | — | — | — | 0.00165 |
| 128 | periodic | FFT2 | 108.2 | 61.23 | 34.94 | 20.17 | 5.36× | 0.000402 |
| 128 | periodic | FFT4 | 213.4 | 117.9 | 62.95 | 34.67 | 6.16× | 1.93e-07 |
| 128 | periodic | MG | 699.2 | 721.9 | 441.4 | 363.3 | 1.92× | 0.000201 |
| 128 | isolated | FFT2 | 440.5 | 241.8 | 139.5 | 94.17 | 4.68× | 0.000728 |
| 128 | isolated | FFT4 | 688.5 | 364.1 | 207.9 | 129 | 5.34× | 2.01e-06 |
| 128 | isolated | MG | 493.7 | — | — | — | — | 0.000413 |

### 2D warm solves

| Width | Boundary | Solver | 1 | 2 | 4 | 8 | Speedup | Force L2 |
|---:|---|---|---:|---:|---:|---:|---:|---:|
| 32 | periodic | FFT2 | 0.06661 | 0.2161 | 0.3957 | 0.6806 | 0.10× | 0.00641 |
| 32 | isolated | FFT2 | 0.07548 | 0.1676 | 0.2943 | 0.4942 | 0.15× | 0.00802 |
| 64 | periodic | FFT2 | 0.2601 | 0.2882 | 0.4358 | 0.7195 | 0.36× | 0.00161 |
| 64 | isolated | FFT2 | 0.3329 | 0.3019 | 0.3801 | 0.5928 | 0.56× | 0.00202 |
| 128 | periodic | FFT2 | 1.026 | 0.6023 | 0.6889 | 0.8779 | 1.17× | 0.000402 |
| 128 | isolated | FFT2 | 1.415 | 0.9009 | 0.704 | 0.8222 | 1.72× | 0.000505 |

At 128² the fastest counts were two for periodic and four for isolated.
At 32² one locality won for both.

## Packet size and traffic

The best shared budget was **512 KiB**. The gravity benchmark launcher
uses this setting unless overridden. For the simulation set
`HPXFFTW_STRIP_KIB=512` on every locality before planning. The general
hpxfft default remains 8192 KiB. A single peer row is the smallest
strip, so an individual packet can exceed a small target.

| KiB | Forward sweep | Reverse sweep | Combined |
|---:|---:|---:|---:|
| 128 | 0.9677 | 0.9698 | 0.9687 |
| 512 | 0.9658 | 0.9648 | **0.9653** |
| 2048 | 0.9867 | 0.9893 | 0.9880 |
| 8192 | 1.0000 | 1.0000 | 1.0000 |
| 0 (whole block) | 0.9990 | 1.0005 | 0.9997 |

The table gives time ratios to 8192 KiB, so lower is better. The two
smallest settings were close. At eight localities, 128 KiB gave slightly
faster isolated solves, 127.7 and 128.2 ms versus 128.5 and 129.5 ms.
It required 1,566 rectangular transpose packets instead of 336 at 512 KiB.
At four localities 512 KiB won both isolated comparisons. Compared with
8192 KiB the selected budget saved 3.47% across both boundaries and all
three parallel placements.

For 128³ FFT4 the padded width remains 270. The old forward and inverse
transposes each carried 270 x planes. The new ones carry 128 and 132,
respectively. On eight sites the remote transpose payload fell from
264.74 to 127.47 MiB. Input redistribution disappears. Only output
ghosts and ownership adjustments remain, reducing field transfers from
32.88 to 3.72 MiB. These are calculated application payloads, excluding
control traffic, reductions and setup. For each transpose sum local
input rows times remote columns times 272 doubles over senders.
For output fields count remote requests for planes of 132² doubles.
The 512 KiB target changes packet count without changing this payload.
The isolated transform and multiplier still took 109.6 ms at eight
sites versus 9.4 ms periodic. The leading transform still visits all
padded modes.

## Reproduction

Build `gravity_scaling` with `OCTOII_DISTRIBUTED_GRAVITY=ON`. Use
[the distributed benchmark setup](distributed.md#reproduction) and supply
eight reserved physical CPU IDs in placement order. The benchmark starts
one HPX locality per listed core. Timing covers the solve, halo updates and
all force components. It excludes source generation, analytic error
evaluation, file I/O, startup and plan creation. Each sample is the
maximum over localities. Warm time is the median of three samples after
a separate first solve.

```sh
python3 benchmark/gravity_compare/packet_sweep.py /path/to/gravity_scaling 12 13 14 15 16 17 18 19 > pruned.csv
```

The [driver](packet_sweep.py) first measures fourth-order forces on
128³. Sweep 2 reverses both site and packet order from sweep 1. Each
sweep compares 128, 512, 2048 and 8192 KiB and unrestricted peer blocks
(0). It skips duplicates where a larger cap gives the identical
whole-block schedule. The score for each setting is the geometric mean
of its warm times divided by the corresponding 8192 KiB times, weighting
each boundary and locality count equally. Retain the default unless a
candidate wins both sweeps and improves the joint score by at least 3%.
Sweep 0 is a fresh comparison using the selected budget. Check both
relative L2 errors against the other placements and packet sizes.

All runs use the same fixed physical mesh at each resolution. Second
order refers to the force stencil. Periodic FFT uses the continuum
Poisson symbol, while MG solves the discrete Laplacian. For isolated
boundaries the FFT uses the truncated free-space Green function and
MG uses a degree-four multipole exterior. The project provides distributed
CPU multigrid only for 3D periodic gravity. Isolated MG runs on one
locality. The 2D rows cover FFT only.

## Run record

Exclusive MrCharlie CPU run on 2026-12-27, 18:05:16–18:07:06 CST.
The Xeon Gold 5118 host was 99.79% idle at preflight. CPUs 12–19
and siblings 36–43 were reserved with at least 99.33% idle each.
Only the first P physical CPUs were used at P localities. This measures
strong scaling within one node. HPX carries all communication.

The frozen build used OctoII `fb000c9` with the slab solver from
`fd9d4c8`, [hpxfft `b65d666`](https://github.com/dmarce1/hpxfft/commit/b65d666ee6cf7cbab2a0ff4461d8f7f667e0fbbd)
and the benchmark driver and sweep in this directory. The solver was
subsequently integrated in `f2f664d` with an independent CIC force-range
fix. The benchmark does not sample particles. The revised launcher
supplies a default only when the explicit sweep setting is absent.
The CPU build reused the earlier comparison's local FFTW and HPX
libraries and recompiled the hpxfft distributed adapter and OctoII
sources with strict arithmetic (`-O3 -fno-fast-math -ffp-contract=off`,
plus `-march=native` for OctoII). SHA-256 of `gravity_scaling` was
`6ca8914cdac07bfa72137c9bbb8adaa6de822418b971b3a111aabad7d0a9ac1d`.
