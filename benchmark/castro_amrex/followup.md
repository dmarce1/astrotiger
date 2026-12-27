# Refinement tag guard and species arithmetic

Neither trial was adopted. The guard accelerated several 2D layouts but did
not fix the random 3D octree slowdown. The combined arithmetic changes
increased elapsed time by a median 5.19% across matched pairs.

Both pilots ran on 2026-12-27 on MrCharlie (Xeon Gold 5118, GCC 13.3),
pinned to CPU 9 with its sibling 33 reserved. Other cores were busy.
The one-second preflight for the tag run measured 62.7% host activity and
0% and 1% on the two reserved CPUs. For the arithmetic run the corresponding
figures were 59.0%, 0% and 0%. Treat the results as shared-host measurements.
All speed ratios below divide the reference time by the trial time within
each round and take the median. Values below one favor the reference.

## Sampling refinement tags

[BtrBlocks, §6.3](https://www.cs.cit.tum.de/fileadmin/w00cfj/dis/papers/btrblocks.pdf#page=9)
uses sampling to choose an encoding. We found no direct precedent for this
sparse AMR tile representation. The [original measurements](README.md)
showed a cost for compacting runs when few neighbors map to the same tile.

Three builds used the same `layout_tags.cpp`, `-std=c++23 -O3 -DNDEBUG
-march=native` and frozen layout inputs. The [648 measurements](guard_pairs.csv)
give ns/layout and the invocation order for each round. The three timing columns represent these builds.

* **baseline** (`old`) — `3f2a305`, without run compaction.
* **compact** (`new`) — the same input with `ab4a89c`, compacting adjacent
  equal tiles in lists of 64 tags or more.
* **guard** — for lists of at least 64, validate and coarsen the first
  16 tags, then run `std::unique` on that prefix. If its size stays 16,
  coarsen the rest without run compaction. Otherwise compact the rest
  against the last retained tile. Shorter lists take the uncompressed path.
  All paths still validate every coordinate and sort and deduplicate later.
  A distinct prefix can miss large runs later in the same list.

Each of 18 rounds used three fresh processes and five layout constructions
per case (`layout_tags --time ROUND 5`). Every permutation of the three
executables occurred three times. Copying tags and checking the layout were
outside the measured region. The table compares **compact / guard**. Counts
give the number of rounds in which the guard finished sooner.

| Input | Front inside tile | Front at tile edge | Grouped | Random |
|---|---:|---:|---:|---:|
| 128² patch | 1.027 (17) | 1.006 (11) | 1.131 (18) | 1.002 (17) |
| 128² octree | 1.074 (18) | 1.098 (18) | 1.184 (18) | 1.160 (18) |
| 32³ patch | 1.000 (9) | 0.997 (8) | 1.011 (15) | 1.001 (11) |
| 32³ octree | 0.936 (0) | 0.946 (0) | 1.004 (16) | 0.997 (4) |

For the random 32³ octree, **baseline / compact** was 0.958 and
**baseline / guard** was 0.956. The guard lost to the baseline in all
18 rounds. Both 3D octree fronts also lost to compact in all 18 rounds.
The 1D grouped octree slowed as well (compact / guard 0.919).
The CSV includes the empty and sparse controls.

On MrCharlie CPU 6, a separate strict build of the guard with the
`bbcaf9f` box and exchange headers passed all 20 layout tests. A distinct
16-tag prefix followed by a long run produced the canonical layout and
an out-of-range final tag still raised an error for both layout modes.
The full 380,719-byte layout dump matched all three frozen outputs.

## Arithmetic in the species update

[NVIDIA, §2.3](https://docs.nvidia.com/cuda/floating-point/index.html)
explains the single rounding of a fused multiply-add.
[Kronbichler and Kormann](https://arxiv.org/pdf/1711.03590#page=13)
discuss multiply-adds in matrix-free DG operations. The trial compared the
unchanged `bbcaf9f` headers with three changes applied together.

* Use `std::fma(0.5, 1.0 + xi, cell)` where `FP_FAST_FMA` is defined.
  Halving a shifted Gauss node is exact here. Adding the origin stays separate.
* Reuse `dt / cellWidth_` from the species step weight in each ADER predictor.
* In the host species volume update, project the first momentum component
  before the species loop, then store the nodal mass flux divided by density
  in that consumed flux array. All species reuse the quotient. The trial adds
  no array and preserves the order of each projection's accumulation.

Both programs used `-O3 -DNDEBUG -std=gnu++23 -march=native -fno-fast-math
-ffp-contract=off -fstack-usage` with native FMA available and one HPX worker.
The 40 cases crossed RK3 and ADER, limiter off/on, cell origins (0, 0) and
(3, −3), and 0, 1, 2, 13 and 90 species. Each case advanced a periodic
5 × 5 Euler HLLC grid with three modes per axis through three steps.
Checks required a finite positive timestep, nonnegative finite species
means and conservation for each species within 2 × 10⁻¹² times the larger
of one and its initial total.

Two complete runs per binary on CPU 6 gave the same 3,888,960 bytes of
sample coordinates, timesteps, gas coefficients and species coefficients.
The largest compiler-reported stack frame remained 55,104 bytes. Executable
text increased from 387,546 to 388,554 bytes. No peak RSS or dynamic
instruction measurements were collected for this trial.

The [24 pairs](arithmetic_pairs.csv) used the same binaries after one
warm-up each and alternated the first build. Each observation measures a
whole process in nanoseconds, including HPX startup, all 40 cases, the
checks and writing to `/dev/null`. Separate medians were 200.29 ms for the
baseline and 210.10 ms for the candidate. The median paired speed ratio
was 0.9507 (4/24 faster), with ratios of 0.9375 when the baseline ran first
and 0.9563 when the candidate ran first. These results cannot isolate the
cost of any one expression or establish a production simulation speedup.

## SHA-256 checks

```text
72857beb2993d11cf9eec817b6fca1513532fa7ad43a1b20d645b42ca20e3c29  guard/amr_layout.hpp
058c6d12f5909f417591de761475822d7978ecb4d180f0f6384b9622a479abcf  layout dump
6d0a729332cc94cd3d6746943866ece1d5d1fc56d3de4506653975978ad64e23  trial/hyper_subgrid.hpp
888cf7e3eb32e41f06c59356836b72302a9e8b4b4a8b86b231e1058965961bc0  trial/hyper_subgrid/advance.ipp
1c08c9f97f27bf5bf470906ebc2a28f20e3635b0614ec30b6e584f1aaa93e34c  trial/hyper_subgrid/flux.ipp
c8d0506a41466a299ef96be9c5ae44b2ff114874e3f2f9f64cea36098fcbc0b9  species probe dump
```
