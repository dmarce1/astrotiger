# AstroTiger hydro synchronization and CPU RK trials

The two local candidates use the same base. Each comparison isolates one change.

| Candidate | Reference | Change |
| --- | --- | --- |
| d4960f8 | de832a8 | Combine initial owner failure, directional CFL rates and GPU fallback |
| 6cd8e48 | d4960f8 | Apply the CPU RK limiter and compute the derivative in one patch visit |

## Sources and scope

At [Octo-Tiger 623bf699f lines 621–663](https://github.com/STEllAR-GROUP/octotiger/blob/623bf699f127b42910b2b3fec2e82896d80ef66f/src/node_server_actions_3.cpp#L621-L663),
the first RK stage publishes a local step after flux correction. Each grid
computes sources and derivatives while the global step is pending. The
[child timestep futures at lines 821–857](https://github.com/STEllAR-GROUP/octotiger/blob/623bf699f127b42910b2b3fec2e82896d80ef66f/src/node_server_actions_3.cpp#L821-L857)
drive a tree minimum. AstroTiger must choose a consistent device and bound
the step before kicks, subcycling and time-dependent rotation. Its first
candidate combines simultaneously ready inputs through the existing HPX
maximum. It adds no asynchronous backend operation.

The [Octo-Tiger methods paper, p. 8](https://arxiv.org/pdf/2101.08226#page=8)
describes how local tasks wait for their own boundary data. The
[aggregation paper, section V](https://arxiv.org/pdf/2210.06438#page=5)
groups compatible accelerator tasks. The [HPX–SYCL paper, pp. 2–3](https://arxiv.org/pdf/2303.08058#page=2)
uses completion futures to trigger dependent work. [PETSc's solver manual](https://petsc.org/release/manual/ksp/#pipelined-krylov-methods)
describes combining independent global reductions. The [ExaHyPE guidebook, section 15.1](https://www5.in.tum.de/exahype/guidebook.pdf#page=95)
fuses cell operations and can replay a predicted step. I found no exact
precedent for the combination of retry, fatal error, CPU veto and empty
owners in the fourth component of a CFL maximum.

## Source-derived counts

For a successful initial CFL sample on two or more HPX localities, the
initial maxima drop from two to one, each taking four doubles. Each site
supplies 32 fewer input bytes per advance. No additional payload enters
the halo exchange. For an initial failure both versions perform one
maximum. Without a partition neither version calls a collective.

On the pinned CPU Euler path with no kick or retry, let T be the number of
fine ticks in an advance. RK3 has two checked phases per stage and three
stages per tick. ADER has two checked phases per tick. Each path checks
every endpoint and checks a synchronized limiter once per advance.

| CPU Euler advance | de832a8 maxima | d4960f8 maxima |
| --- | --- | --- |
| RK3 | 7T + 3 | 7T + 2 |
| ADER | 3T + 3 | 3T + 2 |

Add one worker setup maximum per distributed batch when interpreting
amr_worker profiles. Halo and moment exchanges are separate. The input
counts do not measure HPX parcels, serialization overhead or wire traffic.

The RK candidate preserves the full neighbor-read phase before applying
any limiter change, then computes the derivative on the same patch. For
P layout entries and W local workers, a successful step saves 3T layout
traversals, 3TP callback visits and, when parallel, 3T(min(P,W)−1)
additional worker tasks and joins. Arithmetic work and accepted cell
updates are intended to remain unchanged. No persistent arrays are added.
The post-derivative trace exchange still publishes the final SRHD modes.

## Validation boundary

The initial sample must complete on all local owner patches before rates
are read. The fourth lane orders ready, CPU-only, retry and fatal from
lowest to highest. Invalid initial means leave advance before the retry
loop. Later invalid means restore state and halve the step. Local fatal
exceptions retain their original types. Remote fatalities take priority
over recoverable failures. Empty sites contribute zero rates and no veto.

The combined vote is retained for its deterministic reduction in
synchronization. The grouped RK experiment was withdrawn in 9817462.
The measurements below apply to the isolated commits. The recheck against
the integrated solver is a separate correctness comparison.

## Frozen CPU correctness evidence

MrCharlie built the two solver translation units for each isolated comparison
with GCC Release optimization, HPX and James gravity. All variants use the
same focused application. It compiles the original launch, initialization,
hydro, AMR and options sources with a small Sod/Sedov selector in place of
the complete problem catalog. The old executable keeps the original production
sources. All controlled code changes are from the two commits above.
The HPX-only source check passed. Each variant passed all three standard
patch comparisons (Sod, octree Sod and Sedov). These exercise RK and ADER,
synchronized and subcycled steps, and compare every stored mode between
sequential and parallel patch loops.

The initial test configuration mixed unoptimized GoogleTest translation
units with a native optimized solver. Both reference and vote-only binaries
failed the same unrelated density comparison at the old
`test_amr_gravity.cpp:686`. This test never calls the changed hydro step.
The remaining 63 vote-only tests passed. With consistent native Release
flags all 64 tests passed for the combined variant. No tolerance changed.

The two-locality failure driver tested initial SRHD bad averages, invalid
wave-speed quadrature, simultaneous retry on site 0 and fatal on site 1,
and a repaired state followed by a kick that rejects its first step.
It repeated the retry with site 1 idle. All three variants retained local
error types, sent the peer error, performed exactly one initial failure
maximum and accepted the half step with all fields matching a serial
reference. The full rollback case took 11 maxima per site on de832a8 and 10
on either candidate with the same 64 accepted updates.

For every variant, the same eight problems and one extra restart gave 11
checkpoints containing 12,562,956 dataset bytes. These passed both
serial-to-distributed and distributed cross-revision comparison of all
datasets and scalar attributes. Inputs cover octree regrids in both
integrators, synchronous RK, physical and supercomoving rotation, SRHD
HLLC subcycling and a single SRHD patch on two localities.

Separate per-locality diagnostic files avoid merged launcher stderr.
The table reports counters summed over all worker calls on each site.
The three workload names are from `benchmark/bench_distributed.py`.

| Workload | Steps | Fine ticks | Cell updates | Maxima base | Maxima vote | Maxima RK | Exchanges per site | Halo bytes / buffers | Driver bytes / buffers |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| euler2 | 6 | 24 | 239616 | 188 | 182 | 182 | 174 | 12005376 / 348 | 6406620 / 4 |
| motion3 | 1 | 2 | 2688 | 10 | 9 | 9 | 5 | 1677152 / 10 | 1045066 / 2 |
| large_euler3 | 4 | 8 | 86016 | 69 | 65 | 65 | 60 | 52885504 / 120 | 8359758 / 2 |

On these problems the two sites together supply 384, 64 and 256 fewer
bytes respectively to the HPX maxima. All halo and driver byte and buffer
counters matched. The RK candidate additionally eliminates 72 patch
traversals per site for euler2 and 24 for large_euler3. Motion3 uses ADER
and saves none of those traversals.

The P400 checks used the vote-only revision with two HPX localities.
Idle SRHD, a waiting fine patch and a rotating RK case all reached device
execution and matched their reference checkpoints. Forcing CPU on site 0
and CUDA on site 1 disabled distributed device arithmetic for both RK and
rotating ADER. Both matched CPU checkpoints.

On Sagan using consistent native Release flags, all 62 baseline checks and
all 64 checks with the vote passed. The HPX guard and three patch checks
also passed in both builds. With the HPX overlap, species, stellar and
chemistry changes through d658cd9, the two-site regression detected exactly
the four excess vote counts in the original solver and passed with the
combined vote. All 74 focused tests passed on that combined build.

## Paired measurements on MrCharlie

On 2026-12-27 from 01:17:03 to 01:20:47 CST, the isolated CPU trial had
exclusive access and 100% idle at preflight. It used cores 6, 7, 10 and 11
with the four siblings idle. Serial used one HPX worker and sequential patch
loops. Parallel used four workers in one locality. Distributed used two
workers on each of two localities with masks 6,7 and 10,11. Profiling was
disabled for timing. Each case and mode ran one warmup per binary followed
by six measured triples in alternating order, for 162 measured runs.
All matched the reference diagnostics, work and distributed traffic.

Problem times in seconds are medians for the three revisions. The last
two columns give the median of the six paired before/after ratios and
the number of wins for each change. Ratios above one favor the candidate.
A ratio of medians can differ from the median of ratios.

| Problem | Mode | Base s | Vote s | Vote + RK s | Vote vs base | RK vs vote |
|---|---|---:|---:|---:|---:|---:|
| euler2 | serial | 1.6870 | 1.6865 | 1.6578 | 1.0011 (4/6) | 1.0156 (5/6) |
| euler2 | parallel | 0.7406 | 0.7415 | 0.7361 | 0.9996 (3/6) | 1.0091 (5/6) |
| euler2 | distributed | 0.7848 | 0.7779 | 0.7742 | 1.0049 (4/6) | 1.0099 (5/6) |
| large_euler3 | serial | 2.3726 | 2.3611 | 2.3542 | 1.0071 (6/6) | 0.9998 (3/6) |
| large_euler3 | parallel | 1.0885 | 1.0859 | 1.1012 | 1.0054 (3/6) | 0.9937 (2/6) |
| large_euler3 | distributed | 1.1831 | 1.2004 | 1.1853 | 1.0001 (3/6) | 1.0099 (4/6) |
| motion3 | serial | 0.1541 | 0.1621 | 0.1575 | 0.9643 (0/6) | 1.0260 (6/6) |
| motion3 | parallel | 0.0626 | 0.0628 | 0.0621 | 0.9890 (2/6) | 1.0127 (3/6) |
| motion3 | distributed | 0.0725 | 0.0712 | 0.0721 | 1.0100 (4/6) | 0.9949 (3/6) |

End-to-end wall times include launcher startup and shutdown. Memory
columns show the median and maximum, in KiB, of the highest per-process
peak RSS within each sample. They do not sum resident memory across sites.

| Problem | Mode | Base s | Vote s | Vote + RK s | Base KiB | Vote KiB | Vote + RK KiB |
|---|---|---:|---:|---:|---:|---:|---:|
| euler2 | serial | 1.7773 | 1.7793 | 1.7529 | 59136 / 59520 | 59310 / 59520 | 59100 / 59520 |
| euler2 | parallel | 0.8157 | 0.8163 | 0.8107 | 65402 / 68640 | 64928 / 71748 | 62550 / 71008 |
| euler2 | distributed | 1.4523 | 1.4415 | 1.4452 | 102842 / 103472 | 98000 / 103528 | 94384 / 102648 |
| large_euler3 | serial | 2.4581 | 2.4454 | 2.4447 | 83544 / 83876 | 83392 / 84024 | 83740 / 84016 |
| large_euler3 | parallel | 1.1665 | 1.1607 | 1.1780 | 102566 / 120372 | 120472 / 120752 | 120020 / 120588 |
| large_euler3 | distributed | 1.8527 | 1.8562 | 1.8572 | 140266 / 169308 | 155586 / 173920 | 142770 / 169688 |
| motion3 | serial | 0.2449 | 0.2513 | 0.2484 | 38736 / 39112 | 38928 / 39308 | 38786 / 39324 |
| motion3 | parallel | 0.1341 | 0.1374 | 0.1352 | 42240 / 42980 | 42048 / 42240 | 42240 / 43008 |
| motion3 | distributed | 0.7312 | 0.7266 | 0.7334 | 62308 / 64892 | 62574 / 62948 | 62502 / 65660 |

The vote eliminates a synchronization and its input on every successful
sample. Distributed problem times improved in 11 of 18 pairs. All three
ranges straddled one. The 3D RK distributed median problem time rose
despite an almost flat median paired ratio. The serial rotating ADER
control, which has no HPX maximum, slowed on all six pairs. Its median
paired ratio was 0.9643. I cannot attribute that change to communication.
Peak RSS varied most for 3D RK. The vote adds no persistent storage.
These measurements establish the collective savings but do not establish
a general wall-time or memory improvement.

Grouping won 15 of 18 two-dimensional RK pairs. For three-dimensional RK
it won 9 of 18, including just 2 of 6 single-locality parallel runs.
The serial ADER control also moved by 2.6% between these builds even though
ADER never runs the grouped loop. The grouped variant remains an experiment.

## Integrated verification

The final implementation preserves the vote in `1511ccc` and moves four
groups of definitions in `e0d7103`. The implementation includes appear
before the explicit class instantiations in `amr_hydro.cpp`. This preserves
the set of defined members instantiated there, as specified in
[C++ temp.explicit paragraph 10](https://eel.is/c++draft/temp.explicit#10)
and illustrated in [GCC's template instantiation guide](https://gcc.gnu.org/onlinedocs/gcc/Template-Instantiation.html).

MrCharlie repeated the comparisons against a combined tree with HPX halo
overlap, stellar gravity, species, OPAL and strict floating-point flags
(`-fno-fast-math -ffp-contract=off`). The three test trees were
`7b26e3d` (reference), `0684988` (vote) and `56648c7` (vote plus split).
These are local verification snapshots. The last two compiled to
byte-identical hydro object files. Each passed 75 focused tests and the
two-site failure and overlap checks. All three passed the three sequential
versus parallel patch checks, the eight checkpoint comparisons and the
additional restart comparison. Each successful advance still saved one
maximum. Cell work and halo traffic matched.

Sagan's full CPU application passed all five distributed checks on the
split snapshot, including species and checkpoint comparisons. Separately,
the P400 ran a supplemental check with the split solver linked into the
species CUDA build (`052b7dd`). All five species cases and both mixed
CPU/device cases passed on two sites. That check reused the CUDA build's
other objects and flags. It did not rebuild the entire application for CUDA.
After the chemistry and variable-resolution changes through `29e3b6a`,
the focused MrCharlie build included the nuclear and GR radiation previews
in snapshot `44f9a409`. The 75 tests, three patch comparisons, HPX source
guard, failure regression and overlap verification passed again, along
with six distributed checkpoint comparisons and a rotating restart.
These follow-up checks measured correctness only.

## Reproduce the checks

Supply a launcher that starts two HPX localities on disjoint processor masks.
Build with distributed HPX, Release, testing enabled and the same options on
both revisions. The optional failure test uses one worker per site. It
checks that a successful CFL vote followed by an injected kick failure makes
exactly two calls to the HPX maximum, for both split and idle ownership.
The injected kick changes the state on each active site before site 0 throws.
A second attempt injects a recoverable failure and compares every restored
coefficient after the half step to a fresh serial step.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
    -DASTROTIGER_CUDA=OFF -DASTROTIGER_BUILD_MMS=OFF \
    -DASTROTIGER_AMR_LAUNCHER="$HPX_TWO_SITE_LAUNCHER"
cmake --build build --target astrotiger compare_patch_fields check_amr_hydro_vote hpx_patches
ctest --test-dir build --output-on-failure --no-tests=error \
    -R '^AmrDistributed[.](HpxOnly|HydroVote|HydroOverlap|Checkpoints)$|^AmrParallel[.](Sod|OctreeSod|Sedov)$'
```

The standard benchmark can cross-check work, traffic and collective counts
with an older executable in `$BASE`. Use four physical cores with two per
locality. Add `--profile --check-only` for diagnostics. It rotates run
order and supplies one serial control for the current build. The paired
experiment above reversed all three binaries on alternate samples
within each mode and collected peak resident memory separately on each site.

```sh
python3 benchmark/bench_distributed.py build/astrotiger --baseline "$BASE" \
    --launcher "$HPX_TWO_SITE_LAUNCHER" --localities 2 --threads 4 \
    --serial --case euler2 --case large_euler3 --case motion3 --repeats 6
```
