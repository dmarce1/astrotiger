# Reusing the local M1 wave in 3D

The [2D implementation](../endpoint/README.md) uses synchronized shuffles.
A 3D cell has 64 volume nodes, and both warps supply values to the 32
threads that evaluate faces. A shuffle can only read its own warp.
[Klöckner et al., section 5.2](https://arxiv.org/pdf/0901.1024) describe
GPU data reuse for nodal DG, including shared storage for flux lifting.
[NVIDIA's shared memory example](https://developer.nvidia.com/blog/using-shared-memory-cuda-cc/)
explains how to order accesses by different warps of a block. I found no
prior measurements for this particular M1 endpoint calculation.

In the [first candidate](shared.patch), each volume thread writes its
four flux components to the existing shared projection buffer. After
the volume barrier, face threads read the local flux at
`b.endpoint[d][side][q]`. The next barrier ensures all reads finish
before face threads overwrite these rows with HLL fluxes.
The derivative and endpoint gathers are both read-only during this
interval. No synchronization was added.

For a resident step, the CFL check already needs both wave speeds at each
volume node. Two more rows of 64 doubles carry those speeds to the face
threads. This saves 32 local wave evaluations per direction and cell.
Only the 32 face nodes need speeds in a split derivative. The first
trial computes those at the face and reuses only the volume flux.
Both paths still evaluate the neighbor at the opposite endpoint and
keep the original HLL operand order and rounding.

## Reproduction

Use an empty scratch directory in `$work` and the [gray kit](../gray/README.md)
dependencies. Set `HPX_DIR`, `CUDAHOSTCXX` and optionally `GTEST_SOURCE`.
Start in the repository root with Bash. The control is
`1d7c55a44329cdcd9d8f8a9c08e087bfe882cdd4`, which includes the 2D shuffle
and the earlier arithmetic changes.

```sh
repo=$PWD
git archive --prefix=main/ 1d7c55a CMakeLists.txt src include tests benchmark hpxfft | tar -xf - -C "$work"
cp -R benchmark/cuda_radiation/gray "$work/compare"
cp -R benchmark/cuda_radiation/endpoint{,_3d} "$work/"
cp tests/test_cuda_radiation.cpp "$work/main/tests/"
cd "$work"
SM=61 JOBS=2 TARGETS=cuda_tests bash compare/build.sh main
JOBS=2 bash endpoint/build.sh shared
bash endpoint/check.sh shared
b-main/measure_shared repeat.bin >repeat.csv
cmp shared.bin repeat.bin
cut -d, -f1-6,8- repeat.csv | cmp shared.moves -
filter='CudaRadiation.M1ModalDerivativeThinAndThick:CudaRadiation.ResidentScatteringAcrossStagesAndSteps:CudaRadiation.BernsteinConeLimiterScalesStateAndSourceOnDevice:CudaRadiation.ResidentScatteringPreservesInvalidMeanAndCflRetries'
# Debian splits the sanitizer libraries and the TreeLauncher executables.
mkdir -p tools
ln -sf /usr/lib/nvidia-cuda-toolkit/compute-sanitizer/*.so \
    /usr/bin/TreeLauncher{Subreaper,TargetLdPreloadHelper} tools/
for tool in memcheck synccheck racecheck; do
    args=()
    if [[ $tool == memcheck ]]; then args+=(--leak-check full); fi
    compute-sanitizer --injection-path "$PWD/tools" --tool "$tool" "${args[@]}" --error-exitcode 1 \
        b-main/test_shared --gtest_filter="$filter"
done
PAIRS=8 bash endpoint/time.sh timing shared
```

The driver and test objects are common to both executables. The probe
includes the selected production CUDA translation unit to launch its
internal kernels. CUDA events time the warmed split derivative and
resident stage zero on identical, unchanged inputs. A steady clock
measures complete warm split calls (including stage preparation) and
complete resident calls (including setup, initial limiting, 12 stages,
copies and teardown). Each process warms both paths before sampling.
The resident call advances three steps with a half-length last step.
The driver verifies all stage counts, transfer counts and payload sizes.
The binary check includes all returned modes and fields, stage one and
increment history, and additional 5² whole calls as a 2D regression check.

## MrCharlie correctness and resource use

Four M1 tests passed on the candidate under each of Compute Sanitizer's
memcheck, synccheck and racecheck. They reported no leaks, errors,
warnings or race hazards.

Both original experimental builds passed all eight CUDA radiation tests
then present. The reproduction above includes a ninth test added later. These include CPU
comparisons in 2D and 3D, thin and thick transport, nonzero and zero
scattering, limiter activation and failed-step rollback. The retry test
now runs both dimensions and checks that the corrected state can advance.
The 19,986,080-byte dumps matched between variants and on a second
candidate run. All three SHA-256 digests were
`63956365a7ad32d31393508494e6f5306f056946295813a82d5fadc066d27084`.

On the Quadro P400, CUDA 12.0.140, sm_61, Release with `--fmad=false`,
ptxas reported a 64-byte stack per thread and no register spills in all
four 3D kernels. The instruction columns count static PTX operations
in the entry body, excluding callees. They are not dynamic counts.

| 3D kernel | Version | Registers/thread | Shared B/block | sqrt.rn.f64 | div.rn.f64 | st.local | ld.local |
|---|---|---:|---:|---:|---:|---:|---:|
| Split | Control | 102 | 5,760 | 9 | 15 | 27 | 15 |
| Split | Reuse | 102 | 5,760 | 8 | 12 | 22 | 11 |
| Resident | Control | 98 | 6,088 | 12 | 18 | 27 | 15 |
| Resident | Reuse | 100 | 7,112 | 8 | 12 | 18 | 10 |

The 2D split and resident kernels retained 79 and 76 registers and
1,616 and 1,768 shared bytes per block. The 3D transfer ledgers matched
at both depths. The isolated kernels perform no host transfers.

| Grid | Split upload (1) | Resident upload (2) | Download on either path (2) |
|---|---:|---:|---:|
| 5³ | 40,000 B | 54,600 B | 40,004 B |
| 16³ | 1,310,720 B | 1,325,320 B | 1,310,724 B |

No additional device allocations or messages between localities are
needed. The largest requested production allocation total at 16³ remains
6,600,972 bytes for nonzero scattering. This includes five 320-byte rows
and an 8-byte scale per cell, the 14,600-byte basis and four-byte status.
It excludes the context, modules, allocator padding and on-chip storage.

## Shared memory timings

On 2026-12-27 at 08:05:05–08:05:57 CST, eight process pairs alternated
which executable ran first. The P400 was reserved and idle at preflight.
CPU 21 ran the benchmark and its sibling 45 was reserved. Both were
0.91% busy, with the shared host 49.0% busy. Each kernel and split
sample averages 16 repetitions at 5³ and three at 16³. Each resident
call sample covers one full three-step advance.

Times are medians in microseconds. Speedup is the median of the eight
paired control/reuse ratios. [Raw CSV](mrcharlie.csv) includes wall
time and peak process RSS, repeated for every row of a process.

| Scope | Path | Grid | Depth | Control | Reuse | Speedup | Wins |
|---|---|---:|---:|---:|---:|---:|---:|
| kernel | split | 5³ | 0 | 1001.632 | 1004.032 | 0.99812× | 1/8 |
| kernel | resident | 5³ | 0 | 1286.976 | 1184.064 | 1.08680× | 8/8 |
| call | split | 5³ | 0 | 1112.266 | 1112.578 | 1.00008× | 4/8 |
| call | resident | 5³ | 0 | 15843.933 | 14609.302 | 1.08500× | 8/8 |
| kernel | split | 16³ | 0 | 31988.054 | 32084.991 | 0.99702× | 0/8 |
| kernel | resident | 16³ | 0 | 41109.334 | 37739.339 | 1.08918× | 8/8 |
| call | split | 16³ | 0 | 35138.757 | 35224.326 | 0.99678× | 1/8 |
| call | resident | 16³ | 0 | 498396.610 | 458352.328 | 1.08742× | 8/8 |
| kernel | split | 5³ | 8 | 1000.800 | 1004.128 | 0.99672× | 0/8 |
| kernel | resident | 5³ | 8 | 1289.056 | 1186.144 | 1.08658× | 8/8 |
| call | split | 5³ | 8 | 1109.910 | 1114.666 | 0.99555× | 0/8 |
| call | resident | 5³ | 8 | 15911.849 | 14666.524 | 1.08528× | 8/8 |
| kernel | split | 16³ | 8 | 31981.227 | 32075.947 | 0.99693× | 0/8 |
| kernel | resident | 16³ | 8 | 41149.055 | 37829.291 | 1.08761× | 8/8 |
| call | split | 16³ | 8 | 35157.844 | 35490.732 | 0.99243× | 0/8 |
| call | resident | 16³ | 8 | 499935.637 | 459540.704 | 1.08780× | 8/8 |

Median process times including setup and teardown were 3.295 and
3.105 seconds. Maximum RSS was 158,976 and 158,768 KiB respectively.
Resident reuse won all 32 kernel and all 32 whole-call comparisons.
Split reuse won only one kernel and five whole-call comparisons. It
does not earn its extra shared reads, despite the lower static PTX
counts. The measured split change is excluded from production.

## Reordering volume lanes

[Modave, St-Cyr and Warburton](https://arxiv.org/abs/1602.07997) compare
one-node-per-thread DG against other GPU decompositions. Their work
suggests testing whether the thread that owns a face node can keep its
local wave in registers. I found no prior result for this particular M1
mapping.

In each direction the [second candidate](lanes.patch) assigns the two
boundary planes to warp zero and the two interior planes to warp one.
It inserts the normal base-four digit into the tangential node index.
The four groups of 16 threads select planes 0, 3, 1 and 2, so each node
is still sampled exactly once. The derivative uses the original node
order. A face with a noncanonical endpoint table recomputes its local
wave. The neighbor and HLL orientation use the supplied table throughout.
Use `lanes` in place of `shared` in the reproduction commands, with a
fresh timing directory. This second experiment uses the same control,
driver and compiler flags as the first.

The lane build used 102 registers per thread for split and 106 for
resident, with 5,760 and 6,088 shared bytes per block, respectively.
Both had 64-byte stacks, no spills, 12 static PTX square roots and
18 divisions. The static totals include the noncanonical fallback.

## Exclusive three-way comparison

From the scratch directory above, keep the shared-memory binaries and
build the lane variant against the same control. Then run all six
permutations of the three executables.

```sh
JOBS=2 bash endpoint/build.sh lanes
bash endpoint/check.sh lanes
bash endpoint_3d/time_trios.sh exclusive
```

At 09:16:08–09:17:06 CST on 2026-12-27, MrCharlie was reserved for
this comparison. Preflight measured 99.89% idle across the host, 100%
idle on both CPU 21 and its reserved sibling 45, and 0% activity on
the P400 at 30 °C. The process ran on CPU 21. All three builds used
the same frozen `1d7c55a` control and driver described above.
Each executable ran twice in each position. The [raw CSV](exclusive.csv)
uses `pair` for the round and `position` for the order within a round.
The script compared the repetition and transfer records of all 18
processes to the first control.

Times are medians in microseconds. The last two columns give the median
of the six within-round control/candidate ratios and count wins over the
control. Each whole resident call includes 12 stages and setup and
teardown.

| Scope | Path | Grid | Depth | Control | Shared | Lanes | Shared speedup | Lanes speedup |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| kernel | split | 5³ | 0 | 1001.952 | 1004.192 | 1101.248 | 0.99809× (1/6) | 0.90998× (0/6) |
| kernel | resident | 5³ | 0 | 1287.424 | 1184.608 | 1185.344 | 1.08670× (6/6) | 1.08637× (6/6) |
| call | split | 5³ | 0 | 1109.715 | 1114.594 | 1210.947 | 0.99624× (1/6) | 0.91706× (0/6) |
| call | resident | 5³ | 0 | 15771.933 | 14539.316 | 14550.462 | 1.08498× (6/6) | 1.08514× (6/6) |
| kernel | split | 16³ | 0 | 31991.467 | 32106.326 | 35173.205 | 0.99684× (1/6) | 0.90982× (0/6) |
| kernel | resident | 16³ | 0 | 41125.034 | 37782.528 | 37882.367 | 1.08886× (6/6) | 1.08572× (6/6) |
| call | split | 16³ | 0 | 34605.565 | 34687.786 | 37772.696 | 0.99794× (0/6) | 0.91623× (0/6) |
| call | resident | 16³ | 0 | 497757.889 | 457546.603 | 458866.272 | 1.08795× (6/6) | 1.08469× (6/6) |
| kernel | split | 5³ | 8 | 1001.280 | 1004.384 | 1101.216 | 0.99697× (0/6) | 0.90947× (0/6) |
| kernel | resident | 5³ | 8 | 1290.240 | 1187.424 | 1188.224 | 1.08623× (6/6) | 1.08602× (6/6) |
| call | split | 5³ | 8 | 1111.825 | 1113.937 | 1210.476 | 0.99805× (0/6) | 0.91806× (0/6) |
| call | resident | 5³ | 8 | 15820.613 | 14575.067 | 14603.340 | 1.08539× (6/6) | 1.08282× (6/6) |
| kernel | split | 16³ | 8 | 31993.685 | 32098.817 | 35155.797 | 0.99686× (0/6) | 0.91015× (0/6) |
| kernel | resident | 16³ | 8 | 41165.483 | 37840.897 | 37955.413 | 1.08790× (6/6) | 1.08452× (6/6) |
| call | split | 16³ | 8 | 34595.501 | 34981.522 | 37745.164 | 0.98905× (0/6) | 0.91644× (0/6) |
| call | resident | 16³ | 8 | 499131.487 | 458692.835 | 459916.783 | 1.08820× (6/6) | 1.08514× (6/6) |

Median process times were 3.28, 3.09 and 3.15 seconds for control,
shared and lanes. The corresponding maximum RSS values were 158,468,
158,340 and 158,476 KiB. These values include process and CUDA startup
and both transport paths.

### Selection

For resident M1, both candidates beat the control in all 24 kernel
and all 24 call comparisons. The shared-memory version was faster
than the lane permutation in 22 of 24 calls. Its small advantage
was most consistent at 16³, where it won all 12 comparisons between
the two candidates. It also uses six fewer registers per thread and
avoids a special case for noncanonical endpoint tables. The tradeoff
is 1,024 more shared bytes per block. The measured gain of 1.085–1.088×
for whole calls is smaller than the earlier [2D result](../endpoint/README.md)
of 1.176–1.193×, measured with different grids and an older control.

For split M1, flux-only reuse won just two of 24 kernel and one of 24
call comparisons. Reordering the lanes lost all split comparisons.
The production change keeps the original split kernel and enables
shared-memory endpoint reuse only for the 3D resident kernel.

## Integrated verification

To check the selected production source against the frozen control in
the same scratch directory, use the existing CMake cache from above.

```sh
cp "$repo/src/cuda_radiation.cu" endpoint/resident.cu
cmake -S main -B b-main -DCANDIDATE=resident
cmake --build b-main -j 2 --target test_resident measure_resident test_original measure_original
bash endpoint/check.sh resident
```

The SHA-256 digests of the CUDA source files identify the exact versions.

| Source | SHA-256 |
|---|---|
| Control | `63672bac2a369e4667a6efa4c6c62140b641e9ae17a89792747d43418bd06067` |
| Shared | `ebed830e8f48a42b839530c1006eaedac0bfb41ed7775dbd4c98bdc3dc39e898` |
| Lanes | `abce4b763c98029dc98ed773ef95be11a4101c38c69c70ee1bc03869fde48021` |
| Selected | `b9c54e91736f1daab0caa09ba41189126a2a58e3e452b5ed6e0084947caf1cc0` |

We checked both the lane mapping and the selected resident-only
shared-memory version against current main. Each passed all nine
tests on the renamed OctoII build. An added test reverses the 3D
face quadrature and projection columns
together, checking split and resident calls with a noncanonical basis.
The two new dumps and transfer ledgers still matched the frozen control
exactly, including the digest above. Both kernel variants passed the
four focused sanitizer cases on their original experimental builds.

The OctoII check used `f5aa53c` plus the endpoint changes and linked
`src/cuda_weno.cu` into the focused backend to support the newer caller.
After the matrix and gravity header updates in `0b38089`, the 121 recorded
project dependencies matched the merged inputs with the endpoint changes.
The next check on `025f70c` included 122 project inputs after the species
header update. All four relinked executables retained their SHA-256
digests on both checks.

The last rebuild used `f832267`, including the revised gray closure
code, with the same changes to the kernel and tests. All 122 project
inputs in the compiler dependency files matched. The two measurement
executables were byte-identical to the preceding integrated builds.
The two test executables changed with the linked M3 and M4 objects.
Each passed all nine cases again on the P400. Both output dumps and
both transfer records matched the frozen control again. This check
was separate from the timed runs.

For the lane variant, the four DG and scattering entries disassembled
by `cuobjdump --dump-sass` matched the frozen lane build. For the
resident-only variant, both 2D kernels and the split 3D kernel matched
the original. Its 3D scattering entry had the same 4,824 instruction
and control words as the first shared-memory trial, with a different
call target in the disassembly. Timings for the shared-memory approach
refer to the frozen trial with both paths modified.
