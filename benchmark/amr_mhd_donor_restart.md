# Cold restart with reversed CT owners

The private W8 `current_sheet_3d` diagnostic reached step 356 at
t = 0.10395451763721365. The serial, uninterrupted two-locality and
restarted two-locality runs produced **byte-identical final states**.
Restarting exchanged the fine and coarse HPX localities. The last 16
intervals extend the [continuous test through step 340](amr_mhd_donors.md#continuous-two-owner-check).
The new uninterrupted comparison starts at step 334.

## Method and limits

The [AMReX checkpoint tutorial](https://amrex-codes.github.io/amrex/tutorials_html/GuidedTutorials.html)
rebuilds a distribution map on restart and compares continued and
uninterrupted solutions bitwise. [Marcello et al.](https://arxiv.org/abs/2101.08226)
use HPX tasks for distributed AMR hydrodynamics. I found no matching
published restart test for the combination of DG3 constrained transport,
pressure votes and a reversed coarse donor. The [generator](amr_mhd_donor_restart.py)
reuses the [two-owner recovery protocol](amr_mhd_donors.md#recovery-protocol),
including the ordered debit of q/8 per fine credit q. It changes only
standalone copies of the test and solver. There is no new numerical method
or public route.

* Start separate one- and two-locality runs from the same step-334
  [native snapshot](../tests/amr_mhd_stage_seed.hpp). The two-locality
  driver runs on locality 0. Save step 340 after its refinement check,
  before the next serial reference or arming action. Continue both runs
  through step 356 without reloading.
* In a fresh HPX job give only the two-locality step-340 file to the
  restarted driver. A single HPX action moves execution to locality 1,
  which reads that file. Locality 0 now handles the coarse tasks and
  pressure votes. Both magnetic and electric jobs address the other
  physical locality. The driver and the coarse stage receiver verify
  their physical locality. Logical owner 0 still denotes the 2,048 fine
  cells, owner 1 the 256 coarse cells. This preserves the order of patch
  visits and floating-point reductions.
* Before using each returned interface flux, the driver independently
  runs the local face kernel on the same stage state. The [face check](../tests/amr_mhd_stage_restart.hpp)
  compares the six modal coefficients of each of five fluid fluxes and
  the 16 point values of each of two tangential induction fluxes bitwise.
  This checks routing, packing and arithmetic against the local kernel.
  The audit includes later-vetoed trials. It uses one extra face at a
  time and adds no messages. The serial twin also checks every accepted
  field and CT potential coefficient bitwise.
* The [log checker](amr_mhd_donor_restart_check.py) compares the ordered
  stages, pressure exchanges and work records on both sides of the
  restart. It verifies rollback extrema and locations, CT diagnostics,
  timestep halvings, epoch numbers and coarse budgets. An inflated request
  that exceeds the budget, an injected abort, identical retry receipts and a stale decision
  exercise every cross-owner vote.

This is a cold restart at an accepted boundary. The driver still stages
the full RK mesh and keeps a serial twin. The peer rebuilds its first-stage
snapshot from the next job. This does not test live migration, peer loss,
a pending vote across restart, changing refinement boundaries, portability
of native snapshot files or evolution to t = 10.

## Results on MrCharlie

The mesh stayed at 288 patches with 1,024 coarse/fine subfaces. Synchronized
modal DG3 RK, HLLD, CT and the original retry limits were unchanged.
The previous two-owner trajectory reproduced all 533 records for steps
335–340. The reversed run matched all 1,905 records for steps 341–356.
Both the twin and the owner path matched the separate serial run in
989 numerical records over the full comparison and 779 in the suffix.

| Quantity | Steps 335–356 | Reversed steps 341–356 |
|---|---:|---:|
| RK calls / fully exhausted calls | 29 / 7 | 22 / 6 |
| Restored stage vetoes | 238 | 182 |
| Owner stage evaluations | 304 | 230 |
| Returned faces / coarse-fine faces | 233,472 / 155,648 | 176,640 / 117,760 |
| Face values compared bitwise | 14,475,264 | 10,951,680 |
| Remote cell evaluations / mixed edges | 77,824 / 155,648 | 58,880 / 117,760 |
| Solver bytes / buffers | 633,518,464 / 1,216 | 479,307,824 / 920 |
| Included exhausted bytes / buffers | 175,032,480 / 336 | 150,027,840 / 288 |
| Cross-owner requests / mean debits / mode fits | 80 / 64 / 32 | 64 / 48 / 32 |
| Integrated energy transferred | 5.8456651339e−6 | 4.5057606171e−6 |
| Extra recovery bytes / packets including probes | 8,754 / 92 | 7,851 / 68 |
| Successful vote bytes alone | 3,852 | 3,513 |

The four commits at steps 340, 346, 351 and 355 served 16, 16, 32 and
16 fine requests respectively. At step 351 two requests shared each of
16 coarse donors. The largest absolute proposal residual was 7.633e−17
in fine-cell units. Across the completed stage and restored-state scans,
minimum native and coarse subface pressures were 4.173e−10 and 0.00157147.
Maximum call-relative integral drift, magnetic divergence and normal jump
were 3.553e−15, 1.385e−15 and 6.147e−15 respectively. The separate
checkpoint summary reported 1.776e−15, 1.299e−15 and 6.147e−15.

The table uses [logical payload accounting](amr_mhd_donors.md), excluding
launcher, configuration, HPX framing, the one restart action and file I/O.
The largest driver proposal vector capacity was 23,808 bytes. The peer
kept 397,312 bytes from the first stage and up to 1,536 bytes of undo
entries. The counts cover these components only. Process memory was unmeasured.
Each file contains the time and 2,304 × (90 + 144) doubles, 4,313,096
bytes total. Loading reconstructs the field and potential arrays on the
driver. Saving streams the values directly.

## Reproduction

Use the [previous capture and continuous run](amr_mhd_donors.md#reproduction)
to obtain `sheet334.bin` and `continuous.log`. Use the same compiler and
CPU architecture. This run used GNU 13.3, HPX and the strict flags
in the [standalone CMake recipe](amr_mhd_continue.md#reproduction).
Set `recipe`, `seed334` and `continuous` to absolute paths.

```sh
root=$PWD
work=$(mktemp -d /var/tmp/sheet_restart.XXXXXXXX)
sed 's|${repo}/src/amr_magnetic_launch.cpp|${obs}/observed_launch.cpp|' \
    "$recipe" > "$work/CMakeLists.txt"
python3 -B benchmark/amr_mhd_donor_restart.py "$work/build/observed"
cmake -S "$work" -B "$work/build" -Drepo="$root" -DCMAKE_BUILD_TYPE=Release
cmake --build "$work/build" --target sheet_continue --parallel 1
cd "$work"
mkdir one full cold
ln -s "$seed334" one/sheet334.bin
ln -s "$seed334" full/sheet334.bin
ln -s ../full/sheet340.bin cold/sheet340.bin
```

Run `$work/build/sheet_continue` through HPX with one pinned CPU worker
per locality and common arguments `--sustain=current_sheet_3d --solver=hlld
--mixed-retry --patch-transfer --sheet-checkpoint=356`. Use the directories
in order and capture both streams in the specified files.

| Working directory | Additional arguments | Log |
|---|---|---|
| `one` | `--sites=1` | `$work/one.log` |
| `full` | `--sites=2` | `$work/full.log` |
| `cold` | `--sites=2 --post --reverse` | `$work/cold.log` |

```sh
cd "$work"
cmp one/sheet340.bin full/sheet340.bin
cmp one/end.bin full/end.bin
cmp one/end.bin cold/end.bin
python3 -B "$root/benchmark/amr_mhd_donor_restart_check.py" \
    "$continuous" one.log full.log cold.log
```

The native files had the following SHA-256 digests.

| Step | SHA-256 |
|---|---|
| 334 | `8d93193d192abd6da13a3f5ae0b7c606e626521e9fd9caae28ce0df50d7516df` |
| 340 | `c7eab94149b7b1f2c9ca414dcedb7bf802108f49856fcd6ffdbe5a65dd451efb` |
| 356 | `c812226e07ab9c11eb27e50f46cc6d148982a542cbd99e61145ad969ebe1faa7` |

The checker rejected a wrong driver, a zero face-value count, a
missing arm, a skipped abort, changed traffic and a missing rollback.
The executable rejected `--post --reverse` on one locality and
`--post` with the step-334 file substituted for step 340.

## Changing the number of owners

The `--resize` generator option reuses the same W8 CT solver, level cut
and vote protocol. The [AMReX checkpoint example](https://amrex-codes.github.io/amrex/tutorials_html/GuidedTutorials.html)
reassigns mesh boxes on restart. [Parthenon](https://doi.org/10.1177/10943420221143775)
likewise supports restarting with a different worker count. Here the
one-locality path uses the original serial face-neighbor redistribution.
Two localities use the HPX donor protocol. A restart can thus change both
the distribution and the code path for the next recovery.

The two controls start at step 340, save step 356 and advance to step 372.
The new single-locality control supplies the seed for the 1→2 restart.
The earlier uninterrupted **two-locality** control supplies its final
step-356 file for the 2→1 restart. The new two-locality control also
writes step 356 independently. All three files match byte for byte.
Each restart directory has access to just one seed. The [checker](amr_mhd_donor_resize_check.py)
checks file identity as well as contents, so substituting a link to the
wrong producer fails even when its bytes agree.

Both restart directions first try a malformed input in a fresh process.
The one-locality driver rejects a file with the step-340 time. The
two-locality driver on locality 1 rejects a serial seed with an extra byte.
Both launches must fail for the specific reason before the first replay
or donor arm and leave no endpoint file. Replace only the input and launch
again in the same directory. The refusals test file validation, separately
from the overdraw, abort and stale-decision checks during recovery.

### Reproducing the owner-count change

Keep the work directory from the first experiment as `previous`.
Use absolute paths for it, the repository `root` and the original CMake
`recipe`. Repeat the build commands above in a fresh work directory with
`--resize` appended to the Python generator command. From that new work
directory prepare the controls and the first refusal.

```sh
ln -s "$previous" prior
ln -s "$previous/full.log" prior.full
mkdir -p serial/{one,shrink} owners/{full,grow}
ln -s "$previous/one/sheet340.bin" serial/one/sheet340.bin
ln -s "$previous/full/sheet340.bin" owners/full/sheet340.bin
ln -s "$previous/full/sheet340.bin" serial/shrink/sheet356.bin
```

Use the same HPX settings and common arguments as above, changing only
the endpoint to `--sheet-checkpoint=372`. Run in the order below. Capture
both output streams in the indicated logs relative to the new work root.
Each launch starts in the indicated working directory.

| Directory | Extra arguments | Expected outcome | Log |
|---|---|---|---|
| `serial/one` | `--sites=1` | Control completes | `serial.one` |
| `serial/shrink` | `--sites=1 --post` | Wrong time refused | `serial.bad_one` |

```sh
test ! -e serial/shrink/end.bin
ln -sfn "$previous/full/end.bin" serial/shrink/sheet356.bin
cp serial/one/sheet356.bin owners/grow/sheet356.bin
printf x >> owners/grow/sheet356.bin
```

| Directory | Extra arguments | Expected outcome | Log |
|---|---|---|---|
| `serial/shrink` | `--sites=1 --post` | 2→1 completes | `serial.shrink` |
| `owners/grow` | `--sites=2 --post --reverse` | Trailing data refused | `owners.bad_two` |

```sh
test ! -e owners/grow/end.bin
mv owners/grow/sheet356.bin owners/grow/trailing.bin
ln -s ../../serial/one/sheet356.bin owners/grow/sheet356.bin
```

| Directory | Extra arguments | Expected outcome | Log |
|---|---|---|---|
| `owners/grow` | `--sites=2 --post --reverse` | 1→2 completes | `owners.grow` |
| `owners/full` | `--sites=2` | Control completes | `owners.full` |

```sh
python3 -B "$root/benchmark/amr_mhd_donor_resize_check.py" prior serial owners
```

### Owner-count results on MrCharlie

All four step-372 files matched exactly at t = 0.10757156819112565.
The SHA-256 was
`070071c795dff76b99b2a9b99fa620b5bc147703dc48695778d04152450da67b`.
Both one-locality runs recorded zero solver traffic and no donor messages.
The table gives two-locality totals including failed trials and the
separate recovery probes. The restarted suffix overlaps the full run.

| Quantity | Steps 341–372 | 1→2 steps 357–372 |
|---|---:|---:|
| RK calls / fully exhausted calls | 44 / 12 | 22 / 6 |
| Restored stage vetoes | 362 | 180 |
| Owner stage evaluations | 458 | 228 |
| Returned faces / coarse-fine faces | 351,744 / 234,496 | 175,104 / 116,736 |
| Face values compared bitwise | 21,808,128 | 10,856,448 |
| Solver bytes / buffers | 954,451,280 / 1,832 | 475,143,456 / 912 |
| Included exhausted bytes / buffers | 300,055,680 / 576 | 150,027,840 / 288 |
| Cross-owner requests / mean debits / mode fits | 160 / 112 / 48 | 96 / 64 / 16 |
| Integrated energy transferred | 1.1014345000e−5 | 6.5085843832e−6 |
| Successful vote bytes alone | 6,357 | 2,844 |
| Extra recovery bytes / packets | 14,719 / 148 | 6,868 / 80 |

The new interval includes four recoveries at steps 359, 364, 368 and 372.
They involved 16, 32, 16 and 32 cross-owner requests respectively. Each
used 16 coarse donors and step 364 also corrected 16 mode sets. The largest
absolute proposal residual was 1.596e−16 in fine-cell units. The peak
driver proposal vector capacity grew to 32,256 bytes. The coarse snapshot
stayed at 397,312 bytes, with at most 1,536 bytes of undo entries.
Each restart read the same 4,313,096-byte native format.

Both controls and both restarts reported integral drift 1.998e−15
and divergence 1.341e−15 in their checkpoint summaries. The maximum
normal jump over accepted states was 6.147e−15 for the full window
and 5.194e−15 for the restarted suffix. Minimum accepted node pressures
were 3.518e−10 at native nodes and 0.00140336 on subfaces. Including
intermediate completed stages and rollbacks, the pressure minima were
2.935e−10 and 0.00140329. The largest call-relative integral drift,
divergence and normal jump on those scans over the full window were
3.553e−15, 1.384e−15 and 6.147e−15.

The new uninterrupted run repeated 1,905 records from the previous
two-owner trajectory. The restarted suffix repeated 958 records for
2→1 and 2,144 for 1→2, including 180 restored vetoes in each. The
serial and owner paths agreed on 1,669 numerical records over the
full window and 890 after the split. Twelve altered fixtures failed
the checker, including a link to the wrong producer, work reported
after a failed load, a skipped abort and a single changed endpoint bit.
The earlier limitations on fixed geometry, cold restart and live peers
still apply.
