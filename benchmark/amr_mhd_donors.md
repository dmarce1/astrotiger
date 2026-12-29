# Coarse donors on a second locality in the cold CT sheet

The [face-neighbor test](amr_mhd_neighbors.md) crossed patch faces but no
owner boundary under the Morton cut. This private test deliberately assigns
the 256 coarse cells to HPX locality 1 and the 2,048 fine cells to locality 0.
Each synchronized DG3 HLLD stage uses that cut. On a complete RHS the peer
processes 768 interface faces and 1,024 edges, including 512 mixed edges
shared with locality 0. The test uses only generated copies of the solver
and test driver. It changes no production configuration.

[Guermond et al.](https://arxiv.org/abs/1710.00417) use local bounds to
limit conservative corrections. [Liu, Buzzard and Zhang](https://arxiv.org/abs/2402.15645)
redistribute total energy subject to internal-energy constraints.
[Gray and Lamport](https://arxiv.org/abs/cs/0408036) describe the prepare
and decision phases of transaction commit. I found no direct positivity
or convergence guarantee for this combination of DG3 CT, face transfers
and owner votes. This test assumes live peers and ordered actions from a
single console. It does not address lost peers or an ambiguous commit after
a transport failure.

## Recovery protocol

1. [Arm](../tests/amr_mhd_projection_owners.hpp) the peer once per interval.
   It retains its own initial fluid coefficients and CT potential from the
   existing first RK job. It drops the halo from this snapshot. The first
   solver call and the earlier retry paths run in their original order.
2. At the last pressure proposal, use the original fine-cell fit and spend
   local face budgets in order. Each remaining request carries a fine
   voxel index and an energy density q. The coarse neighbor and incident
   quarter-face follow from this fixed periodic geometry. Check all global
   coarse indices against the actual layout. The cap is one request per
   quarter-face, 1,024 in total. Batch them all in one action.
3. The [peer](../tests/amr_mhd_stage_donors.hpp) rejects duplicate faces.
   It sums q/8 per coarse donor, evaluates 64 volume and 64 subface nodes
   per cell, checks the original [pressure budget](amr_mhd_neighbors.md)
   and rechecks the proposed values. A shortfall declines the whole batch.
   The reply carries only accepted mean energies, any independently
   corrected coarse energy modes and scalar diagnostics. The console
   checks the volume-weighted residual against 2e−15 in fine-cell units.
4. Stage the edits on both sides. The existing console solver mirrors the
   approved coefficients. Its first retried RK job must match the peer's
   staged coarse snapshot bitwise, including all fluid and potential
   coefficients. Commit after successful stage three. On abort, both
   sides undo their edits by swapping. The test inflates the last real
   request to 1 to exercise insufficient capacity, then injects a separate
   abort, requires an identical reply on retry and tests a stale commit.
   A real solver rejection retains the prior twelve-attempt limit.

The independent serial mesh is an oracle only. The solver still stages
global data on the console in its normal way. Recovery gathers no fields
and uses no remote halo values to allocate a donor budget. This test
distributes the final pressure proposal only. It does not decentralize
the other retry paths, all RK storage or the timestep choice.

## Reproduction

Use the [standalone CMake recipe](amr_mhd_continue.md#reproduction) and
the [step-237 native snapshot](amr_mhd_neighbors.md#reproduction).
Build with identical floating-point settings on the same machine. The
reference run here used base `90826a70` with only the new generator
copied into its benchmark directory. That produces the same capture
translation units. Use the updated sources for the probe.

```sh
# Set base and root to the reference and probe source trees, respectively.
# Set recipe and seed237 to absolute paths.
work=$(mktemp -d)
cp "$recipe" "$work/CMakeLists.txt"
for kind in capture probe
do
    tree=$root
    if [ "$kind" = capture ]; then tree=$base; fi
    python3 -B "$tree/benchmark/amr_mhd_donors.py" "$work/$kind/observed" "$kind"
    cmake -S "$work" -B "$work/$kind" -Drepo="$tree" -DCMAKE_BUILD_TYPE=Release
    cmake --build "$work/$kind" --target sheet_continue --parallel 2
done
cd "$work"
ln -s "$seed237" sheet237.bin
```

Run each executable from the work directory with HPX, one pinned worker
per locality, `--sites=N` and the common arguments
`--sustain=current_sheet_3d --solver=hlld --mixed-retry --patch-transfer`.
Capture both streams. The first run writes `sheet334.bin` once.

| Executable | N | Additional arguments | Log |
|---|---:|---|---|
| `capture/sheet_continue` | 1 | `--sheet-checkpoint=340` | `capture.log` |
| `probe/sheet_continue` | 1, 2 | `--sheet-checkpoint=252` | `first1.log`, `first2.log` |
| `probe/sheet_continue` | 1, 2 | `--post --sheet-checkpoint=340` | `suffix1.log`, `suffix2.log` |

```sh
python3 -B "$root/benchmark/amr_mhd_donors_check.py" capture.log \
    first1.log first2.log suffix1.log suffix2.log
```

## Original window results on MrCharlie

The one-site reference ran continuously from step 237 through 340. The
two test windows below start at steps 237 and 334, respectively. Across
the windows, 732 and 210 numerical records match the independent reference,
the one-site rerun, the serial twin and the owner path. This includes
stage, rollback, pressure and individual face data after accounting for
the different locality labels and separate memory and residual ledgers.
All nine fields and the CT potential match the serial twin bitwise after
each accepted step. The checker rejected five altered logs with a missing
abort, a missing overdraw check, an incorrect owner, a lost debit or a
damaged stage byte count.

| Quantity | Steps 238–252 | Steps 335–340 |
|---|---:|---:|
| Endpoint | 0.08184488902 | 0.1007094104 |
| RK calls / vetoes restored / RHS evaluations | 24 / 205 / 250 | 7 / 56 / 74 |
| Accepted-state minimum native / trace pressure | 2.787930717e−10 / 0.002175984237 | 4.961308582e−10 / 0.001670857201 |
| Maximum integral drift | 1.776e−15 | 1.776e−15 |
| Maximum magnetic divergence / normal jump | 1.018e−15 / 6.085e−15 | 1.237e−15 / 5.017e−15 |
| Cross-owner requests / debits | 32 / 32 | 16 / 16 |
| Integrated energy credited across owners | 3.0420275123e−6 | 1.3399045168e−6 |
| Ordinary stage payload bytes / buffers | 520,988,368 / 1,000 | 154,210,640 / 296 |
| Additional recovery bytes / packets including controls | 4,233 / 64 | 903 / 24 |
| Peak console proposal vector capacity in bytes | 21,248 | 5,376 |

Steps 238, 247 and 340 each committed 16 remote debits. Step 252
requested no mean transfer across levels and returned 16 corrected coarse
mode sets. The maximum absolute rounded residual over those decisions was
1.18e−16 in fine-cell units. These windows do not exercise two simultaneous
requests against one coarse cell. The mixed mesh stayed fixed. The
intervening steps 253–334 used only the serial reference in the original
window tests. The [continuous check](#continuous-two-owner-check) below
covers these steps on both owners.
No claim is made about the full t = 10 horizon, positivity between
quadrature nodes or entropy production.

### Resource accounting

Count logical scalar fields and action requests and replies. Vector length
metadata, serialization framing and runtime overhead are excluded. One
arm costs 5 bytes in two packets per interval. One vote request costs
4 + 10n bytes for n fine requests. Its reply costs 25 + 9d + 73k bytes
for d accepted mean debits and k corrected coarse mode sets. A decision
and its acknowledgment cost 6 bytes. Thus a successful 16-donor exchange
uses 339 bytes over four packets in addition to arming. The correction
at step 252 used 1,203 bytes over four packets. The table also counts the
insufficient-budget, injected abort and stale-decision probes.

The coarse owner retains 256 × (50 + 144) doubles, or 397,312 bytes,
from its existing stage input. It reuses this allocation between intervals.
For the tested batches the undo vectors held up to 1,280 bytes of entries,
in addition to the reply, and the per-cell budget and quarter-face arrays
used 2,304 bytes. The console figures count retained vector capacities,
including the second reply during the rollback comparison. These are
algorithm storage counts, excluding the base solver, oracle, allocator,
stack frames and HPX temporary buffers. There is no full recovery field
message and no second field snapshot for undo.

The strict build used GNU 13.3 with `-O1 -march=native -fno-fast-math
-ffp-contract=off`. Native snapshot SHA-256 values were
`99eda9911fdb0aca98ad6a503c35d67df78be37f5cad316bb78a693838655030`
at step 237 and
`8d93193d192abd6da13a3f5ae0b7c606e626521e9fd9caae28ce0df50d7516df`
at step 334.

## Continuous two-owner check

The earlier windows left 82 accepted intervals between them. The continuous
run starts once at step 237 and advances both owners and the serial twin
through step 340. It uses the same executable, step-237 snapshot, level
cut and pressure budgets as the window tests. The step-334 snapshot is
absent from the continuous run directory. The coarse worker keeps its
397,312-byte first-stage allocation and refreshes its contents when
the next interval starts. The console still stages the ordinary RK jobs.

To reproduce, build and run the cases above first. Run the same
`probe/sheet_continue` under HPX on two localities with one pinned CPU
worker each. Set the working directory to a fresh directory containing
only a link to `sheet237.bin`. Pass the common arguments above with
`--sites=2 --sheet-checkpoint=340`, omit `--post` and capture both streams
in `$work/continuous.log`. From the original work directory run

```sh
python3 -B "$root/benchmark/amr_mhd_donor_epochs.py" \
    capture.log first2.log suffix2.log continuous.log
```

The [checker](amr_mhd_donor_epochs.py) requires the serial reference,
arming action and owner trajectory in that order for each interval. It
follows the accepted clock, quadrature extrema and their locations,
divergence and normal jump from stage three into the next entry. It
also compares each RK record against the independent serial capture.
The solver checks all nine fields and the CT potential against the
twin bitwise at every acceptance. Both earlier windows must reproduce
their stage, work, proposal and vote records in the continuous run.

For each proposal the checker associates the fine quarter-face with
its physical coarse cell, including the periodic seam. It charges
each request against the remaining budget from that interval's serial
capacity calculation. The abort and commit records must match the
ordered credits, number of distinct debits and epoch. A separate
running sum records the largest absolute difference between total
fine credits and rounded coarse debits integrated over cell volumes.
The per-proposal residual still covers all transfers, including those
among fine cells.

### Continuous results on MrCharlie

The two owners accepted all 103 intervals, reaching t = 0.1007094104.
Every accepted state matched the serial twin bitwise. The maximum change
in a conserved integral was 3.553e−15. Maximum magnetic divergence and
normal jump were 1.242e−15 and 6.085e−15. Checks of the initialized
profile, saved state and accepted steps
sampled 15,482,880 native nodes and 1,720,320 coarse subface nodes,
with minimum pressures of 2.787930717e−10 and 0.001663195135.
The smallest cell-mean density and gas pressure were 0.972465 and
0.0035545. Neither the numerical safeguards nor the time integration
settings changed.

There were 22 accepted recoveries across all retry paths. Solver traffic
including failed trials was 3,067,555,328 logical bytes in 5,888 buffers,
covering 1,472 owner stage evaluations. Exhausted calls accounted for
925,171,680 bytes in 1,776 of those buffers. The worker processed 376,832
cell evaluations, 1,130,496 interface faces and 753,664 cross-owner
mixed edges. The table below counts the extra recovery actions separately.

| Quantity | Steps 253–334 | Full run, steps 238–340 |
|---|---:|---:|
| RK calls / restored vetoes | 109 / 902 | 140 / 1,163 |
| Final proposal votes committed | 14 | 18 |
| Cross-owner fine requests / coarse debits | 240 / 192 | 288 / 240 |
| Debits shared by multiple requests | 48 | 48 |
| Coarse higher-mode corrections in these votes | 96 | 112 |
| Integrated energy transferred across owners | 1.9591438952e−5 | 2.3973370981e−5 |
| Extra recovery bytes / packets including arming and controls | 26,494 / 328 | 31,630 / 416 |

At each of steps 313, 323 and 331, 32 fine requests drew on 16 coarse
donors. Only 16 distinct coarse cells contributed across the run, each
in 15 intervals. The peak absolute running imbalance in the integrated
cross-owner transfer was 5.58e−20. The largest rounded residual of a
single proposal, including fine-to-fine transfers, was 1.18e−16 in
fine-cell units.

The 18 successful vote exchanges alone cost 13,846 logical bytes.
Arming accounted for 515 more bytes. The remaining bytes came from
overdraw, rollback and stale-decision probes. Peak console proposal
vector capacity was 29,696 bytes. At step 308 the worker held 16 debit
and 32 mode edits, or 2,816 bytes of undo entries. The first-stage
allocation stayed fixed. These counts follow the storage and packet
conventions above.

The checker matched 4,601 numerical records on each path against the
independent serial capture and repeated 1,818 and 533 records from the
two earlier windows. It rejected eight altered logs covering missing
and misnumbered arms, a wrong donor count, a changed credit, a missing
commit, a repeated quarter-face, an overspent budget and a broken clock.
The continuously verified interval starts at the saved step 237 on
the fixed two-level mesh. This result does not establish behavior
before that snapshot, on moving refinement boundaries or through t = 10.
