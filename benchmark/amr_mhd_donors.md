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

## MrCharlie results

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
intervening steps 253–334 used only the serial reference in this test.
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
