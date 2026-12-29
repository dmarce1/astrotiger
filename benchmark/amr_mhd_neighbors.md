# Extending the cold CT sheet across patch faces

The [previous pressure test](amr_mhd_pressure.md) stopped at step 238.
Its same-patch donors could not supply enough energy to a cold cell
at the interface of the two mesh levels. This private follow-up keeps
the accepted state at step 237, the existing pressure criterion and
the 12-trial limit of each solver call. The new choice concerns which
face neighbors may contribute to a rejected interval's final proposal.

## Method and limits

[Guermond, Nazarov and Popov](https://people.tamu.edu/~guermond/PUBLICATIONS/Guermond_Nazarov_Popov_CMAME_2023.pdf#page=9)
describe local conservative flux corrections for hyperbolic systems.
[EBChombo's AMR algorithms](https://davis.lbl.gov/APDEC/old/designdocuments/ebamrtools.pdf#page=8)
account for redistribution across levels and coarse/fine fluxes.
[Liu, Buzzard and Zhang](https://arxiv.org/abs/2402.15645) constrain
total-energy averages to retain positive internal energy in gas dynamics.
I found no direct guarantee for the combination here, which uses
synchronized RK DG3, HLLD and CT on the binary periodic W8 sheet.

Run the existing attempts first. For a final retry, the
[pressure bound](amr_mhd_pressure.md#what-changing-momentum-can-recover)
must exclude the 0.12375 target at fixed cell means before a receiver
can request energy. The original high-mode energy and velocity
corrections remain available. The transfer changes only total energy.
Every density coefficient and the magnetic field remain unchanged
during the correction. No pressure floor is introduced.

The [proposal](../tests/amr_mhd_projection_neighbors.hpp) prepares all cold
fine cells before spending from any donor. It first tries the three
internal faces in x, y, z order, then opposite same-level neighbors
with periodic wrapping. In this layout, at most one face of a fine
cell abuts a coarse cell, in the x direction. Try that donor last.
Only a direct face neighbor can contribute. Receivers cannot donate.
The original fine-donor energy fit can free headroom. Coarse donors
keep their higher modes and must have spare pressure on all 64 native
and 64 coarse subface nodes before a debit. A cold coarse cell already
selected for correction cannot meet this donor criterion.

For positive pressure p₀ evaluated from the original donor means, let
r be the smallest sample pressure divided by p₀. The maximum donor
energy-density debit is

    [p₀ / (γ − 1)] min(1/8, max(0, r − 1/8)).

A cell participating on more than one face has a single remaining
budget. For a fine energy-density credit q, debit q from an equally
sized donor or q/8 from a coarse donor. The fine volume is 1/4096,
the coarse volume 8/4096. Only active leaves at the same physical
time participate. The code checks the sum of rounded mean changes,
weighted by 1 or 8, against 2e−15 before applying edits. It then
checks the updated pressure ratios with each new p₀, including all
coarse donor subfaces. The test exercises each proposed edit through
an injected abort and rollback before the real step. A shortage
discards the whole proposal. Transfer totals include only intervals
that complete stage three.

The existing diagnostic has the full grid on the first locality.
Transfer planning there requires no additional HPX messages. Both
reference paths record the two-owner synchronized Morton cut for
comparison. A pair crossing a patch boundary need not cross that cut.
Owner traffic covers actual patch, face and edge work, including
rejected attempts. Distributed allocation of donor capacity remains
untested. Different patch sizes, orderings or choices of donor may
change the result. The greedy allocation can change local entropy
and gives no discrete entropy or convergence guarantee. Sampled
positivity does not imply positivity between nodes.

## Reproduction

Use the [standalone CMake recipe](amr_mhd_continue.md#reproduction)
and preserve the prior test's [step-201 seed and standalone transfer log](amr_mhd_pressure.md#reproduce)
as `seed201` and `old_log`, both absolute paths. Use the same compiler,
strict floating point and build environment. From the repository root,
with `recipe` pointing to that CMake file, generate three private builds.

```sh
root=$PWD
work=$(mktemp -d)
cp "$recipe" "$work/CMakeLists.txt"
for kind in capture fine mixed
do
    case "$kind" in
        capture) flag=--capture ;;
        fine) flag=--fine-only ;;
        mixed) flag= ;;
    esac
    build="$work/$kind"
    python3 -B benchmark/amr_mhd_neighbors.py $flag "$build/observed"
    cmake -S "$work" -B "$build" -Drepo="$root" -DCMAKE_BUILD_TYPE=Release
    cmake --build "$build" --target sheet_continue --parallel 2
done
cd "$work"
ln -s "$seed201" sheet201.bin
```

Launch each executable in that directory using HPX with one worker
per locality. Use `--sites=N` to match the launch plus
`--sustain=current_sheet_3d --solver=hlld --mixed-retry --patch-transfer`
and the listed `--sheet-checkpoint` value. Capture both output streams.
Each two-locality run also advances a separate serial mesh and requires
bitwise agreement of the fields and potential after every accepted step.
A repeated four-step adaptation check keeps this mixed mesh fixed.

| Executable | N | Checkpoint | Log |
|---|---:|---:|---|
| `capture/sheet_continue` | 1 | 320 | `capture.log` |
| `fine/sheet_continue` | 1 | 320 | `fine1.log` |
| `fine/sheet_continue` | 2 | 320 | `fine2.log` |
| `mixed/sheet_continue` | 1 | 448 | `mixed1.log` |
| `mixed/sheet_continue` | 2 | 448 | `mixed2.log` |

The capture run creates `sheet237.bin` before reproducing the original
rejection. Both fine-only controls must reject the same step. The
mixed runs keep t = 10 as the original CFL endpoint and stop at the
first completed step reaching t ≥ 0.1, a rejection, or 448 steps.
The checkpoint limit affects only the number of accepted steps.

```sh
python3 -B "$root/benchmark/amr_mhd_neighbors_check.py" "$old_log" capture.log \
    mixed1.log mixed2.log fine1.log fine2.log
```

## MrCharlie results

The mixed runs reached **t = 0.10001099685663899 on step 334**.
This is the first accepted step past 0.1. The physical endpoint t = 10
remains untested. All costs below start after the step-237 seed at
t = 0.07663042547773954. The W8 octree has 2,304 leaf cells and 1,024
coarse/fine subfaces.

The original same-patch run and the capture agreed on 1,250 records.
The independent fine-only run and both paired paths reproduced the
step-238 veto after 12 failed trials, with the same rollback records.
At fine coordinate (4,3,0), patch 34 cell 2, the request in energy
density was 0.00164933475567. Two local neighbors supplied
0.00123179173609 and 0.00005772382111 in the tentative plan. The
remaining same-level neighbors could not cover the 0.00035981919847
deficit. No part of the failed plan was committed. The mixed plan
used the adjacent coarse cell (1,1,0) in patch 0, debiting one eighth
of that deficit in energy density. Its pre-debit minimum pressure
ratios were 0.711294 on both the native and subface samples. The
coarse budget of 0.00076148256732 exceeded the required debit.

The successful continuation matched the independent one-site run on
4,632 records for each path, including attempted steps, edits and
rollbacks. A separate 320-step pilot ended at t = 0.09718471149 and
matched the first 3,844 records. The [checker](amr_mhd_neighbors_check.py)
reconstructed adjacency with periodic wrapping, summed coarse debits
against the shared capacities and reconciled the rounded balances with
the accepted transfer counts. It rejected five corrupted traces covering
a nonadjacent donor, a coarse overspend, an incorrect total debit, a
wrong cross-owner pair count and a wrong work payload.

Seventeen accepted proposals moved 1.7623858504e−4 integrated energy.
There were 512 receiver and 1,024 donor uses, counting each cell once
per proposal. Of 1,072 pairs, 496 crossed patch boundaries. These moved
3.7006072999e−5 energy, including 2.2633466465e−5 from 272 coarse/fine
pairs. The largest absolute volume-weighted residual in fine-cell
units was 1.180e−16. **No donor pair crossed the owner cut** in this
layout. Remote solver work was nonzero throughout.

| Work since step 237 | Fine-only veto | Mixed continuation |
|---|---:|---:|
| Accepted steps | 0 | 97 |
| Solver calls | 1 | 133 |
| Trials | 12 | 1,204 |
| Halvings followed by another trial | 11 | 1,071 |
| First-stage vetoes and matching rollbacks | 12 | 1,107 |
| Completed RK stages | 0 | 291 |
| Cell evaluations per owner | 13,824 | 1,610,496 |
| Interpatch face solves per owner | 23,040 | 2,684,160 |
| Edge sums per owner | 36,864 | 4,294,656 |
| Mixed edge sums across owners per owner | 384 | 44,736 |
| Successful trials, logical bytes / buffers | 0 / 0 | 1,453,856,952 / 1,164 |
| Rejected trials, logical bytes / buffers | 59,998,944 / 48 | 5,536,780,344 / 4,428 |
| All trials, logical bytes / buffers | 59,998,944 / 48 | 6,990,637,296 / 5,592 |

These are different physical intervals. Roughly 79% of the mixed run's
[logical payload](amr_mhd_continue.md#work-accounting) went to rejected
trials. A stage used four buffers and 4,996,072 bytes plus 46,080 bytes
at the first stage of each call. The largest retained edit and donor
vector capacities totaled 28,672 bytes. That excludes the temporary
layout and partition census, linear-program workspace, solver storage
and the reference mesh.

Minimum density and pressure of accepted means were 0.972827 and
0.00358316. Maximum absolute drift from the initial integrals, magnetic
divergence and normal jump in the accepted-state checks were 3.553e−15,
1.242e−15 and 6.085e−15. Across all solver entries, completed stages
and restored states, the minimum native and coarse subface pressures
were 2.787930717e−10 and 0.001663195135. The corresponding maximum
call-relative drift, divergence and jump were 5.329e−15, 1.325e−15
and 6.085e−15. Rejected states had 781,894 invalid native sample visits
and no invalid coarse subface samples. The 2e−12 checks were unchanged.

The strict CPU build used the private source overlay on `14298ad5`.
Regeneration reproduced all three test variants. The five unchanged
objects were reused after checking their inputs and the generated solver
units. All 80 project dependencies matched the overlay on `26b40085`.
The public driver, initialization, acceptance criteria and solver remain
unchanged.
