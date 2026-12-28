# Where the cold CT sheet runs out of pressure

This private test extends the [step-202 rejection](amr_mhd_continue.md#remaining-failure-on-step-202)
of `current_sheet_3d`. On the same W8 binary octree, one extra bounded
retry at fixed cell means reaches 220 accepted steps. A second experiment
permits a conservative transfer of total energy between face neighbors in
one patch. It reaches 237 steps. Neither reaches t = 0.1 or the physical
endpoint t = 10. The driver, solver and defaults are unchanged.

## Why another projection sweep cannot fix step 202

Use the same native Lobatto nodes, the full curl of the CT potential,
synchronized RK DG3 with HLLD, γ = 5/3 and the same cold-cell trigger
(minimum pressure ratio at most 1/64). Let p₀ be pressure computed from
the conserved cell means. This differs from the average of nodal pressures.
The existing edit target is 1/8 of p₀ with a minimum accepted ratio
of 0.99/8 = 0.12375. This criterion applies to a proposed correction.
It is neither a pressure floor nor a condition on every accepted timestep.

[Zala, Kirby and Narayan](https://arxiv.org/abs/2008.08223) treat shape
constraints on polynomial approximations by convex feasibility.
[Piazzon, Sommariva and Vianello](https://arxiv.org/abs/1611.02065) use
nonnegative weights to reproduce polynomial moments. Here the
[small linear program](../tests/amr_mhd_projection_lp.hpp) maximizes
the minimum nodal pressure ratio at fixed density, momentum, CT field
and energy mean. There are 64 constraints and nine free nonconstant
Legendre coefficients. With B the 64 by 9 evaluation matrix and
r the original pressure ratios, the constraints are

    t ≤ r + Bx,     ΔEₘ = xₘ p₀ / (γ − 1).

The saved positive pressures give the initial slack. The simplex
dictionary uses [Bland ordering](https://people.ohio.edu/melkonia/math4620/bland.pdf)
and a hard 512-pivot guard. Every candidate is checked by synthesis and
the original equation of state. An affine synthetic test has exact
minimum 0.05 after flattening.

A nonnegative vector λ with unit sum and Bᵀλ = 0 bounds the minimum
from above by λᵀr. We recover weights from the slack reduced costs
and evaluate these moments independently. For an admissible fit, old
and new sampled total energies are positive. Tensor Lobatto quadrature
integrates products of these quadratic polynomials with each mode.
Each nonconstant coefficient thus has magnitude at most 9 times the
energy mean Ē, using the inverse mode norms and |Pₘ| ≤ 1. We add
18 Ē (γ − 1) ‖Bᵀλ‖₁ / p₀ to the upper bound to account for the
computed residual. A primal-dual gap over 1e−7 aborts the diagnostic.
These are floating-point bounds with a separate 1e−8 decision margin.

In patch 34 cell 2 the maximum at step 202 lies between
0.09451618143447 and 0.09451618143465 to rounding. More iterations of
the fixed-momentum projection cannot achieve 0.12375. The negative
minimum at the first 32-iteration boundary alone would not establish this.

## What changing momentum can recover

[Wu, equation (7)](https://arxiv.org/abs/1802.02278) uses linear
inequalities with auxiliary velocity and magnetic field to characterize
admissible MHD states. Set w = m̄ / ρ̄ and use the nodal magnetic field.
For any positive density, completing the square gives

    E − |m|²/(2ρ) ≤ T = E − w·m + |w|²ρ/2.

T is quadratic with fixed mean Ē − |m̄|²/(2ρ̄). Replacing m by ρw and
E by E + w·(ρw − m) preserves both means, keeps T unchanged and
attains equality at every node. The kinetic energy difference becomes
heat. Applying the same fit to this state therefore bounds what any
positive fluid reconstruction with the same means and fixed CT nodes
can achieve. The coefficient argument applies to T too, since T is
positive for such reconstructions and its mean is at most Ē.

For the step-202 cell the attainable ratio rises to 0.13383085020126.
Of 32 cold cells, 16 use only the energy fit and 16 use the velocity
change as well. The minimum after correction is 0.13383085. The solver
accepts on attempt 3 (zero based), at dt = 0.0012663215331914835.
By step 221, patch 34 cell 2 has a fixed-momentum optimum near
0.06230907771517 and even the auxiliary-velocity upper bound is
0.06429985468770. The [mean-preserving test](../tests/amr_mhd_projection_balance.hpp)
declines the proposal. This establishes a limit of the specified sampled
correction at fixed means. It does not rule out other timestep choices.

## Optional energy transfer

[Liu, Buzzard and Zhang](https://arxiv.org/abs/2402.15645) optimize
total energy averages to enforce internal-energy positivity in a
semi-implicit gas dynamics discretization. I found no close precedent
for the combination of this CT pressure bound and a same-patch
transfer on a mixed mesh. No positivity guarantee carries over.

The private `--patch-transfer` flag permits a change of energy mean
only after the velocity bound falls short by more than 1e−8. The
receiver keeps its original momentum and fitted energy modes. Writing
U = p₀/(γ − 1), r* for the fitted minimum and a = 1/8, the receiver
requests U (a − r*)/(1 − a). This accounts for the increase in its
own p₀. The requested energy density cannot exceed U/7. The donor
limit is its own U times min(a, max(0, r* − a)), using the current
profile or a conservative energy fit for additional headroom.
Contributing donors and receivers must meet 0.12375 relative to
their updated means, with the usual density guard.

Each fine 2×2×2 patch processes cells in flat-index order and tries the
three adjacent cells in x, y, z order. A donor debit matches a receiver
credit at equal volume 1/4096. There are no cross-patch requests. Layout
and traversal order can affect the answer. The greedy search does not
establish optimality over the patch or a larger stencil. Distribution
changes which locality computes the subsequent fluxes. The proposing
test still has the complete mesh on locality zero.

At step 221 a probe without donor refitting lacked 0.001492660568 in the
first receiver. With refitting, 16 receivers used 32 donors over 32 faces.
The integrated energy moved was 5.8307053431e−6. The largest receiver
increment in energy density was 0.001492660568. The largest absolute
sum of rounded energy-density changes on a patch was 6.939e−18. Only
this one accepted interval exchanged energy. At step 238 the final
trial had 16 invalid native samples, with minimum pressure −1.180513e−6
at patch 34 cell 2 node 42 and dt = 4.728631594e−6. The restored
cell required a transfer again, with an upper bound of 0.06581751454.
The allowed neighbors fell short by 0.0003598191985 in energy density.
The test discarded the entire proposal before installing it.

## Reproduce

Use the strict CPU build and the standalone CMake file in the
[continuation recipe](amr_mhd_continue.md#reproduction). Keep the
32-block log from that run as `old.log`. From the repository root,
point `recipe` at that standalone CMake file. Use the same compiler,
HPX and floating-point options throughout.

```sh
root=$PWD
work=$(mktemp -d)
cp "$recipe" "$work/CMakeLists.txt"
for test in seed pressure
do
    build="$work/$test"
    python3 -B "benchmark/amr_mhd_$test.py" "$build/observed"
    cmake -S "$work" -B "$build" -Drepo="$root" -DCMAKE_BUILD_TYPE=Release
    cmake --build "$build" --target sheet_continue --parallel 2
done
cd "$work"
```

Launch the following executables from that same working directory
with the indicated HPX locality count and one worker per locality.
Each row uses `--sustain=current_sheet_3d --solver=hlld --mixed-retry`
and `--sites=N` matching the launch. Capture both output streams together.
Two localities run a serial reference alongside the distributed solver.
All five runs intentionally exit with the rejected-timestep diagnostic.

| Executable | N | Additional arguments | Log |
|---|---:|---|---|
| `seed/sheet_continue` | 2 | `--sheet-checkpoint=202` | `seed.log` |
| `pressure/sheet_continue` | 1 | `--sheet-checkpoint=320` | `fixed1.log` |
| `pressure/sheet_continue` | 2 | `--sheet-checkpoint=320` | `fixed2.log` |
| `pressure/sheet_continue` | 1 | `--sheet-checkpoint=320 --patch-transfer` | `transfer1.log` |
| `pressure/sheet_continue` | 2 | `--sheet-checkpoint=320 --patch-transfer` | `transfer2.log` |

The seed run creates `sheet201.bin` only if absent. This 4,313,096-byte
same-build scratch file contains the time, modal fields and CT potential
on the fixed layout. Keep it private to the experiment. Loading uses
the existing grid restore and rejects wrong times, short reads and
trailing data. The test compares the uninterrupted step-202 trajectory,
including both failed calls and the earlier projection records, with
the restarted one. Accepted-step counts are absolute. The new traffic
and retry counters begin at the restored boundary.

```sh
python3 -B "$root/benchmark/amr_mhd_pressure_check.py" "$old_log" seed.log \
    fixed1.log fixed2.log transfer1.log transfer2.log
```

Here `old_log` is the absolute path of `old.log`. Keep placement within
the reserved cores. On MrCharlie the final paired continuations used
the same-host HPX launch environment with `HWLOC_COMPONENTS=linux,stop`,
`OMPI_MCA_pml=ob1`, `OMPI_MCA_btl=self,vader` and
`OMPI_MCA_mtl=^ofi,psm,psm2`. The application uses HPX actions only.

## Checks

Each new proposal runs only after the existing attempts have failed.
It permits one additional solver call with the original limit of 12
trials. The test injects an exception after installing the proposal,
restores the edited coefficients by swaps, then exercises the solver.
The serial proposal is compared against the unadvanced peer. The
existing stage observer verifies rollback and checks every RK entry,
completed stage and restored state at 147,456 native and 16,384
coarse subface samples. A completed solver step compares both paths'
fields, potential, timesteps and counters. Every proposal checks all
samples and verifies unchanged CT divergence and normal jump. Terminal
failures preserve the previous accepted counters.

The checker compares the exact RK, projection and pressure diagnostics
across the standalone one-site run and both paths of the two-site run.
It also requires the same owner costs through the first changed proposal.
Only a completed third stage counts an energy transfer as accepted.
Costs use the [existing logical payload definition](amr_mhd_continue.md#work-accounting).
The linear program uses a 65×20 double dictionary per active fit,
10,400 bytes plus labels and temporaries. The largest retained edit
capacities were 7,168 bytes at fixed means and 8,192 bytes with
transfers. These sizes exclude the reference mesh and solver storage.

## MrCharlie results

The original run and seed capture agreed on 6,914 records. Through
step 202's original projection exhaustion the restored path matched
84 serial and 112 distributed records, including owner work. Through
the bound at step 221 the two variants matched 648 serial and 990
distributed records. Each paired run matched the independent one-site
diagnostics exactly. Both final rollbacks had a maximum magnetic cache
reprojection difference of 2.776e−17 from the unadvanced peer.

The following counts start **after step 201** and include the failed
interval. The original column covers only its failed step 202. The
grid has 2,304 cells, 1,024 coarse/fine subfaces and two equally sized
owners. Refinement checks every fourth step kept that layout.

| Work per path | Original | Fixed means | Transfer permitted |
|---|---:|---:|---:|
| Last accepted step | 201 | 220 | 237 |
| Time | 0.06938035388670334 | 0.07339826276238942 | 0.07663042547773954 |
| New accepted steps | 0 | 19 | 36 |
| Solver calls | 2 | 26 | 50 |
| Timestep trials | 24 | 252 | 482 |
| Halvings followed by a trial | 22 | 226 | 432 |
| First-stage vetoes and matching rollbacks | 24 | 233 | 446 |
| Completed stages | 0 | 57 | 108 |
| Cell evaluations per owner | 27,648 | 334,080 | 638,208 |
| Interpatch solves per owner | 46,080 | 556,800 | 1,063,680 |
| Edge sums per owner | 73,728 | 890,880 | 1,701,888 |
| Cross-owner mixed sums per owner | 768 | 9,280 | 17,728 |

| Logical bytes / buffers | Original | Fixed means | Transfer permitted |
|---|---:|---:|---:|
| Successful trials | 0 / 0 | 284,776,104 / 228 | 539,575,776 / 432 |
| Rejections in accepted intervals | 0 / 0 | 1,105,283,912 / 884 | 2,170,553,168 / 1,736 |
| Terminal rejection | 119,997,888 / 96 | 59,998,944 / 48 | 59,998,944 / 48 |
| Total | 119,997,888 / 96 | 1,450,058,960 / 1,160 | 2,770,127,888 / 2,216 |

The transfer path spent 2,230,552,112 logical bytes on rejected trials.
Both variants used the same four buffers per stage and 46,080 extra
bytes for the first face plan per call. The added local fits and energy
transfers introduced no messages. These costs cover different physical
intervals and establish no speedup.

On the transfer path, the minimum density and pressure of accepted cell
means were 0.984108 and 0.00393024. The largest drift from the initial
conserved integrals was 5.218e−15. Maximum divergence and normal jump
were 1.180e−15 and 5.295e−15. Across all solver entries, completed stages
and rollbacks, the lowest native and subface pressures were 3.12630e−10
and 0.002306642. The corresponding maximum call-relative drift,
divergence and normal jump were 8.549e−15, 1.240e−15 and 5.403e−15.
Rejected states had 333,062 invalid native sample visits and zero invalid
subface visits. All existing 2e−12 checks remained in force.

The checker rejected a missing owner record, a missing rollback, a
changed transfer amount on one path, a wrong terminal byte count and
a zero transfer amount on all paths. Regeneration reproduced both sets
of instrumented sources. The 79 project dependencies matched the
integrated snapshot at `a121c7c2` with these private files overlaid.
The evidence covers sampled positivity on one cut. It leaves convergence,
accuracy of modified subcell motion, pressure between nodes, other
partitions and longer evolution open.
