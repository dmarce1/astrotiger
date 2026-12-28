# Continuing the cold CT sheet beyond step 176

This private test keeps the [step-172 failure and projection control](amr_mhd_stages.md)
in place. It advances the same periodic W8, block-2, binary octree with
synchronized RK DG3, HLLD, CT and γ = 5/3. The grid has 256 coarse and
2,048 fine cells, with 1,024 coarse/fine subfaces. The initial refinement
and subsequent four-step checks are unchanged. Distribution starts from
a copy of the accepted step-171 state. The second HPX locality handles
remote work only for the paired intervals.

## Physical and numerical checks

[Guillet et al., §4.3](https://ifm.mathematik.uni-wuerzburg.de/~klingen/ewExternalFiles/Guillet_et_al_2018.pdf#page=11)
check positivity at volume and face samples during Runge–Kutta evolution.
[Motzkin and Schoenberg](https://doi.org/10.4153/CJM-1954-038-x)
describe successive projections for linear inequalities. Neither result
guarantees positive pressure here. The [existing experimental correction](../tests/amr_mhd_projection.hpp)
keeps density, momentum, magnetic curl and total energy mean fixed.
It changes only higher energy modes in selected cells after a real veto.

The ordinary solve and each proposed correction allow 12 trials each.
The existing fine and mixed proposals run first. Only then can the
extended fine projection add one more solve. The control allows eight
32-iteration blocks per cold fine cell. The minimum required pressure
remains 99% of one eighth of the pressure of the mean conserved state.
This criterion applies to a proposed edit. It does not floor the pressure
during evolution. The original solver receives t = 10 as its endpoint.
The harness stops on rejection, at 320 accepted steps, or at the first
accepted interval reaching t ≥ 0.1. The longer projection experiment
below uses a 224-step cap.

The [checker](amr_mhd_continue_check.py) uses the original one-site
stage audit, unmodified two-site control and step-176 probe. It compares
the replayed RK history through the original veto and both paths through
step 176. It then checks every paired interval, including those first five.
The serial and distributed solvers use identical timesteps and compare
all nine modal fields and the CT potential bitwise on acceptance. Stage
extrema, integration errors, trial and rollback records, and projection
diagnostics must agree. For each solver entry, completed stage and rollback,
the stage observer checks 147,456 native samples and 16,384 coarse subface
samples for admissibility, and enforces the existing 2e-12 conservation,
divergence and normal-jump limits. Vetoed trials are scanned separately.
Every rollback compares saved fluid coefficients and potentials bitwise.
High magnetic modes are reconstructed from the restored potential.

## Work accounting

The [census](../tests/amr_mhd_stage_work.hpp) counts the work assigned
to each locality at solver entry. For this synchronized mesh every patch
participates. Cells and patch-interior faces belong to their patch.
The left patch owns a shared face solve. A split line counts once, assigned
to the first coarsest incident patch in quadrant order. The checker matches
this plan against the nonlocal solver counters at every attempted stage,
including the stage that caused a veto. It rejects incomplete batches.
Locality zero also updates the whole grid, checks admissibility, synchronizes
traces and coordinates retries. The census covers the partitioned operations
only. It gives no elapsed-time or overall load balance estimate.

Logical bytes and buffers count HPX request and reply payloads once between
sites. The edge batch includes boundary lines. Remote patch-interior line
sums return with the patch reply. Rejected trials include unsuccessful
timesteps inside a call that eventually accepts. Exhausted calls count
only full sets of 12 rejections. The summary through acceptance includes
the work of those calls when a later correction succeeds. A terminal
rejection has its own traffic total.

## Reproduction

Retain the three [original logs](amr_mhd_stages.md#reproduce) from the
same strict CPU build inputs. At the repository root create a separate
directory for the continuation.

```sh
root=$PWD
work=$(mktemp -d)
python3 -B benchmark/amr_mhd_continue.py "$work/build/observed"
```

Save the following as `$work/CMakeLists.txt`.

```cmake
cmake_minimum_required(VERSION 3.22)
project(sheet_continuation LANGUAGES C CXX)
set(CMAKE_CXX_STANDARD 23)
find_package(HPX CONFIG REQUIRED)
find_package(HDF5 REQUIRED COMPONENTS C CXX)
find_library(OCTOII_STACKTRACE_LIBRARY NAMES stdc++exp stdc++_libbacktrace HINTS ${CMAKE_CXX_IMPLICIT_LINK_DIRECTORIES} REQUIRED)
include_directories("${repo}/include")
add_compile_options(-Wall -O1 -g0 -march=native -fno-fast-math -ffp-contract=off)
set(obs "${CMAKE_CURRENT_BINARY_DIR}/observed")
add_executable(sheet_continue "${obs}/observed_mhd.cpp" "${obs}/continuation.cpp"
    "${repo}/src/chemistry.cpp" "${repo}/src/amr_parallel.cpp"
    "${repo}/src/amr_magnetic_launch.cpp" "${repo}/src/amr_collectives.cpp")
target_include_directories(sheet_continue PRIVATE "${repo}/src" "${repo}/tests"
   "${repo}/include/third_party")
target_link_libraries(sheet_continue PRIVATE HPX::hpx HDF5::HDF5 siloh5 ${OCTOII_STACKTRACE_LIBRARY})
```

```sh
cmake -S "$work" -B "$work/build" -Drepo="$root" -DCMAKE_BUILD_TYPE=Release
cmake --build "$work/build" --target sheet_continue --parallel 2
```

Use the HPX launcher on two CPU localities with one worker each.
Run `$work/build/sheet_continue` with `--sites=2 --sustain=current_sheet_3d`,
`--solver=hlld --mixed-retry --sheet-checkpoint=320`. Capture both output
streams in `$work/continue.log`. With `prior` set to the original log directory,
run the comparison even if the solver reports an exhausted timestep.

```sh
python3 -B benchmark/amr_mhd_continue_check.py "$prior/audit.log" "$prior/control.log" \
    "$prior/probe.log" "$work/continue.log"
```

### Longer projection after the step-184 veto

To test whether the iteration budget is binding again, preserve exactly
the same trajectory through 183 accepted steps. Only after exhaustion of
the ordinary, fine and any mixed retries starting at that point, permit
up to 32 blocks of 32 iterations on the same cold fine cells. The original
blocks are included in this bound. The extra trial still permits only
one solver call and uses the same pressure requirement and margin checks.
No magnetic or mean coefficients change in the proposal. A projection
iterate is scratch data. A negative intermediate value is never installed
in the solver.

Generate a second executable in a fresh directory.

```sh
long=$(mktemp -d)
cp "$work/CMakeLists.txt" "$long/"
python3 -B benchmark/amr_mhd_continue.py --extended "$long/build/observed"
cmake -S "$long" -B "$long/build" -Drepo="$root" -DCMAKE_BUILD_TYPE=Release
cmake --build "$long/build" --target sheet_continue --parallel 2
```

Run `$long/build/sheet_continue` with the same HPX settings and
`--sheet-checkpoint=224` in place of 320. Capture both streams in
`$long/continue.log`.

```sh
python3 -B benchmark/amr_mhd_continue_check.py "$prior/audit.log" "$prior/control.log" \
    "$prior/probe.log" "$work/continue.log" --extended "$long/continue.log"
```

## Control result on MrCharlie

The eight-block control accepted 183 steps to t = 0.065911076917709713.
Step 184 exhausted the ordinary, fine-only and mixed proposals, each
with 12 rejected trials. On the last trial of each call, dt was
5.200611959e-6. The 16 invalid native samples included the minimum
pressure −1.522019951e-6 at patch 187 cell 3 node 40. All coarse
subface samples were admissible there. The coldest restored native
pressure was 4.118327222e-7 at patch 265 cell 1 node 36. The largest
difference between a freshly projected magnetic mode and the unadvanced
cache was 2.776e-17.

The fine projection selected 32 cold cells. Sixteen passed within the
initial 32 iterations. None of the other 16 passed within eight blocks.
The first of those was patch 34 cell 2, with a pressure minimum at node
43, anchor pressure −0.00813034636, and mean-state pressure 0.0136577091.
Its minimum pressure ratio reached 0.03961231 at block two, 0.12094801
at block seven and 0.12132733 at block eight. All fell short of 0.12375.

An invalid intermediate used to print `ratio32=1`. The failed margin
carried its default ratio, while its failure flag still prevented
acceptance. [The diagnostic](../tests/amr_mhd_projection.hpp) now
recomputes the minimum from all 64 current samples in that case and
checks finite density and pressure. The checker compares all earlier
physical and owner records and the first eight blocks across the two
runs, excluding this corrected output field from the historical comparison.

Through step 183 the minimum mean density and pressure were 0.988407
and 0.00393822. The minimum accepted native and subface pressures were
4.620545757e-10 and 0.002591046456. Maximum absolute drift among the
eight totals, modal divergence and normal jump were 5.329e-15, 6.939e-16
and 5.833e-15 respectively. The 41 successful retries included 1,760
cumulative cell edits, 128 coarse edits and five mixed recoveries. Peak
retained edit capacity was 12,288 bytes.

## Extending the projection budget

At step 184 the recomputed ratio for patch 34 cell 2 after 32 iterations
was −0.01344095965. This was an inadmissible scratch polynomial.
At block eight its ratio remained 0.12132733 on both paths. Block nine
reached 0.12386708, above the unchanged 0.12375 requirement. All 16
previously exhausted fine cells supplied eligible corrections. After
rechecking the mesh, the two solvers accepted the interval. The
additional proposal uses the original fine edits and these newly
qualified fine cells. It does not retain the failed coarse edits.

Another projection at step 189 recovered 16 fine cells. The first
exhausted cell reached 0.12411854 in block two. The extended test
accepted 201 steps to t = 0.06938035388670334, with 46 recoveries,
1,968 cumulative edits including 160 coarse edits, and six mixed
recoveries. The peak retained edit capacity remained 12,288 bytes.
The minimum density and pressure of accepted means were 0.987073 and
0.00393538. The lowest accepted native and coarse subface pressures
were 4.620545757e-10 and 0.002491018973. Maximum absolute drift, modal
divergence and normal jump through acceptance were 5.329e-15, 9.081e-16
and 5.833e-15.

### Remaining failure on step 202

Both paths exhausted the ordinary and fine-only calls at
dt = 4.9633016104e-6. The last trials each had 48 invalid native samples
and no invalid subface samples. The ordinary trial's pressure minimum
was −2.623714389e-6 at 265/1/7. The fine trial's was −2.625301498e-6
at 272/0/4. The restored native minimum was positive at 1.216219718e-9
at 144/0/4. The corresponding coarse subface minimum was 0.002491019.
No coarse correction or extended fine proposal qualified for a further
solver call. The terminal rollback's maximum magnetic reprojection
difference was 2.776e-17.

Of 32 cold fine cells, 16 exhausted the extended budget. In the first
one, patch 34 cell 2, the coldest node was 8. Its saved pressure was
1.216219750e-9, with positive anchor pressure 0.01815238 and mean-state
pressure 0.01377415. The minimum pressure ratio among its nodes was
−0.00755286 after block one, 0.04560199 after block eight, 0.08104777
after block 19, and 0.07743187 after block 32. The block-end values
oscillated well below 0.12375. This observation establishes exhaustion
of the tested budget. It does not prove infeasibility of the constraints
or justify decreasing the acceptance threshold.

## Paired interval costs and checks

These counts start immediately after step 171, including the attempts
at step 172. Each locality handled 1,152 cells, 1,728 patch-interior face
solves, 1,920 interpatch solves and 3,072 edge sums per stage. Of its 256
mixed-level edge sums, 32 crossed owners. The remote patch batch carried
160 donor cells and 864 fused interior edge sums. The separate boundary
batch handled 2,208 edges with 279,460 logical bytes in two buffers.
Each stage transferred four buffers in total. The first stage of each
solver call cost 5,042,152 bytes, including a 46,080-byte face plan.
Every subsequent stage of that call reused the plan at 4,996,072 bytes.

| Per path | Eight blocks | Longer projection |
|---|---:|---:|
| Accepted paired intervals | 12 | 30 |
| Solver calls | 19 | 45 |
| Timestep trials | 174 | 412 |
| Halvings followed by another trial | 155 | 367 |
| First-stage vetoes and matching rollbacks | 162 | 382 |
| Completed stages | 36 | 90 |
| All stages including vetoes | 198 | 472 |
| Cell evaluations per owner | 228,096 | 543,744 |
| Interpatch solves per owner | 380,160 | 906,240 |
| Edge sums per owner | 608,256 | 1,449,984 |
| Cross-owner mixed sums per owner | 6,336 | 15,104 |

| Disjoint traffic | Eight blocks, bytes / buffers | Longer projection, bytes / buffers |
|---|---:|---:|
| Accepted trials alone | 179,858,592 / 144 | 449,646,480 / 360 |
| Rejected trials in accepted intervals | 630,242,352 / 504 | 1,790,575,216 / 1,432 |
| Terminal rejected interval | 179,996,832 / 144 | 119,997,888 / 96 |
| Total | 990,097,776 / 792 | 2,360,219,584 / 1,888 |

Of the rejected work in accepted intervals, exhausted calls accounted
for 239,995,776 bytes in 192 buffers and 779,986,272 bytes in 624 buffers
respectively. The extended run spent about 81% of its logical traffic on
rejected trials including the terminal interval.

Serial and two-locality records agreed exactly within each experiment.
Each veto happened before completion of stage one. The extended paired
audit recorded 899 state scans per path, including 289,724 invalid native
sample visits across the rejected states and zero invalid subface visits.
All entries, completed stages and rollbacks passed. The minimum sampled
pressures there were 4.106320802e-10 and 0.002491017857. Maximum
call-relative drift, divergence and normal jump were 6.661e-15,
1.179e-15 and 5.696e-15. The checker rejected four altered logs with
a missing work record, changed byte count, missing peer rollback or
restored invalid ratio sentinel.

Neither budget reached t = 0.1 or the physical endpoint t = 10. These
tests establish sampled admissibility on the accepted trajectory only.
They leave convergence, positivity between nodes, other partitions and
long-term stability open. The public driver and numerical defaults remain
unchanged.

The control used the original projection header on `90747abf`. The
follow-up used the revised header in this change and a fresh build with
the extended flag. Regenerating the default observation units produced
byte-identical translation units to the control. The header diagnostic
change accounts for the corrected ratio described above. All 74 project
dependencies of the follow-up matched the integrated source snapshot
at `9814ac21` with these private files overlaid.
