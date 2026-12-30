# Cold restart of a subcycled 3D CT wave

This two-locality HPX test uses the production version-4 HDF5 checkpoint
and the existing modal DG3 Alfvén wave. It changes the cut at a synchronized
regrid and checks two subsequent coarse intervals against an uninterrupted
run and an independent serial calculation. It covers RK3 and ADER with
HLLD, base width 4, ratio 2 and up to two refined levels. A second
[restart before partial coarsening](#restart-immediately-before-partial-coarsening)
follows both integrators through coarsening and another change of owners.

[AMReX's checkpoint example](https://amrex-codes.github.io/amrex/tutorials_html/GuidedTutorials.html)
reconstructs the distribution on restart and compares against a continuous
solution. [Balsara (2001)](https://arxiv.org/abs/astro-ph/0112150) describes
the electric-field correction needed during magnetic subcycling.
[Stone et al. (2020)](https://doi.org/10.3847/1538-4365/ab929b) explain why
overlapping edges need consistent EMFs across levels. I found no exact
precedent for this combined restart and late-rejection test. It uses the
existing OctoII solver, checkpoint format and electric batch protocol.

## What is compared

1. The writer runs a serial control with distributed work disabled, then a
   two-locality control. Each advances one step of length 2⁻¹⁷ on 120 cells
   and remaps to 176 cells. Splitting the finest box into two patches
   keeps both localities active on fine-only stages. The two-locality run
   checkpoints after the remap and continues without reloading.
2. In a new process the reader loads the two-locality run's checkpoint and
   verifies its clock, patch order, background, every fluid and magnetic
   mode and every potential coefficient against the serial record. It
   does not initialize the wave. Only the writer constructs the oracle.
3. After an intermediate child step, the reader truncates a real electric
   response by one double. The step must fail with the reply-size error.
   The test then checks the saved counters and rereads the reference to
   compare every restored coefficient bitwise.
4. On the next attempt the reader asks for twice the target step and
   inserts a nonfinite value into one late request. The peer must return
   an empty batch, triggering the ordinary physical veto and a half-step
   retry. The following step runs without faults. Both accepted steps must
   match the serial control. The comparison includes the incident edge
   coefficients at every cross-owner face during the accepted stages and
   the CT extrema for stage starts, intermediate ticks and closing ticks.

The reference file is a test-only stream. It holds endpoint states and
paired edge coefficients in solver order, so the reader compares values
as they arrive using at most one cell's 144 doubles of scratch space for
each comparison. A trailing byte is an error. The stream is never used to
set grid values. The fixture removes all its HDF5 files and serial
records at the end.

The production driver still owns the full staged grid. A change of cut
moves the evaluation of patches and edges. There is no persistent remote
field store to migrate, no in-flight checkpoint and no peer failure.
The checkpoint stores the patch layout without a cut.
The test counts same-level cells reassigned across the regrid separately
from the measured HPX jobs. At each accepted step it checks the remote
cell count and the number of interior edge sums from the patch extents.
It also counts logical request and reply bytes and buffers for each
electric batch, including the empty veto response. These are application
payloads and exclude HPX framing, configuration and file I/O.

## Reproduction

Use an HPX-enabled CPU build with `BUILD_TESTING` and a two-locality
`OCTOII_AMR_LAUNCHER` as in [distributed MHD](amr_mhd_distributed.md).
Use one HPX worker per locality, the same compiler and strict floating
point settings for all launches.

```sh
cmake --build "$build" --target check_amr_mhd_owners
ctest --test-dir "$build" -V -R '^AmrDistributed[.](MhdWave|MhdOwners)'
```

The [fixture](../cmake/amr_mhd_owners.cmake) links `MhdWaveWrite`,
`MhdWaveResume`, `MhdWaveCoarsen`, `MhdWaveSolo`, `MhdWaveReturn` and
`MhdWaveClean`. The
[test](../tests/amr_mhd_wave_restart.inc) uses the same hierarchy and circulation checks as `MhdOwners`.

## MrCharlie results for the initial refinement

A focused CPU build used GNU 13.3, HPX, `-O1 -march=native`,
`-fno-fast-math` and `-ffp-contract=off`. The original four tests passed,
including the previous owner matrix. Each HPX job used a single worker
per locality. The serial control used the same executable with
distributed work disabled.

Of the cells that continued at the same level, 13 changed assignment
from the driver to the peer and 27 from the peer to the driver. The
initial cut assigned the first two of four boxes to the peer. The nested
cut assigned even patch indices to the peer and odd indices to the driver.
Both the uninterrupted and cold paths used this same new cut. Each
continued for two synchronized intervals of four fine ticks apiece,
ending at cycle 3 and t = 0.00002288818359375.

| Per accepted interval | RK3 | ADER |
|---|---:|---:|
| Stage or tick samples | 18 | 4 |
| Intermediate / closing substeps | 3 / 3 | 2 / 2 |
| Bitwise shared EMF values checked | 55,296 | 12,288 |
| Peer cell evaluations, excluding veto | 636 | 352 |
| Cross-owner mixed edge sums on a clean step | 219 | 44 |
| Clean electric bytes / buffers | 110,028 / 36 | 60,468 / 8 |

The two owner runs each matched all 135,168 serial EMF values over the
four continued intervals across both integrators. Shared line differences
after prolongation were zero. All 41,184 field and potential doubles
matched at each remap, hard rollback and accepted endpoint. Across the
remap and endpoint checks the absolute integral change stayed below
3.331e−16, divergence below 1.492e−16 and the normal jump below
6.662e−16. Intermediate child steps kept divergence below 1.943e−16
and the coarse/fine jump below 6.662e−16. Stage, intermediate and closing maxima matched
the serial record bitwise and passed the original 2e−12 bound.

The truncation occurred on RK stage 8 and ADER tick 2, both after one
intermediate child step. The veto then occurred at the corresponding
exchange in a separate call. The totals below include the electric
traffic. Each normal control interval and the second cold interval had
the same traffic. The serial reference reported zero.

| Logical bytes / buffers | RK3 | ADER |
|---|---:|---:|
| One uninterrupted interval | 4,049,452 / 72 | 1,906,596 / 16 |
| Truncation call alone | 1,950,113 / 32 | 950,050 / 8 |
| Veto and retry together | 5,999,085 / 104 | 2,849,230 / 24 |
| Of which veto before retry | 1,949,633 / 32 | 947,338 / 8 |
| Accepted retry alone | 4,049,452 / 72 | 1,901,892 / 16 |

The ADER retry used 4,704 fewer bytes than a fresh interval. The
[existing face plan](../src/amr_mhd/owner_faces.ipp) stays valid on
the same active levels within a call. The difference equals 196 six-int
mortar records. RK changes active levels during subcycling.

This short test measures reproducibility and traffic. It does not measure
convergence or throughput.

## Restart immediately before partial coarsening

`AmrDistributed.MhdWaveCoarsen` reads a second version-4 file from
`MhdWaveWrite` in a fresh two-locality job. The file captures cycle 3
after the two nested intervals above and before any coarsening. The
serial control and the uninterrupted owner run both continue directly
from cycle 3. Each trajectory performs the remap on its own grid.

The test removes just the two level-2 patches. It replaces their 64
children with eight level-1 parents in the central box [3, 5)³, leaving
a mixed 120-cell mesh. The 12 retained patches switch owners, 56 cells
each way. The driver owns the new parent patch. As before, these
assignments control HPX patch and edge work on a staged grid.

The [OctoII remap](../src/amr_mhd.cpp) restricts modal fields and the
vector potential. The test walks the old leaves without using the
remapper's point locator or restriction matrices.

* For each parent, verify that all eight child octants are present
  exactly once. Compare its five fluid means with the child volume
  averages.
* Compare each of the six parent normal-field averages with the average
  over its four exterior child faces. Only modes
  constant in both tangential coordinates contribute to a face integral.
  Evaluate the normal Legendre modes at the lower or upper endpoint. This
  checks 48 local face averages as well as the global CT diagnostics.
  The eight parent records store 88 doubles and eight octant masks.
* The last stage can change the potential in unresolved interior modes
  after computing the magnetic field. Loading regenerates that field.
  On this load only, any different nonconstant magnetic coefficient
  must equal the curl evaluated from the restored potential and differ
  from the reference by at most 32 double epsilons, as in the
  [rollback check](../tests/check_amr_mhd_volume.cpp). All means, all
  other fields and every potential must match bitwise. The remap,
  rollback and both subsequent accepted states require bitwise agreement
  for **all** coefficients, including the regenerated magnetic modes.

A late truncated reply must restore the newly coarsened state and its
counters. A separate request with a nonfinite input must then
trigger the owner's empty response and a single halving. The next
interval has no faults.

Both integrators take four fine ticks and 424 cell updates per nested
interval, then two ticks and 184 updates after coarsening. The nested level
counts (56, 56, 64) carry weights (1, 2, 4). The post-remap counts are
56 coarse cells and 64 fine cells. The physical endpoint is cycle 5 at
t = 5 × 2⁻¹⁷.

The reproduction commands above also run the new reader. To run just
this restart with its writer and cleanup, use
`ctest --test-dir "$build" -V -R '^AmrDistributed[.]MhdWaveCoarsen$'`.

### Results after coarsening on MrCharlie

At the cycle 3 reload, 1,168 nonconstant magnetic coefficients for RK3
and 1,201 for ADER changed by at most 1.388e−17. These coefficients
matched the regenerated curl. All 28,080 field and potential values on
the 120-cell grid matched the serial run bitwise immediately after
coarsening, after rejection and at both accepted endpoints. The largest
errors in the 40 fluid means and 48 normal-field averages were each
2.221e−16 or smaller. Across restriction and the two subsequent intervals,
the absolute integral changes stayed below 2.221e−16, endpoint divergence
below 1.492e−16 and endpoint jumps below 5.552e−16.

The intermediate and closing checks each ran once per accepted interval.
Intermediate divergence stayed below 1.284e−16 and coarse/fine jumps below
5.552e−16. Across both integrators and both intervals, each owner run
matched 44,160 serial EMF values bitwise. The maximum shared line
difference after prolongation was zero.

| After coarsening | RK3 | ADER |
|---|---:|---:|
| Stages or ticks per interval | 8 | 2 |
| EMF values per interval | 17,664 | 4,416 |
| Peer cell evaluations on a clean step | 252 | 112 |
| Cross-owner mixed edge sums on a clean step | 73 | 32 |
| Clean electric bytes / buffers | 81,436 / 16 | 31,790 / 4 |
| Clean total bytes / buffers | 1,516,900 / 32 | 567,606 / 8 |
| Truncation alone, bytes / buffers | 1,217,862 / 24 | 567,606 / 8 |
| Veto before retry, bytes / buffers | 1,216,158 / 24 | 564,654 / 8 |
| Veto and retry together, bytes / buffers | 2,733,058 / 56 | 1,130,052 / 16 |

The first fault occurred on RK stage 6 and ADER tick 2, after an
intermediate fine step. The accepted ADER retry sent 2,208 fewer
logical bytes than the uninterrupted step, equivalent to 92 six-int
mortar records. The following clean interval matched the uninterrupted
traffic. All five tests in that fixture passed, including the owner
matrix. The 18
original wave observations and 78 owner results matched the earlier
fixture exactly.

## Restart through a change of locality count

[AMReX's restart tutorial](https://amrex-codes.github.io/amrex/tutorials_html/Base.html#checkpointrestart)
rebuilds the distribution from the saved boxes and compares the restart
with uninterrupted evolution. The two added jobs follow that test pattern
with the existing OctoII CT solver. The complete sequence uses three
independent HPX jobs.

1. The original two-locality writer saves the accepted nested state at
   cycle 3. The serial stream splits immediately before the cycle 4
   endpoint. This allows a later reader to start there without a second
   copy of the state or a separately saved stream offset.
2. `MhdWaveSolo` loads cycle 3 on one locality. All 88 previously remote
   cells are now local. It restricts the core as above, takes a clean
   step, writes cycle 4 and continues to cycle 5. It retains the same
   diagnostic faces for the EMF comparisons. The solver receives no
   remote assignments and must report zero traffic.
3. `MhdWaveReturn` starts a fresh two-locality job from the singleton's
   cycle 4 checkpoint. It assigns 56 of the 120 cells to the peer.
   The test compares a clean cycle 5 and a repaired restart with a late
   protocol error, physical veto and half-step retry against the same
   serial reference. The original uninterrupted two-locality control
   also compares against this reference.

Both readers try to replace their accepted cycle 5 solution with a
damaged cycle 4 checkpoint. The singleton changes the last component of the
background field by 0.25. The pair replaces the last potential coefficient
with a NaN. Each modifies just one value of the private HDF5 file and
puts it back before retry. The expected diagnostic, live clock, fine-step
and update counts, traffic counts and every state and potential coefficient
are checked on refusal. The return job can only run after the singleton
exits, so the two mutations cannot overlap.

A checkpoint moves the accepted state between jobs. HPX then redistributes
patch and edge calculations. The driver still stages the full mesh.
To run this chain with fixture setup and cleanup, use
`ctest --test-dir "$build" -V -R '^AmrDistributed[.]MhdWaveReturn$'`.

### MrCharlie results for the locality changes

All seven tests passed in the strict CPU build. The 74 original wave
observations and 78 owner results matched the preceding five-test
fixture exactly. Both integrators rejected both damaged inputs, kept
cycle 5 with two fine steps and 184 updates intact, then recovered
from the repaired file.

| Cycle 4 restore and cycle 5 continuation | RK3 | ADER |
|---|---:|---:|
| Nonconstant magnetic coefficients changed on reload | 647 | 612 |
| EMF values compared per accepted interval | 17,664 | 4,416 |
| Peer cell evaluations after returning to two sites | 252 | 112 |
| Clean logical bytes / buffers | 1,516,900 / 32 | 567,606 / 8 |
| Truncation alone, bytes / buffers | 1,217,862 / 24 | 567,606 / 8 |
| Veto and retry, bytes / buffers | 2,733,058 / 56 | 1,130,052 / 16 |

The largest reload change was 1.388e−17 or smaller. Every nonconstant
magnetic mode at the cycle 4 reload and after rollback matched the curl
of the restored potential bitwise. Both clean and retried continuations
matched the serial EMF values and all 28,080 endpoint values bitwise.
Cycle 5 integral drift stayed below 2.221e−16, divergence below
1.388e−16 and normal jumps below 5.552e−16. Both singleton steps
reported zero traffic. The table excludes checkpoint I/O and HPX framing.

## Restart with two retiring peers

Configure both `OCTOII_AMR_LAUNCHER` and `OCTOII_AMR_THREE_LAUNCHER`
with two- and three-locality HPX launch commands respectively. To run the
three-locality writer, singleton, three-locality reader and their cleanup,
use the fixture dependency on the return job.

```sh
cmake --build "$build" --target check_amr_mhd_owners
ctest --test-dir "$build" -V -R '^AmrDistributed[.]MhdWaveThreeReturn$'
```

This extends the restart and CT checks above with a second peer. As in
[AMReX's restart example](https://amrex-codes.github.io/amrex/tutorials_html/GuidedTutorials.html),
the new jobs rebuild the ownership map from the checkpoint layout.
The test assigns nested patch `p` to `(p + 1) % 3`. Owners 1 and 2
evaluate the two finest patches. The singleton loads cycle 3, restricts
the mesh, and takes two accepted steps. At cycle 5 it tries to load
the older cycle 3 file again after replacing the last potential coefficient
of cell 175 with a NaN. This cell belonged to the retired owner 2.

The singleton must reject the file, preserve the live solution, repair
that one double and reproduce the restriction and both intervals. Only
the repaired run writes cycle 4. The existing background mismatch test
then runs against this file. The fresh three-locality job assigns the
coarsened patches to `p % 3` and advances to cycle 5. It checks rejection
of a damaged cycle 4, restores the repaired file and swaps owners 1 and
2 for the protocol error and physical retry. The swap keeps the same
diagnostic faces in the same order. Both peers must have nonempty work
at injection, and owner 1 must still return its complete batch when
owner 2 vetoes.

Every refused read checks the live clock, all 28,080 solution and potential
coefficients, conserved totals, divergence, normal jump, both step counters
and all traffic counters. A temporary stream checks all 17,280 values of
the live electric field workspace bitwise before and after refusal. This
uses 138,240 bytes of temporary storage per refusal and a 144-double
comparison buffer. Each accepted interval also checks shared EMFs against
the serial record as before. This exercise concerns file-mediated restart
and HPX evaluation of a staged grid.

### Three-locality results on MrCharlie

The focused strict CPU build passed 11 tests. All 190 recorded observations
from the two-locality fixture and original owner matrix matched the
previous build exactly. Both integrators passed all three rejection cases
in the three-locality fixture and both in the two-locality fixture.

Of the 176 nested cells, 152 had been assigned to the peers before
restarting on a single locality. The restored three-locality layout
assigned 64 of the 120 coarsened cells to peers. On retry, 24 moved
to owner 1 and 40 to owner 2. Both clean and retried cycle 5 results
matched every serial endpoint value and every sampled shared EMF
coefficient bitwise. The largest change when restoring redundant magnetic
modes was below 1.388e−17. The cycle 5 integral drift stayed below
2.221e−16, divergence below 1.388e−16 and normal jump below 5.552e−16.

| Cycle 5 check | RK3 | ADER |
|---|---:|---:|
| Shared EMF values per accepted interval | 23,424 | 5,856 |
| Clean peer cell evaluations | 288 | 128 |
| Clean electric lines on owner 1 / owner 2 | 394 / 243 | 162 / 104 |
| Clean logical bytes / buffers | 2,049,733 / 64 | 773,786 / 16 |
| Truncated reply call, bytes / buffers | 1,623,493 / 48 | 773,786 / 16 |
| Physical veto before retry, bytes / buffers | 1,622,509 / 48 | 771,842 / 16 |
| Veto and retry, bytes / buffers | 3,672,242 / 112 | 1,542,460 / 32 |

The singleton reported zero traffic. The table counts application payloads
and excludes HPX framing and file I/O. The serial fixture and the startup
and runtime CPU-affinity observer used the same settings as the earlier
two-locality proof.
