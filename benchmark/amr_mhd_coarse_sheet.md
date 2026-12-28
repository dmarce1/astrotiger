# A coarse-cell retry for the cold CT sheet

This private [volume test](../tests/check_amr_mhd_volume.cpp) extends the
[previous fine-only experiment](amr_mhd_sheet.md). It uses the standard
solver at `349af0f`. The public driver, defaults, acceptance tests and
tolerances are unchanged.

## Why the native and subface samples both matter

[Guillet et al., §4.3](https://ifm.mathematik.uni-wuerzburg.de/~klingen/ewExternalFiles/Guillet_et_al_2018.pdf#page=11)
check both volume and face quadrature and rescale higher moments for
positivity. [Zala, Kirby and Narayan](https://arxiv.org/abs/2106.08316)
describe enforcing bounds on polynomial coefficients with a preserved
mean. Here the magnetic polynomial comes from the CT potential. The
[existing energy correction](amr_mhd_retry.md) keeps this curl fixed.
I found no proof of positivity for this specific combination of HLLD,
CT and a local retry on a nonconforming face.

At t = 0.03637700092 the fine-only control exhausted its ordinary and
retry advances. The [logged rejected stage](amr_mhd_sheet.md#where-the-previous-retry-missed)
had pressure −6.38036e-7 at coarse patch 1, cell 7, native Lobatto
node 31. The new measurement below uses the restored state. The anchor
is the mean conserved fluid with the sampled magnetic field. Pressure
evaluated from the mean conserved state was 0.0065620943.

| Sample | Lowest-pressure node | Density at node | Gas pressure | Anchor pressure |
|---|---:|---:|---:|---:|
| Native | 31 | 1.0017174 | 4.89124e-10 | 1.39051e-8 |
| x+ subface 0 | 0 | 1.0017189 | 0.01634873 | 0.01634864 |
| x+ subface 1 | 12 | 1.0017192 | 0.02005832 | 0.02005824 |
| x+ subface 2 | 0 | 1.0017191 | 0.01882000 | 0.01881992 |
| x+ subface 3 | 0 | 1.0017192 | 0.02182228 | 0.02182220 |

Node 31 has tensor indices (1, 3, 3), away from the fine-facing x+
plane. It was the cold native value in this cell. Nevertheless an
energy edit changes a polynomial evaluated on all four subfaces. For
example, a quadratic pressure valley at reference y = 0 can be missed
by every native Lobatto point while lying on a subface boundary.

## Scope and recovery

The [sheet helper](../tests/amr_mhd_sheet.hpp) checks the exact test
geometry. Refinement covers base x columns 2, 3, 6 and 7 for every y
and z. The 256 coarse cells each border four fine neighbors on one x
face, including across the periodic seam. The 2,048 fine cells need
only their native samples. For each accepted state the diagnostic checks
147,456 native points and 16,384 additional coarse trace points.
Coincident endpoints are counted for each trace that uses them.

* After a failed step, first run the original fine-only recovery without
  modifying its selection or limits. Only if the solver still reports
  its terminal timestep rejection after rollback, rebuild the fine
  proposal and consider coarse cells too. Other errors propagate.
* On each coarse cell check the 64 native and 4 × 16 subface samples
  together. Use the [solver's trace convention](../src/amr_mhd.cpp)
  with prolonged fluid modes and tensor-product curl evaluated at the
  mapped binary child points. Subface bits select y then z. Reject
  an invalid starting mean or sampled state. The cold-cell trigger
  remains minimum nodal pressure divided by mean-state pressure ≤ 1/64.
* The [projection](../tests/amr_mhd_retry.hpp) selects the worst pressure
  across both sets. For a subface constraint, evaluate each of the nine
  nonconstant unit energy modes with the same trace, prolongation and
  synthesis. The resulting row gives the pressure correction direction
  up to the constant γ − 1. The mean is absent. The target is still
  one eighth of the mean-state pressure, with the same 99% acceptance
  criterion and 32-iteration limit. Recheck both sets and require an
  improved pressure ratio. No density, momentum, magnetic mode, CT
  potential or mean is edited.
* Make at most one further solver call if an eligible coarse correction
  exists. On failure swap back the saved energy modes, discard the
  proposed counters and propagate the error. This is a sparse list of
  edits on the caller. The additional constraints need no new messages.

## Reproduction

Use the same CPU build and HPX launcher as in the
[fine-only comparison](amr_mhd_sheet.md#reproduce). The fast control
includes two oppositely oriented coarse faces and one fine edit. It
exercises an injected failure on the last retry, checks bitwise
restoration, retries successfully, verifies unchanged means and CT
data, and separately rejects a negative subface-only pressure.

```sh
cmake --build build --target check_amr_mhd_volume
ctest --test-dir build -R '^AmrDistributed.MhdVolume$' --output-on-failure
exe=./build/check_amr_mhd_volume
"$exe" --sustain=current_sheet_3d --solver=hlld --hpx:threads=1 --mixed-retry --sheet-checkpoint=112
```

Repeat with two HPX localities, one worker each and `--sites=2`.
For the three negative controls replace the final two flags by no extra
flags, `--retry-ct`, or `--sheet-retry`. These must reach their physical
rejection and exit unsuccessfully on the reference build. The checkpoint
option counts accepted steps and keeps the original t = 10 endpoint
for every call. It prints `CHECKPOINT` when the requested count is reached.

## Checked interval on MrCharlie

The CPU build used GCC 13.3, C++23, `-O1 -march=native`,
`-fno-fast-math -ffp-contract=off` and HPX. The synchronized HLLD
calculation used modal DG3, RK, CT and γ = 5/3 on the periodic unit
cube. Base width eight, octree blocks of width two and ratio two gave
2,304 cells and 1,024 coarse/fine faces. Retagging every four accepted
steps retained the same mixed mesh.

| Control | Accepted steps | Last time | Minimum native p | Minimum subface p | Result |
|---|---:|---:|---:|---:|---|
| Ordinary | 6 | 0.01770636097 | 5.00633e-10 | 0.00377865 | Rejected |
| Weak anchor | 10 | 0.01948426724 | 4.88539e-10 | 0.00376002 | Rejected |
| Fine pressure | 76 | 0.03637700092 | 4.75196e-10 | 0.00347582 | Rejected |
| Mixed pressure | 112 | 0.04659224638 | 4.62055e-10 | 0.00319571 | Checkpoint |

Minima include the initial mesh and accepted states. The controls also
repeat the check after terminal rollback. The mixed test examined
16,662,528 native and 1,851,392 coarse trace samples through the
checkpoint. All passed density and pressure checks. The minimum mean
density and gas pressure were 0.994618 and 0.00395592. The maximum
absolute drift across the eight conserved totals was 5.329e-15.
Maximum modal divergence and normal-field jump were 6.306e-16 and
5.705e-15 respectively.

The first 15 recoveries matched the fine-only control. Additional coarse
corrections were accepted after steps 76 and 105. At the second event
the lowest pressure in patch 1 cell 7 occurred at native node 30.
The restored pressure was 5.84243e-8 and the anchor pressure was
−5.13621e-4. Across 24 successful retries, 928 cumulative cell edits
included 32 coarse edits. The peak retained edit vector capacity was
12,288 bytes, excluding temporary growth and allocator overhead.
The extra subface values occupy one 4,096-byte array for the current coarse
cell, reused across the mesh. No second mesh snapshot is needed by the
correction.
One and two HPX localities reproduced the same accepted intervals,
recovery histories, restored coarse node and four subface minima. The
two-locality run matched an independent serial evolution bitwise for all
nine modal fields and the potential at each accepted step. Timestep,
accepted clock, layout and retry counts also agreed. Each negative
control rejected on both paths and passed the
[rollback checks](amr_mhd_sheet.md#results-with-the-standard-solver).
Fourteen unsupported option combinations were rejected.

| Logical traffic through step 112 | Bytes | Buffers |
|---|---:|---:|
| One locality | 0 | 0 |
| Two localities, total | 7,155,691,992 | 5,724 |
| Included rejected solver calls before successful retries | 1,499,973,600 | 1,200 |

The solver recorded 1,648,512 remote cell evaluations, 2,747,520 remote
face evaluations and 45,792 cross-owner mixed-level edge visits. Logical
counts cover solver requests and replies, excluding HPX overhead.

The checkpoint includes the first two coarse recoveries and seven
accepted steps beginning with the second retry. It is a bounded test,
ending at t = 0.04659224638 with the mesh still mixed. Evolution beyond
step 112, completion at t = 10, other layouts, positivity between samples
and convergence remain unverified. The extremely small native pressures
and repeated vetoes warrant further investigation before any public use.
