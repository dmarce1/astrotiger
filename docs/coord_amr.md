# Synchronized refinement on mapped forests

[Tree operations and transfer](../include/coord/amr.hpp) in
`coord::adaptivity` use the oriented mortars of the [integer forest](coord_forest.md).
The [modal adapter](../include/coord/amr_modal.hpp) uses the weighted mass and
limiter of [modal Euler](coord_modal_hydro.md). This opt-in CPU reference
handles a complete layout on one locality. The synchronized disk demonstration
also supports [completed-step restart](#disk-checkpoint-and-restart). Production
entry points and Cartesian algorithms are unchanged. Distributed migration,
subcycling, flux registers, other physics and backends remain separate work.

## A synchronized generation

Call between accepted steps. Supply one tag per old leaf in Morton order.
The caller owns the tag criterion, solver parameters and accepted time.
For example, with a modal Euler operator of order two, a field `u`, the
original `mesh` and `roots`, and a physical tagging predicate `refine`,

```cpp
namespace ca = coord::adaptivity;
using Op = coord::modal::Operator<2, 2>;
std::vector<ca::Tag> tags(op.size());
for (ca::Index i = 0; i < op.size(); ++i) {
    auto const box = coord::forest::bounds(op.leaf(i));
    auto const x = coord::evaluate(op.root(i), box, {}).x;
    tags[i] = refine(x) ? ca::Tag::refine : ca::Tag::keep;
}
auto const budget = ca::regrid<2>(op, u, tags,
    [&](auto leaves) { return Op(mesh, roots, std::move(leaves)); },
    ca::ModalTransfer<2, 2>{});
```

Use the supplied leaves unchanged in the builder. Keep the same root maps,
connectivity, component conventions and law. The driver verifies the
requested layout and compares the signed root-face pairings of the old
and new mortars, including periodic pairs and changes of owner direction.
Keep the original connectivity object in the builder because the mortar
list does not expose link kind or the stored translation. The modal
constructor validates seam positions against the supplied translations.
Pass the same law to the adapter when using a custom policy. The operator
provides `size()`,
`leaf(i)`, `root(i)`, `cell(i).volume()`, an ordered vector `Field` and,
for `regrid`, the existing `faces()` range. The builder and transfer hooks
must leave the published generation untouched. On success two nonthrowing
swaps publish the new operator and field. Refresh references to either
generation after a change. A failed plan, transfer or positivity check
throws before publication. A no-op retains both allocations. Reuse RK scratch
on the next step, whose physical CFL bound is recomputed on the new mesh.

1. Each leaf may split once. Only a full immediate family voting
   `Tag::coarsen` can merge. A partial vote or a root coarsening request
   keeps the affected leaves. Reject a split beyond the forest level limit.
2. Raise the lower target level on each old mortar until the difference
   is at most one. Cancel an entire tentative merge before raising any
   member. An old face witnesses every new external contact, and all new
   contacts inside a split have equal level. Raising a target never needs
   a second split because the original face was balanced. The process is
   monotone and bounded. This is face balance, with no extra edge or
   vertex constraint. Periodic links and signed permutations are already
   encoded in the old mortars.
3. Emit families in order. Every intersection on a fixed root is an
   unchanged leaf or one of the dyadic children. `adapt<D>(mesh,leaves,tags)`
   exposes the tree operation alone using `forest::plan` for each sweep.
   `forEachFamily<D>(oldLeaves,newLeaves,visit)` visits two validated
   sequences as `visit(oldFirst,oldCount,newFirst,newCount)`. Keep outputs
   provisional until traversal succeeds. `remap<D>(oldOp,u,newOp,policy)`
   returns a candidate `{field,budget}` without publication. It compares
   the stored chart alternatives and parameters once per root, including
   the inner radius that can round away at sampled interior points.

The operator path uses one byte of target levels per old leaf and allocates
the exact new leaf count. Validation uses a temporary record per root face
without a new leaf adjacency list. The old and candidate operator and
field coexist for rollback. Transfer uses one sweep with per-family
accumulators. No new HPX action or network traffic is involved.

## Method hooks and budgets

All methods supply const operations. A data item can be modal coefficients,
nodal values or a physical mean. State integrals have fieldwise indexing
and `size()`. Axis zero is the low bit of the child index.

| Hook | Result |
|---|---|
| `integral(op,i,data)` | Physical integral of all conserved components |
| `prolong(old,i,data,next,j,bits)` | Child j from parent i |
| `restrict(old,i,field,next,j)` | Parent j from the family beginning at i |
| `limit(next,j,data)` | Update in place about the physical mean, return a factor in [0,1] or a negative rejection |
| `scale(op,i,data)` (optional) | Per-component magnitude bound in integral units for cancellation |

Keep Cartesian vectors in a common basis. The optional scale defaults to
absolute integral. For modal data use volume times the componentwise sum of
absolute coefficients since each Legendre product has magnitude at most one.
For a changed family require the absolute integrated difference per component
to be at most $1024\epsilon$ times the summed old and new scales. Apply the
same check after each destination limiter with the scales accumulated so
far, even if it returns one. The independent volume check uses old volume
as scale. These binary64 acceptance bounds cover roundoff in small families
and the tested metric quadratures. An incompatible mass or transfer rejects
the trial. `budget.delta` includes the limiter contribution, separately
available as `budget.limiterDelta`. The report also records `splits`,
`merges`, `limited` and `minTheta`. Unchanged leaves copy exactly.

For child sign vector $b$ with entries $\pm1$, write the parent coordinate
$t=(s+b)/2$ in terms of child coordinate $s$. A degree-$p$ logical polynomial
lies in every degree-$p$ child space, so exact substitution gives its
$J$-weighted projection for any positive Jacobian. The modal adapter uses
$P_1(t)=(P_1(s)+b)/2$ and $P_2(t)=(P_2(s)+3bP_1(s))/4$ per axis for
$p=0,1,2$. For restriction choose one common constant $c$ from the first
child and solve for the projected difference,

$$
 [M^P (u^P-c e_0)]_k =
 \sum_{C} \int_{[-1,1]^D} \phi_k((s+b_C)/2)
 (U^C(s)-c) J_C(s)\,ds .
$$

Here the left side denotes component $k$ of the matrix-vector product.
The child Jacobian already includes the dyadic scale. Use each child's
weighted mean and volume for the constant row and its native quadrature
for the higher rows. Add $c$ back after the parent solve. Constant fields
then have identically zero residual moments. The limiter contracts the
polynomial about its physical mean. No floor or component rotation is added.

[Burstedde et al.](https://doi.org/10.1137/100791634) use oriented intertree
connectivity and 2:1 balancing. [Liu et al., §3.3, equations 10–13](https://doi.org/10.1016/j.jcp.2025.114613)
use parent and child mass solves for DG transfer. The existing solver uses
the mean-preserving scaling principle of [Zhang and Shu](https://www.sciencedirect.com/science/article/pii/S0021999110004535).
[Kopriva et al.](https://arxiv.org/abs/1809.05206) distinguish discrete surface
and volume conditions for free streams. We found no close precedent for
the complete combination of OctoII's stored weighted elements, shared
transfer hooks and transactional regridding across these maps.

## Validation

Include [the CMake fragment](../cmake/coord_amr.cmake) with `BUILD_TESTING`.
Build `coord_amr_transfer`, `coord_amr_evolution`, `coord_amr_checkpoint` and
`coord_amr_transaction` and run
`ctest -V -R '^Coord[.]AMR[.]'`. The original transfer and evolution checks used
base `13dd6fcc`, GCC 15.2 native
C++23, `-fno-fast-math -ffp-contract=off`. Both tests ran in Release
(`-O3 -DNDEBUG`). The transfer test also ran in Debug
(`-O0 -g1 -D_GLIBCXX_ASSERTIONS`).

[Transfer controls](../tests/coord_amr_transfer.cpp) cover every signed
tangent permutation and face pair in 1D–3D, a cascade against traversal
order, a rotated quadratic in an affine frame, a forced split at two core
seams, and a varying-J wedge moment evaluated with a separate 18-point
rule. A 20-point warped check uses an explicit determinant and polynomials,
including discontinuous fine data and all six parent test moments. Flat
weights miss a child integral by 0.016718. The largest polynomial round-trip
coefficient error was $4.16\times10^{-14}$ or less on the seven-root ball.
A sector-area calculation checks an active positivity correction. Changing
a tiny annulus hole, omitting the seam reversal, changing discrete volume
on zero data, applying a wrong factor, and violating the limiter contract
all have rejection controls. Three failures on the last child leave the
operator storage and field unchanged after prior merges, splits and copies.
Additional cases reject overflowed family sums from finite child data,
a builder that ignores a split, a split on the wrong leaf with the same
leaf count, and a dropped periodic pair.
A rejected RK step followed by a successful one tests a moving free stream
on a regridded, doubly translated periodic warp.

[The synchronized contact](../tests/coord_amr_evolution.cpp) has uniform
pressure 0.3, velocity $(0.54,1)$ and density $1+0.2\exp(-32r^2)$ with
$r$ measured from $(-0.14,0.38)+t v$. Use exact exterior states, linear
modal DG and SSP RK3 at CFL 0.62. Regrid twice initially and at eight
equally spaced times through 0.25. Tag physical centers within 0.36 for one
extra level and within 0.24 on the +Y wedge for two. The center crosses a
reversed hanging tile at 0.12. Independent 12-point tensor integration
uses explicit disk positions, determinants and linear basis. The seam band
contains every leaf incident to a root seam. Both errors are normalized
by the corresponding physical volume. The last column is the maximum
absolute final minus initial integral plus outward boundary flux over
all five fields, including all remaps and no sources.

| Base width | Steps | Splits / merges | Global L1 | Global RMS | Seam L1 | Seam RMS | Budget |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 64 | 17 / 3 | 4.6760e-4 | 2.3102e-3 | 3.1928e-4 | 1.7022e-3 | 7.14e-16 |
| 8 | 140 | 52 / 12 | 1.0097e-4 | 4.8815e-4 | 6.4263e-5 | 3.1673e-4 | 9.35e-16 |
| 16 | 275 | 208 / 53 | 2.1610e-5 | 1.1288e-4 | 1.0652e-5 | 5.6714e-5 | 9.95e-16 |

The final global L1 and RMS rates are 2.22 and 2.11, with seam rates 2.59
and 2.48. Expect second order in smooth regions and require rates above
1.1 on both doublings to allow for changing coverage on the coarsest
meshes. Each component's full budget tolerance is
$(128+8n_{\rm step})\epsilon(1+|Q_0|+|B|)$, with $128\epsilon$ times
the same scale for cumulative transfer alone. These are regression checks
for the synchronized reference only.

## Disk checkpoint and restart

[DiskEuler](../include/coord/amr_checkpoint_disk.hpp) runs the contact
demonstration above. [DiskCheckpoint](../include/coord/amr_checkpoint.hpp)
persists an accepted synchronized state, including any regrid due at that
instant. This HDF5 format is specific to the two-dimensional disk with
order-two modal Euler, $\gamma=5/3$, Cartesian momentum, LLF, SSP RK3,
the exact moving-contact exterior and the two-radius tagging rule.
It has its own format key. Existing Cartesian files retain their original
readers. There is no mapped restart from partial RK stages, other
discretizations, subcycled steps or distributed runs.

```cpp
#include "coord/amr_checkpoint.hpp"

void checkpointExample() {
    using coord::adaptivity::DiskCheckpoint;
    using coord::adaptivity::DiskEuler;
    DiskEuler::Parameters const p{.level = 2};
    {
        DiskEuler run(p);
        DiskEuler::Op::Scratch work;
        while (run.ledger().steps < 9) run.advance(work);
        DiskCheckpoint::save("disk.h5", run);
    }
    auto resumed = DiskCheckpoint::load("disk.h5", p);
    DiskEuler::Op::Scratch fresh;
    while (!resumed.finished()) resumed.advance(fresh);
}
```

Call `DiskCheckpoint::restore(path, run)` to replace an existing run.
The expected parameters are the caller's admission criteria. A new run
can load the file without preallocating a starting grid. Only after the
candidate and the file close both succeed does a nonthrowing move replace
the live generation. On success reacquire field and grid references.
A refused restart leaves those references and their data intact.

The constructor requires all eight event times to increase strictly in
binary64, then performs two initial tagging rounds. Thereafter each step
ends no later than the next event. At an event the driver regrids before
publishing the accepted step and its ledger. The saved index
counts **completed** events. A restart at event $k$ therefore targets
$(k+1)t_{\rm end}/8$, and event 8 is terminal. The next physical step bound
is recomputed on the restored layout. RK scratch, mass factors, quadrature
and mortar lists are rebuilt or reused locally.

The optional inspector in `advance(work, inspectNextGrid)` sees the candidate
operator before transfer if the layout changes. It may throw to reject that
grid. On any failed event regrid the driver swaps the previous field back
from RK scratch. The grid, field storage and ledger remain as they were at
step entry. The caller can retry the step or save that synchronized state.

### Version 1 data

All datasets are contiguous and have rank two. Each name must be a hard
link in the root group. The reader checks the
[link type](https://support.hdfgroup.org/documentation/hdf5/latest/_h5_l__u_g.html)
before opening each dataset and separately rejects
[external raw storage](https://portal.hdfgroup.org/documentation/hdf5/latest/_h5_d__u_g.html).
Small records have one row. The file uses little-endian binary64, 64-bit unsigned counters and
32-bit unsigned leaf coordinates. The writer opens an exclusive sibling
`.tmp` file and publishes by rename only after closing it. The writer
holds a separate `.tmp.lock` until publication. After an interrupted write,
a retry can reclaim the temporary file if both locks are free and the
recorded identities match. It leaves unknown or busy files untouched.
If a retry reports a conflict, verify that all writers have stopped, then
move the temporary file and its lock aside together.
The checksum detects accidental changes
to the logical records. It does not authenticate a file.

| Dataset | Stored data |
|---|---|
| `octoII_disk_contact_modal_euler_llf_ssprk3` | Format and root versions, dimension, order, field and mode counts, gamma numerator and denominator, event count |
| `parameters` | Base level, CFL, end time, two tagging radii, initial center, velocity, pressure, amplitude, decay and dual-energy pressure switch |
| `disk`, `roots`, `connections` | Core half-width and outer radius, five ordered root IDs and chart kinds, then 20 oriented records of root, face, kind, peer root and face, signed tangent and two translation components |
| `counts`, `clock` | Leaf count, accepted steps, completed events, splits, merges, limited transfers, retries, then time, last accepted step and minimum limiter factor |
| `initial`, `boundary`, `source`, `remap`, `limiter` | Extended-precision amounts in field order. Each stores a double and its double residual. The sum must round-trip exactly. The remap amount includes the limiter contribution. |
| `leaves` | One row per leaf in Morton order, with root ID, level and two integer lower coordinates |
| `modes` | One row per leaf, three Legendre modes in constant, y, x order, each with two momenta, density, energy and entropy tracer |
| `crc32` | CRC-32 of the preceding records in table order |

The reader checks method and chart versions, controls, every oriented
link, schedule and count consistency before admitting the layout. Rebuild
the analytic disk from the verified parameters and canonical oriented
links. The count must agree with $5\,4^{\ell_0}+3(\mathrm{splits}-\mathrm{merges})$.
Both large arrays must have the expected shape, type, allocation and
in-file extent before reserving leaves. Each leaf is within the two-level
refinement range. The forest and modal constructor enforce coverage,
balance and physical seam compatibility. The reader checks all modes for
finite values and requires the existing gas limiter to accept them without
changes. It checks integrated state against the ledger, the zero source
and the remap and limiter budgets, then verifies the checksum.
A leaf costs 16 bytes of identity and 120 bytes of coefficients in the file.
Layout I/O uses at most 128 rows of staging. Coefficients transfer directly
between HDF5 and the field. Restoring a live run requires simultaneous old
and candidate storage until acceptance.

[The p4est save/load interface](https://p4est.github.io/api/p4est-2.8.6/p4est__extended_8h.html)
stores forest connectivity and leaf data separately from optional
partition data. [AMReX's CheckpointRestart example](https://amrex-codes.github.io/amrex/tutorials_html/GuidedTutorials.html)
recovers the mesh, step, time and state and checks a restart against
uninterrupted evolution. Here the [OctoII dataset checks](../include/checkpoint_dataset.hpp),
[pending output](../include/pending_output.hpp) and
[streaming CRC convention](../src/mcfld/checkpoint.cpp) support a
single-locality schema. No close precedent was found for the exact
combination of this mapped disk, dual-energy modal state and regrid ledger.

### Restart evidence

[Coord.AMR.checkpoint](../tests/coord_amr_checkpoint.cpp) and
[Coord.AMR.evolution](../tests/coord_amr_evolution.cpp) passed on the
`e365ea43` base with GCC 15.2, HDF5 1.14.6, native C++23,
`-fno-fast-math -ffp-contract=off`, Release `-O3 -DNDEBUG` and
Debug `-Og -g1 -D_GLIBCXX_ASSERTIONS` with both ASan and UBSan linked.
At base width 4 the checkpoint test saved and restored initialization, step 9
between events, step 16 immediately after event 2 with 113 leaves, and the
terminal event. Four further layout changes followed the event-2 restart.
All 64 accepted steps reproduced the uninterrupted field bits, root maps,
leaf identities, mortars, times and ledger. The terminal file occupied
26,408 bytes in this build. A second problem with a different disk and
CFL covered multiple leaf batches.

The extended test rejected 28 files without replacing the live storage.
Cases include incompatible versions and settings, a missing tangent
reversal, wrong translation, invalid counts and event phase, malformed
Morton order, a wrong dataset shape, truncation, corrupt ledgers,
a nonfinite final slope, an inadmissible final density, a changed physical
integral and a one-bit affine slope change invisible to the integral.
The two additional cases used an external link to identical modes and a
soft link to the original count record. An occupied temporary filename
also left the previous file readable.

Both build types rejected a schedule whose first two positive event times
round to the same value. Refusing the new grid at event 2 rolled back the
whole step. Retrying with the same scratch and restarting from the saved
pre-event state both reproduced the uninterrupted step, including all
mode bits, the mesh and the full ledger.

During extraction of the shared driver the first comparison missed the
intermediate initial mesh observation at widths 8 and 16. Observing both
initial regrids restored the original seam counts of 2, 4 and 7. The
three Release output lines then matched the original driver exactly.
An independent scratch comparison against that source also matched
the initial state and all 479 accepted steps across widths 4, 8 and 16,
including field bits, leaves, time, splits, merges and accumulated
boundary and transfer amounts.

## Transaction fixture

[DiskTransaction](../include/coord/amr_transaction.hpp) holds one participant's
accepted layout, placement, opaque routes, local rows and disk ledger.
Initialization and v1 load supply a validated endpoint and a fresh, nonzero
run identity. Keep that object alive across calls to the step driver.
The driver binds the ticket to the stage and operation when it exchanges
data. It owns agreement on parameters, peer routes and generation, physical
validation, draining, voting and the publication barrier.

A trial uses the accepted step and generation plus an increasing attempt
number. The attempt counter survives a veto. Only a drained numerical failure
permits a retry at half the failed step, with at most twelve retries.
A protocol failure retires the stream. A no-op event advances the event
clock once. A topology or placement change requires a replacement layout
and advances the generation once on commit.

After constructing and inspecting each private candidate, check every
participant's ready status against the same ticket and prospective
generation. A negative vote discards all candidates. After unanimity,
publish by local nonthrowing swaps, wait for all sites to finish, then
confirm before admitting readers or another trial. Access is serialized by
the driver. A lost participant during publication requires recovery from
the last good checkpoint.

[Coord.AMR.transaction](../tests/coord_amr_transaction.cpp) uses three
in-process participants, one empty. It reconstructs the old field by leaf
key and repeats the serial RK and weighted transfer using the uninterrupted
disk's target geometry. It compares every accepted ledger and all coefficient
bits through step 64. At step 16 the expected candidate has 113 leaves.
The test injects missing and duplicate rows, a wrong writer, invalid final
density, illegal owner, wrong event and split counts and an empty-site
veto. Separate rejections cover an incomplete merge and an owner reversal.
Each rejection must preserve the addresses and contents of the accepted
storage. Additional controls exercise a clean reduced step, retry exhaustion,
counter overflow, a poisoned stream, signed zeros on moving rows and a
stale ticket after a serial HDF5 reload.

The test-only row feed and collective decisions are local. The fixture
does not exercise HPX delivery, process loss or restart across locality
counts. The [p4est partitioning work](https://doi.org/10.1137/100791634)
and [AMReX checkpoint example](https://amrex-codes.github.io/amrex/tutorials_html/GuidedTutorials.html)
inform the placement and uninterrupted comparison respectively. The exact
trial, vote and rollback contract is specific to this disk demonstration.
