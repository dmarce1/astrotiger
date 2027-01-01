# Synchronized refinement on mapped forests

[Tree operations and transfer](../include/coord/amr.hpp) in
`coord::adaptivity` use the oriented mortars of the [integer forest](coord_forest.md).
The [modal adapter](../include/coord/amr_modal.hpp) uses the weighted mass and
limiter of [modal Euler](coord_modal_hydro.md). This opt-in CPU reference
handles a complete layout on one locality. Production entry points and
Cartesian algorithms are unchanged. Distributed migration, subcycling,
flux registers, persistence, other physics and backends remain separate work.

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
Build `coord_amr_transfer` and `coord_amr_evolution` and run
`ctest -V -R '^Coord[.]AMR[.]'`. Checks used base `13dd6fcc`, GCC 15.2 native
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
