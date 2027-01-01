# Static particle location on mapped forests

[The locator](../include/coord/particle.hpp) accepts one physical Cartesian point
by value. Position, momentum, particle ID and any other caller state stay unchanged.
The optional result holds the root ID, the flat leaf index within this generation
and the leaf coordinates in $[-1,1]^D$. An empty result means no admissible
root, including a point in an excision or a nonfinite input.

```cpp
auto const mesh = coord::forest::coreWedges<2>();
std::vector<coord::Root<2>> roots;
for (coord::RootId r = 0; r < 5; ++r) roots.push_back(coord::Root<2>::disk(r, .5, 2));
auto const leaves = coord::forest::uniform<2>(std::array{1, 2, 1, 2, 1});
coord::particle::Locator<2> const locator(mesh, roots, leaves);
auto const hit = locator.locate({1., 1.});    // +x and +y meet, root 1 owns the point.
```

Use one [verified forest](coord_forest.md) of nonoverlapping finite
[version 1 roots](coord_geometry.md). Check connectivity, physical seam
compatibility and balance before use. The locator borrows immutable roots in ID
order and leaves in root and Morton order. Both arrays must outlive it.
Rebuild it if the geometry or leaf sequence changes. The mesh is needed only at
construction. The index checks leaf tiling and order. Physical lookup never
creates adjacency. Disconnected domains that share physical points need
separate locators if both representations are required.

## Ownership

1. A uniform self-periodic axial translation on all roots of an extrusion
   reduces z to the lower-inclusive period. The lower link shift must be
   positive along z. An annulus requires the zero-shift angle link from
   `forest::polar<D>()`. Either signed zero on the positive x ray uses the
   lower angle. Other periodic layouts are unsupported.
2. Scan physical bounding boxes in increasing root ID. Take the first
   successful full-root `coord::inverse`. The lowest matching ID wins at a
   shared face, edge or vertex, independent of trajectory direction, leaf
   level or locality. Finite outer boundaries are closed.
3. In the winning root, select the positive child at an internal split in
   each tied direction. At the upper endpoint keep the last child. Bias the
   finest integer indices by the geometry allowance of 64 binary64 epsilons
   in root coordinates and find the enclosing leaf by predecessor search in
   the forest's Morton intervals. This also resolves hanging junctions.
   Return continuous leaf coordinates, snapping face values in that band to
   the corresponding endpoint. At level L the band scales by $2^L$ in leaf
   coordinates. This is a spatial roundoff rule for well-resolved charts.
   A particle owner can differ from the coarse owner of a flux mortar.

The physical boxes use opposite corners for affine, monotone stretch and
boundary-preserving warp maps. For annuli use the outer radius on both
transverse axes. On a wedge the normal magnitude ranges from the inner corner
to the outer pole. Each transverse magnitude peaks on the outer surface at
unit tangent with the other tangents zero, since $|u|/\sqrt{1+u^2+v^2}$
increases in $|u|$ and decreases in $|v|$. Extrusion endpoints bound z.
A small relative pad admits inverse-map roundoff. Only the inverse can
accept a candidate. Preserve the physical inner-radius guards for very
small holes.

For R roots and N leaves, the stored array payload is $16DR$ bytes for
boxes plus $8N+4(R+1)$ for the forest index. A query uses no allocations,
cross-locality messages or per-particle cache. Search visits at most R boxes
and performs one logarithmic leaf search on success.

## Scope and evidence

Register [the CMake fragment](../cmake/coord_particles.cmake) under
`BUILD_TESTING` and run `ctest -R '^Coord[.]Particles$' --output-on-failure`.
[The CPU tests](../tests/coord_particles.cpp) check all chart families,
the deepest dyadic split, hanging junctions, core corners, an off-axis
ball seam in both directions, tiny holes, tangent and near-tangent samples,
and repeated axial wraps across 33 period offsets. At the +x core face,
$(1/2,1/8,1/4)$ belongs to the core. Immediately beyond it both wedge
tangents are positive and the radial child bit is zero, giving child 6.
On the radius-2 cylinder, $(2,t,z)$ lies outside for resolved nonzero t.
The axial reconstruction bound is eight epsilons times the period.

These are static point queries. No segment intersection, event tolerance,
time stepping, grazing-event progress, exchange, restart, deposition,
gravity or packet coupling is qualified by this test.

[Mittal et al.](https://www.sciencedirect.com/science/article/pii/S0045793025000660)
filter candidates with bounding boxes before local inversion.
[SpECTRE's block lookup](https://spectre-code.org/group__ComputationalDomainGroup.html)
assigns shared points to the lowest matching block ID within roundoff.
[Isaac et al., proposition 2.12](https://p4est.github.io/papers/IsaacBursteddeWilcoxEtAl15.pdf)
describe searching ordered finest-octant intervals. No direct precedent was
found for this combination with OctoII's chart tolerances and static forest.
