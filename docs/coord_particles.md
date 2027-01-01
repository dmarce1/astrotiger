# Particle location and free flight on mapped forests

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

## Static lookup evidence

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

## Ballistic evolution on changing forests

[Ballistic<D>](../include/coord/particle_ballistic.hpp) is an opt-in CPU
reference for collisionless free flight on the filled disk, filled ball and
axially periodic cylinder. It keeps one complete forest and simulates
partitioned ownership in memory. An owner is an index in `buckets()`.
There is no HPX invocation, network transfer, force, deposition or packet
interaction. The algorithm uses the convex physical domain of these three
maps. It does not apply to a shell or annulus where a trajectory could cross
an excision and return before its endpoint.

Construct with the core half-width, radius, complete Morton-ordered leaves,
owner per leaf, site count and ID-ordered physical records. An optional pair
of axial bounds selects the periodic cylinder. IDs are unique integers in
$[0,2^{53})$. Position and velocity are Cartesian, with momentum $m v$.
For example, this advances a particle from the core to the +x wedge and
then splits that wedge and distributes its children to a second owner.

```cpp
using namespace coord::particle;
auto leaves = coord::forest::uniform<2>(std::array{0, 0, 0, 0, 0});
std::array<Body<2>, 1> const live{{{7, {.25, .125}, {.5, 0}, 1}}};
Ballistic<2> run(.5, 2, std::move(leaves), std::vector<coord::forest::Index>(5), 1, live);
auto const drift = run.advance(1.);
std::vector tags(run.leaves().size(), coord::adaptivity::Tag::keep);
tags[1] = coord::adaptivity::Tag::refine;
auto const change = run.adapt(tags, 2, [](auto cells) {
    std::vector<coord::forest::Index> owners;
    for (auto const &leaf : cells) owners.push_back(leaf.root == 1);
    return owners;
});
```

Each call commits a synchronized state. `advance(dt)` requires a positive
finite duration. It evaluates $x+tv$ in physical space. Interior faces
have no influence on free flight, so a particle can cross many leaves and
reach the final owner in one lookup. No internal face itinerary is recorded.
The cylinder uses the same axial representative as the static locator.
Choose resolved dimensions and step lengths so the axial displacement
retains the desired position accuracy.

For an endpoint near or beyond the outer surface, take $x,v$ in the
radial dimensions and set $a=v\cdot v$, $b=x\cdot v$,
$c=\max(0,R^2-x\cdot x)$. A stationary radial position cannot escape.
For $a>0$ the outgoing time is

$$
s=\sqrt{b^2+ac},\qquad t_* =
\begin{cases}
 c/(s+b) & b>0,\\
 (s-b)/a & b\leq 0.
\end{cases}
$$

The positive-b branch avoids cancellation. Compute the quadratic in
`long double` and keep a closed endpoint tie within $64\epsilon\,dt$
only when its mapped position is accepted. An outward or tangential
departure from the boundary produces a single escape at zero elapsed
time. An inward trajectory uses the far root. This direct calculation
needs no face retry or artificial offset. Escapes are returned in ID
order at the physical exit with elapsed time relative to this call.
Include them in conserved budgets and keep them out of future live sets.

`adapt(tags,sites,assign)` invokes the [phase 06 balance algorithm](coord_amr.md).
The callback takes a read-only span of candidate leaves and returns the new
owner vector. Using all keep tags changes just the partition. The locator
is rebuilt against the candidate layout. Both calls preserve the old
buckets until successful delivery. References into the changed state must
be refreshed after publication.

One simulated packet per active source and destination pair carries
$x,v,m$ in $2D+1$ doubles per body plus the existing
[compressed ID stream](../include/amr_particle_ids.hpp). Local records
bypass serialization. Packets are delivered before the next source is
processed, reusing per-destination buffers. The receiver recomputes leaf
membership and checks its owner. Each bucket finishes in stable ID order.
The report counts migrated records, nonempty packets and payload doubles.
These counts describe in-process serialization. Production partitioning,
distributed failure handling and actual network costs remain untested.

For a synchronized in-memory restart, retain the geometry parameters,
leaf sequence and sorted live records. The caller retains time and past
escape accounting. Construction rebuilds membership under the supplied
new partition without requiring previous leaf indices or local ordering.
The shared checkpoint format has no mapped particle records in this
increment. File restart remains unverified.

### Dynamic regression

Build `coord_particles` and `coord_particle_ballistic` and run
`ctest -V -R '^Coord[.]Particles([.]Ballistic)?$'`.
[The ballistic test](../tests/coord_particle_ballistic.cpp) exercises
the following cases in Release and ASan + UBSan Debug.

- A seven-root ball grows to 14 and then 42 leaves, with 48 hanging
  root-seam tiles, then coarsens to seven. A corner track, a separate
  off-axis seam crossing and an ID of $2^{53}-1$ exercise exact owners.
  A reversal moves all five records in two simulated packets totaling
  38 doubles while a third site is empty. A one-site restart on the
  refined forest agrees exactly after the original run coarsens. Live
  plus escaped mass, momentum and kinetic energy match the initial
  dyadic sums exactly.
- A disk trajectory hits a curved 2:1 radial face at $(1.25,0.9375)$.
  A second crosses the entire core and escapes on the next step. Other
  controls cover an exit one representable increment from the surface,
  a time tie outside the spatial acceptance band and invalid input.
- A cylinder checks a tangent at the surface, inward travel from that
  surface, a grazing chord, an oblique exit and 32 independent axial
  position checks per direction with 15 ownership transfers. A rejected
  axial overflow leaves all prior records intact.

[Gassmöller et al.](https://doi.org/10.1029/2018GC007508) describe particle
location, migration and grouped redistribution during mesh adaptation.
[Haines et al., chapter 7](https://doi.org/10.1007/978-1-4842-4427-2_7)
discuss cancellation in ray–sphere intersection. No close precedent was
found for the particular combination of synchronized mapped OctoII
forests, the existing ID codec and these ownership and escape rules.
