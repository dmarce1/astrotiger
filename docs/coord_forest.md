# Static mapped forests

Phase 02 adds opt-in topology, geometry adapters and HPX trace exchange.
Existing Cartesian solvers and AMR layout files are unchanged. The first
consumer is the mapped modal operator. This layer supplies no evolution,
limiter, discrete metric projection or dynamic regridding policy.

## Build and visit a forest

Include `coord/forest.hpp` and use `coord::forest`. A leaf is one dyadic
box. Its integer lower corner and level are local to its root. Its
`box()` is the same half-open `Box<D,int>` as `amr::Region<D>`.
A leaf may represent a solver element or a patch with its own interior
indexing. A patch consumer must tile its face consistently with the
mortar. The planner does not expand patches into dense cell adjacency.

```cpp
using namespace coord::forest;
auto const mesh = coreWedges<3>();
auto const leaves = uniform<3>(std::array{1, 2, 1, 2, 1, 2, 1});
plan(mesh, leaves, visitMortar, visitBoundary);
```

- Supply a complete leaf sequence grouped by increasing root, then Morton
  order. Replace a leaf with its children in ascending `Child<D>` order
  for a local split. Axis zero is the low bit. Preserve the flattened
  leaf index within a generation. Owner migration leaves this index intact.
- `Connectivity<D>(n)` starts with n disconnected roots. Each unlinked
  `RootFace{root, face}` is a finite physical boundary. Bind conditions by
  this pair in `visitBoundary(Index leaf, RootFace face)`. Face numbers are
  twice the normal axis plus the upper bit, as in `Face<D>`. The chart must
  pass phase 01 regularity checks. Collapsed entities have no v1 operator.
- `connect(a,b,orientation)` and `periodic(a,b,shift,orientation)` install
  reciprocal links together. For periodic links compare x on b with
  x on a plus the physical translation. The reverse link negates it.
  Components remain in a common physical Cartesian basis. A logical
  reversal does not rotate a vector state. Rotational physical periodicity
  is outside this contract.
- `polar<D>()` identifies the two theta ends of one annulus with zero
  shift. `coreWedges<2>()`, `coreWedges<3>(2)` and `coreWedges<3>()` are the
  disk, extruded cylinder and ball. Use matching phase 01 chart IDs with
  root zero at the core and wedges in +X, −X, +Y, −Y, +Z, −Z order.
  The fixtures use core half-width 0.5, radius 2 and z in [−0.75, 1.5].
- `incident({root, first, last})` returns the equivalence class including
  the source. Endpoints are root corner bit patterns. Equal endpoints
  denote a vertex. One differing bit denotes an oriented edge. Crossing
  links maps both endpoints in order, including through periodic cycles.
  This handles face-connected stars. Disjoint roots touching only at an
  unlinked point or edge are distinct.
- The planner checks exact root coverage using disjoint Morton intervals
  and requires face balance at 1:1 or 2:1, including periodic faces. It
  accepts levels 0 through 15 and at most 2³²−1 leaves. Keep callback
  output provisional until planning completes. A later bad seam can
  reject the generation. No balancing or recognition by position occurs.

Planning uses one temporary 64-bit start key per leaf and a 32-bit offset
per root plus one sentinel. Binary search finds the candidate subtree and
only its face children need inspection. The solver can retain the emitted
tiles or traverse them during setup. No index is retained by the planner.

## One flux on each tile

`visitMortar(Mortar<D> const &m)` receives each interior tile once. The
coarse leaf owns a 2:1 interface. For 1:1 the smaller tuple of root, local
Morton index and face owns it, including a self-periodic root. Resolve the
HPX locality through the current patch owner array. A tile key within the
generation is `(m.owner, m.ownerFace, m.tile)`. Tile −1 denotes a full face.
Children run in increasing bit order in the owner's ascending tangent axes.

Let u be a common quadrature node in [−1,1]^(D−1). A full owner face
uses u. On tile k the owner uses v[j] = (u[j] + 2 bit(k,j) − 1)/2.
Multiply the owner's outward area vector by 2^−(D−1) on that tile.
In one dimension the empty tangential product is one. Each signed
one-based entry of `m.orientation.axis` names a source tangent in
destination order. The fine leaf's bit in slot j is the corresponding
owner bit XOR the flip. Its local coordinate is the signed source u
without a second offset. The same rule maps u to a same-level peer.

Include `coord/forest_geometry.hpp` with the phase 01 headers. Use
`ownerPoint(m,leaves[m.owner],ownerRoot,u)` for the physical point and
unweighted scaled area. For chart verification only, compare against
`peerPoint(m,leaves[m.peer],peerRoot,u)` and apply the owner link shift
on root seams. A flux consumer uses one area, one quadrature weight,
one physical Riemann solve and opposite signed lifts. Methods still
need compatible volume and face metrics for constant-state preservation.

## Distributed protocol

`coord/forest_exchange.hpp` provides `Exchange<D,Traces,Fluxes>`. Construct
it collectively from the same connectivity, leaves, patch owner array
(as returned by the AMR partitioner) and local physical-boundary visitor.
Rebuild on each layout or ownership change. Run one ordered driver per
locality, including empty sites. Setup exchanges the two fixed row widths
once per directed active peer and three 32-bit words per remote tile
(owner, peer and packed face metadata) via AMR `exchangeWords`. A setup
vote rejects invalid or inconsistent interface streams before channel use.
Callers remain responsible for identical root specifications and mesh data.

Each call to `exchange(trace, solve, lift)` supplies nonthrowing callbacks.

1. `trace(m,row)` writes the peer trace in canonical node order.
2. `solve(m,traceRow,fluxRow)` reads the owner's local trace, solves once
   on the owner and writes the common flux in canonical order.
3. `lift(m,sign,fluxRow)` applies the outward contribution on the owner
   (+1) or peer (−1). Choose the corresponding test functions and account
   separately for the sign of the divergence in the evolution equation.

Rows are fixed-extent spans of doubles valid during the call. Pack a full
tile's nodes together. Callbacks write scratch and leave failure voting
and publication to the solver. Transport and allocation failure are fatal
to the stream. Local tiles never travel. HPX channels send one nonempty
trace packet per supplying peer and one flux packet back per solving peer.
The returned counts cover sent payload doubles and packets, excluding
headers and setup. No new HPX action is registered.

## Verification and precedents

Include `cmake/coord_forest.cmake` after defining `amr_parallel` and
`OCTOII_AMR_LAUNCHER` with phase 01 present. Run CTest with
`-R '^Coord[.]Forest'`. The distributed case requires a two-locality
launcher and fails on the wrong locality count. It reverses all owners,
repeats each exchange, checks exact tile masks and payload counts, then
leaves a rank empty. The topology test covers all signed permutations
independently of chart realizability. The geometry test evaluates both
sides of physical chart seams at Gauss nodes and endpoints.

[Burstedde, Wilcox and Ghattas, §§2.2–2.3](https://p4est.github.io/papers/BursteddeWilcoxGhattas11.pdf)
describe oriented integer tree links, corner and edge incidence and linear
forest storage. [Isaac et al.](https://arxiv.org/abs/1406.0089) use
hierarchical traversal for distributed ghost construction and topology
iteration. Here the initial static plan uses replicated layout metadata
as in OctoII AMR. Only incident tiles survive in the locality exchange.
[Chan, Bencomo and Del Rey Fernández](https://arxiv.org/abs/2005.03237)
use shared mortars for nonconforming quadrilaterals and hexahedra.
[Kopriva et al.](https://arxiv.org/abs/1809.05206) distinguish volume
and surface conditions for free-stream preservation. No direct precedent
was found for this particular combination with OctoII's HPX owner protocol.

## Variable-row disk packet fixture

`Coord.ForestPackets` is an in-process protocol fixture. It uses the same
linear modal Gauss rules and integer traversal as the disk. It does not
start HPX, solve Euler, publish a candidate or change the fixed-row
`Exchange` API. The driver must keep layout spans immutable and alive,
validate both face plans before migration, agree the complete setup,
and supply fresh trial identities and a unanimous vote.

The node offset is a prefix sum for one directed peer pair in
`forest::plan` order. Both rows start at five times this offset in doubles.
Use the larger actual rule, with the owner breaking ties. Keep node order
when reflecting the peer argument. The mock flux stands in for a single
weighted solve. Exchange signs +1 and −1 become −1 and +1 for weak lifts.
Stage remote rows before replaying the incident list in serial order.

For disk levels [0,0,0,1,0] with the core alone on site 0, the expected
peer indices are [2,1,7,5,3]. The reversed +Y seam supplies the last two
tiles. Offsets [0,24,48,72,87,102] give 510 doubles in each direction, or
8,160 payload bytes per stage. The mixed placement on levels [0,1,0,0,0]
has 24 and 102 remote nodes solved on the two sites, totaling 10,080 bytes.
Each nonempty packet also has 13 fixed-width words for the trial, operation,
sites, extents and numerical status. Setup descriptors are separate.

A migration row contains fifteen doubles in constant, y, x mode order.
A split source slot names the old parent, with the member selecting the
new child. A merge destination names the new parent, with the member
selecting the old child. The fixture moves six rows one way and one back.
It reverses the transition to check a merge with missing local siblings.

The packet checks assume the agreed plan is immutable. Row order is
validated at setup and by the sender's ordered offsets. There are no
per-row identifiers in the payload. A transport adapter must authenticate
the sender against the expected HPX peer, bound the wait for missing
traffic, drain outstanding operations, and retire a failed stream.
`Inbox::finish` checks completeness at that boundary. Numerical rejection
discards scratch after drainage and is distinct from protocol failure.
