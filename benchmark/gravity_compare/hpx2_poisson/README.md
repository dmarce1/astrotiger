# Bounded HPX channels in slab multigrid

## Why the same key is safe

An [HPX 2 channel server](https://github.com/TheHPXProject/hpx/blob/c8a2b59c1100ac975222927b2a85192f406e1ba2/libs/full/collectives/include/hpx/collectives/detail/channel_communicator.hpp#L43-L96)
retains one entry for each source and tag. Each entry holds a
[one-element channel](https://github.com/TheHPXProject/hpx/blob/c8a2b59c1100ac975222927b2a85192f406e1ba2/libs/core/lcos_local/include/hpx/lcos_local/channel.hpp#L853-L869).
The solver already requires one driver per instance per locality and the
same sequence of solves. Every instance has a separate communicator.
At width N the new schedule uses at most 3 + 2(log₂ N − 1) tags per
incoming peer over the entire lifetime, even with nested iteration.
No generation wraps or new barriers are involved.

| Tag | Stream | What prevents a second outstanding value on an edge |
| --- | --- | --- |
| 0 | Ordered chain or reversed tree | Each source sends once. For a scalar fold, the final owner must consume the reduction to enter the result vote. For isolated moments, the final owner must consume the reduction to start the broadcast. |
| 1 | Isolated moment broadcast | All sites, including empty sites, receive before the next residual vote. A zero norm skips the broadcast everywhere. |
| 2 | Color, paired sweep or fixed adjoint face | Each endpoint posts its local get before sending to that neighbor. A completed reverse receive proves the peer has posted its get. Together with local send completion this drains that direction before the next send. Each site also consumes its prior receive before posting another. |
| 2m, 2m + 1 | Descent and return to/from coarse width m ≥ 2 | Every nonempty intersection reverses on ascent, with only its endpoint halos added. Its consumer must finish the descent receive before sending the reply. The requester must receive that reply before its next descent on this edge. Different depths use disjoint keys. |

An idle owner has no face traffic on that level. Its neighbors advance
on the same active graph, so both ends of a missing link skip it. A rank
can be late or already on another level. The proof only uses the order
on a particular link. Periodic two-owner rings keep a combined packet,
with just one plane at width two. Fixed adjoint colors and restriction
still follow their original order.

## Payload ownership

The server returns a value from a const reference. A vector copies all
elements at that point. An HPX [serialize_buffer](https://github.com/TheHPXProject/hpx/blob/c8a2b59c1100ac975222927b2a85192f406e1ba2/libs/core/serialization/include/hpx/serialization/serialize_buffer.hpp#L74-L149)
shares that local storage. Pack each face into one allocation sized from
the stencil. Contiguous outgoing slices borrow the already populated
source array while incoming data still copies into its final destination.
The future slots are reserved before dispatch. The source and target do
not alias and sends drain before the source can be reused, including on
exceptions. A fold has just one send and waits for it immediately.

These changes remove application copies. [HPX serialization research](https://stellar-group.org/wp-content/uploads/2018/04/Applied-Computing-HPX-ZeroCopy.pdf#page=4)
describes transport paths that have additional requirements. The packet
and byte checks here count nonempty logical sends and their double payloads.
They exclude HPX framing, relays and acknowledgements.

## CPU validation

The matched CPU comparison starts from 0f1b5a4f with the same HPX
installation on Sagan (HPX 2 c8a2b59c with the HPXFFT project patches, system
allocator, MPI parcelport, APEX disabled, one worker per locality).
GCC 15 used C++23, `-march=native -fno-fast-math -ffp-contract=off`
and either `-O3 -DNDEBUG` or `-O0 -g0` with assertions enabled.
Correctness runs shared one physical core. Timings require distinct
reserved primaries.

The baseline, bounded tags with vector packets, full change and Debug
full change produced identical sorted rows on two and three localities
for widths 2, 4, 8 and 16. The three-site width-16 sequence counted
5,498 logical packets and 3,551,696 bytes across ranks. At width two
the last active site sent exactly 768 two-double faces per nonzero solve.
The third site sent none. The two-site Release slab check against serial
gravity passed. The standalone driver passed on one and three localities.
Delaying rank 1 inside the multilevel solve on three sites gave the same
rows. The [weighted regression](../qb_mg_weighted/regression.cpp) passed
at widths 8 and 64 in Debug and Release on three localities. It exercises
periodic and isolated boundaries, FMG, paired sweeps, alternate layouts,
zero-source resets, invalid settings and repeated solves. The first
attempt to time three sites crashed in the multi-application launcher
before any output. The same launcher crashed with three copies of
`/bin/true`. A single application with per-rank binding passed at width
32 on both two and three sites with identical baseline and revised rows.

In a separate diagnostic build, rank 1 suspended for 3 ms before every
137th receive. The three-site width-two test used 15 nonzero solves
and one constant-source shortcut on the same solver. The active sites
each received more than 11,500 packets. We counted distinct incoming
(source, tag) pairs at the call site and sampled glibc `mallinfo2().uordblks`
immediately before the indicated receive. The baseline uses a new key
for every receive. Counts refer to that Poisson communicator. Live-byte
deltas cover the entire process and can include unrelated runtime noise.

| Rank | Old keys at 10,000 | New keys at 10,000 | Old live Δ from 100, bytes | New live Δ from 100, bytes |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 10,000 | 1 | +5,068,800 | 0 |
| 1 | 10,000 | 2 | +5,068,640 | −272 |

Both versions returned the same rows. The third rank had no incoming
Poisson packets. A separate local probe using the HPX 2 channel server
and no network measured 5,120,000 additional live bytes for 10,000 fresh
keys with two-double packets, or 512 bytes per entry on this build.

### Local instruction counts

Callgrind counted 10,000 local server exchanges after 100 warm-ups,
alternating whether the get or set came first. Each exchange constructs
the send packet, matches the request and checks samples of the result.
The packed case fills from a contiguous array using the old reserved
vector push loop or the new fixed-size buffer. The slice case compares
copying a range to referencing it. The local case excludes serialization,
transport, the final destination copy and all solver arithmetic. It isolates
the packet and channel cost. These are instruction references per exchange.

| Payload | New key, vector | Reused key, vector | Reused key, buffer |
| --- | ---: | ---: | ---: |
| Packed, 2 doubles | 3,977 | 2,683 | 2,712 |
| Packed, 2,048 doubles | 41,510 | 39,992 | 5,510 |
| Slice, 2,048 doubles | 37,466 | 35,901 | 2,588 |

At two doubles the buffer costs 29 extra instructions over tag reuse
alone. It avoids the large copies on full faces and slices. Keeping a
single wire type also avoids a second set of HPX action instantiations.
Release object text measured 357,588 bytes before, 357,011 with tags
alone and 361,750 with the buffer.

### Two-site CPU solve time

Cores 8 and 3 each hosted one locality and one worker. Both SMT siblings
were reserved. Each of ten blocks alternated between forward and reverse
order of the three builds. A fresh process per build ran one warm solve
followed by five measured width-32 solves with 24 symmetric V-cycles.
We took the maximum elapsed time across localities per solve, then the
median within that process. All 30 field summaries matched, including
8,094 logical packets and 28,496,400 bytes per six solves across both ranks.

| Change | Median across blocks, ms | Geometric mean ratio to original (95% interval) |
| --- | ---: | ---: |
| Original | 25.75 | 1 |
| Reuse tags | 24.36 | 0.927 (0.908–0.946) |
| Reuse tags and change packets | 24.57 | 0.935 (0.915–0.955) |

Intervals use a paired Student calculation on the ten log ratios. Both
variants beat the original in every block. The full change divided by
tag reuse alone was 1.008 (0.998–1.018). The case for changing packets
comes from removing the extra live 8N-byte receive buffer and the
outgoing slice copy, and the lower instruction counts for large packets.
This comparison gives no evidence of an additional wall-time speedup
from the packet change. The CPU result covers one host only.

## CUDA routing experiment

The controlled branch of the experiment used 9d1e138f on MrCharlie
with one shared Quadro P400 (sm_61), GCC 13 and CUDA 12.0, strict host
floating point, device FMA and flush-to-zero disabled, and precise division
and square root. HPX used its MPI parcelport and one worker per locality.
Processes were pinned to cores 1 and 13 or 1, 4 and 13, with the siblings
reserved. Each pair alternated order and used a fresh process per variant,
one warm solve and the median of three solves with 24 symmetric V-cycles.
Each sample is the slowest locality's elapsed solve time. Ratios are
geometric means over ten paired process medians with 95% Student intervals
on log ratios. Times are medians of those process medians.

| Sites | Width | Routed, ms | Direct, ms | Direct / routed (95% interval) |
| ---: | ---: | ---: | ---: | ---: |
| 2 | 16 | 66.54 | 74.88 | 1.126 (1.118–1.134) |
| 3 | 32 | 251.63 | 274.36 | 1.090 (1.080–1.099) |

The direct prototype kept vector staging and used bounded face channels
while leaving device redistribution, color dependencies, device error
votes and synchronization intact. A second prototype also changed packet
storage. It took 74.73 ms at two sites. For both prototypes, field digests,
residuals, background and logical traffic matched the control at widths
2, 4, 8 and 16 on two and three sites and also at 32 on three sites.
Direct routing lost all 20 routing pairs. The production solver retains
routed CUDA faces. These single-device contention tests give no estimate
for separate devices or nodes. There was no redistribution or event-overlap
experiment.

## Repeating the comparison

Configure against the same HPX installation for every variant. From the
OctoII root, after reserving the CPU pairs, a Release build and an example
three-locality run use the following commands. Select launcher binding
for the reserved host. On Sagan use the coordinated affinity guards.

```sh
export TMPDIR=/var/tmp
b=$(mktemp -d /var/tmp/poisson_streams.XXXXXXXX)
cmake -S benchmark/gravity_compare/hpx2_poisson -B "$b" \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS=-march=native -DHPX_DIR="$HPX_DIR"
cmake --build "$b" --parallel 1
mpiexec -n 3 "$b/poisson_streams" --hpx:threads=1 --hpx:localities=3 \
    --hpx:ini=hpx.parcel.mpi.enable=1 --hpx:ini=hpx.parcel.bootstrap=mpi
```

Set `POISSON_SRC` at CMake configuration to point to a matched directory
containing `amr_poisson.cpp` and all its `.ipp` files. Build separately for
each revision. For CUDA, supply the corresponding compiled slab object
with `-DSLAB_OBJECT=/absolute/path/to/slab.o` and set `POISSON_DEVICE=1`
at runtime. The driver selects device execution explicitly and checks
that an owned device slab was actually allocated.

For a separate profile, use an APEX-enabled HPX build and configure
with `-DOCTOII_WITH_APEX=ON`. Run with `APEX_DISABLE=0 APEX_SCREEN_OUTPUT=1`.
The `octoII.amr.poisson.verify.us` counter covers the complete verification
action on its executing locality, including setup, solves and checks.

The default test first rejects a nonfinite source, then solves a new
source, a constant source and a different source using one instance.
It uses widths 2, 4, 8 and 16 and verifies the residual limit, cycle
count, owner accounting and zero solution. Compare sorted `field` lines
across implementations. They contain rank, width, number of repeats,
total logical bytes and packets, a digest of every residual, mean and
local potential value including both ghosts, and error count.

Set `POISSON_WIDTH` to one power of two from 2 to 64 to restrict the run.
With `POISSON_TIME=1` the first solve warms up the instance and all
following solves use varying nonconstant sources. Set `POISSON_REPEATS`
to the desired number of timed solves. The reported milliseconds exclude
the synchronization before each solve, the maximum after it, and the
digest and checks. The first solve still contributes to the field digest.
