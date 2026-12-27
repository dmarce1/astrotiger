# Where isolated HPX gravity spends its time

On MrCharlie, the fourth-order 128³ isolated solve took **242 ms** at eight
localities versus **37.2 ms** periodic. The largest cost was computing local
FFTs on the padded grid. The largest demonstrated improvement came from sending
physical planes directly to their owners. This reduced the isolated time to
**191 ms** with the same potential and force checksums. A second comparison
in reverse order gave 230 and 202 ms. Both runs used the same fixed mesh.

[All 48 profiles](profile.csv) include setup, first use, warm timings, errors
and payload counts. The [original comparison with multigrid](distributed.md)
is separate. These experiments leave the production solver unchanged.

## Scaling

Each column gives the median warm solve in milliseconds. Each locality has
one physical core. The one-site path has no peers, so both transfer methods
use the same one-site result for speedup.

| 128³, fourth order | 1 | 2 | 4 | 8 | 1 to 8 |
|---|---:|---:|---:|---:|---:|
| Periodic | 217.4 | 122.1 | 67.8 | 37.2 | 5.84× |
| Isolated | 1003.1 | 623.6 | 430.9 | 241.6 | 4.15× |
| Isolated with direct HPX channels | same | 603.0 | 361.5 | 190.5 | 5.27× |

At 64³ the isolated channel control took 18.25 ms versus 23.48 ms at
eight localities. At two it was slightly slower (67.03 versus 65.56 ms).
For 128² isolated, the existing solver ran in 2.47 ms at one site and
1.34 ms at either four or eight. Direct channels gave 1.17 and 1.16 ms
at four and eight. Eight sites made little difference over four on that mesh.

## Why this happens

[The padding rule](../../src/gravity_fft_kernel.hpp) includes the force
stencil's exterior samples. For N=128 and two ghost layers the largest
source-to-target offset is 129 cells. The smallest half-width using only
factors 2, 3, 5 and 7 is 135. The resulting 270³ transform has
9.39 times the physical cell count. Only 128³ source cells are populated.
The [slab solver](../../src/gravity_fft_distributed.cpp) currently transforms
all planes, even the planes known to be zero. With eight sites only four
of the eight padded x slabs intersect the source. The remaining owners
still perform local FFTs and participate in the transposes.

These stages are **mean milliseconds per locality** over all warm samples.
They add to mean rank time. The preceding table uses the median of the
slowest locality in each sample, so the two totals differ.

| 128³, fourth order | Local FFTs | Two transposes | Load and extract | Spectral multiply | Normalize | Force | Mean |
|---|---:|---:|---:|---:|---:|---:|---:|
| Periodic, 1 | 49.7 | 2.5 | 8.0 | 1.6 | 8.6 | 148.0 | 218.4 |
| Isolated, 1 | 833.9 | 33.1 | 33.2 | 20.1 | 2.8 | 94.9 | 1018.0 |
| Periodic, 8 | 6.2 | 2.8 | 6.3 | 0.2 | 1.5 | 20.0 | 37.0 |
| Isolated, 8 | 111.7 | 66.5 | 50.1 | 5.2 | 0.5 | 12.9 | 246.8 |
| Isolated, 8, channels | 111.4 | 46.0 | 18.6 | 5.0 | 0.5 | 12.9 | 194.5 |

* **Local transforms scale well.** Isolated local FFT time fell by 7.47×
  on eight cores. At one locality the two slab transposes still perform
  local memory rearrangements. The isolated cost is already high there.
* **Communication limits strong scaling.** The two transposes move 264.74 MiB
  between localities for isolated versus 28.44 MiB for periodic at eight sites.
  Both used 112 data packets. Physical plane transfers add 32.88 versus
  4.00 MiB. Those byte counts exclude the communicator's intermediary hops,
  protocol messages and local copies.
* **The field exchange delays the forward transpose.** The standard path
  routes a vector of vectors through [the shared communicator](../../src/amr_collectives.cpp).
  The control derived the nonempty source/destination pairs from the same
  slab mapping and used tagged HPX channel sends and receives. Mean time
  inside the field exchanges fell from 39.7 to 9.5 ms. The FFT transpose
  algorithm and payload stayed fixed, yet its ready-token waits fell from
  30.7 to 10.2 ms. The forward transpose accounted for nearly all of that
  reduction. This is consistent with less arrival skew after loading.
  Completion waits stayed near 17 ms. These waits include scheduling and
  synchronization, so they do not directly measure link bandwidth.
* **Kernel construction is paid once per solver.** At eight sites isolated
  setup took 332 ms, including mean first and second cosine stages of 180
  and 24 ms. The cached kernel costs about 5 ms to apply on each warm solve.
  In 2D, single-site isolated setup took 412 ms while the two cosine stages
  together took only 3.58 ms. Time the Bessel-function initialization separately
  before tuning 2D setup. It was outside those two timers.

## Changes worth testing next

1. **Use sparse HPX transfers for the padded field.** At 128³ the reductions
   were 3%, 16% and 21% at two, four and eight sites. The reversed eight-site
   comparison gave 12%. Cache the routing and reuse packet storage. Preserve
   the existing order of plane unpacking and retain a small-message control.
   The [HPX collective documentation](https://docs.hpx.dev/latest/html/libs/full/collectives/api/all_to_all_hpx_collectives_all_to_all.html)
   distinguishes direct and routed exchanges.
2. **Delay padding and discard unused inverse planes early inside hpxfft.**
   [Caprace, Gillis and Chatelain, sec. 3.2](https://arxiv.org/pdf/2006.09300#page=7)
   and [FFTW's pruning notes](https://www.fftw.org/pruned.html) describe skipping
   entire zero lines. Keep the physical x distribution through the local
   forward transforms. Transform z on occupied (x,y) rows, pad y when needed
   and insert x zeros on the receiving mode owner. Reverse that process and
   return only the N+4 needed x planes, followed by neighbor halos. For this
   case the x extent summed over both transposes would drop from 540 to
   260 planes before local traffic and halos. This is a work estimate.
   Retain the transposed spectrum, isolated zero mode and exterior ghosts.
   Check corner impulses and all force orders against local FFTW.
3. **Tune packet size by machine.** With channels, lowering
   `HPXFFTW_STRIP_KIB` from 8192 to 512 cut the eight-site transpose
   mean from 46.0 to 31.8 ms but raised data packets from 112 to 560 for
   identical bytes. Total median was 186.4 ms versus 190.5 and 201.7 ms
   in the two channel runs. At four sites it fell from 361.5 to 341.0 ms
   with 552 versus 48 packets. The eight-site incremental gain is within
   the observed variation. Check multiple nodes before changing the default.
4. **Reuse plans and the Green spectrum.** The 264³ channel trial at eight
   sites reduced setup from 277 to 171 ms and FFT traffic to 247.52 MiB.
   Warm time was effectively tied at 190.6 versus 190.5 ms. This width
   divides evenly across eight sites and uses one factor of 11, allowed by
   [FFTW](https://www.fftw.org/fftw3_doc/Complex-DFTs.html). The relative
   force error remained 2.01448e-6, with a different field checksum.
   Reducing to 256³ would lose the outer fourth-order ghost samples.
   Second order can use 256³, but its force error was 7.28425e-4.
5. **For periodic solves, optimize the force loop.** At eight sites it
   took 20.0 ms of a 37.0 ms mean. A contiguous row stencil with wrapped
   edges handled separately would target this cost. It is a lower priority
   for the isolated case.

## Measurement and CSV conventions

One exclusive MrCharlie run on 2026-12-27 from 13:30:58 to 13:32:09 CST.
Mean host busy fraction was 0.19% at preflight and peak assigned load was
0.99%. Use the first P CPUs from 6, 7, 8, 9, 10, 12, 13, 15. Each locality
uses one worker. All communication goes through HPX. This measures one node.

The scratch build used the [same waves and compact sources](distributed.cpp),
strict arithmetic (`-O3 -march=native -fno-fast-math -ffp-contract=off`),
the distributed FFT source and force guard from `1286a4b`, hpxfft
`f562349fa230` and the prior scaling build's unchanged supporting libraries.
The instrumented executable's SHA-256 was
`ac71ea56e83fa2cf68311a99bf759c6922749519d102739650b69f77d2c8df4e`.
The two-site 16³ correctness control ran first with timers disabled.
No new inter-site barriers were added within the timed solve.

* `mainP` uses the original width rule except for the explicit M=264 test.
  `again8` reverses the channel and standard order. `stripsP` uses 512 KiB
  packets with channels. `smallP` and `squareP` cover 64³ and 128².
  D is dimension, N physical width, M transform width, and peer=1 selects
  direct field transfers. All other runs used an 8192 KiB packet target.
* Times are milliseconds. Setup and cold are separate rank maxima. Each
  sample includes all accelerations. Warm median, minimum and maximum are
  over five rank maxima in 3D and seven in 2D. The phases use arithmetic
  means over all ranks and repetitions. The DCT timers cover planning and
  execution. Local FFT sums the trailing and leading transforms in both
  directions. The fields column includes load and extract. Field exchange and validity
  are parts of fields, and ready and completion waits are parts of transpose.
* Payloads are aggregate outgoing MiB per warm solve, counting each remote
  payload once. Field packets count nonempty logical peer buffers, FFT
  packets count actual outgoing data strips. Neither includes control traffic.
  The digest summarizes per-rank bit checksums over the final potential slab
  including ghosts and all physical force components. All 15 repeated
  same-geometry comparisons matched, including the reported relative L2
  errors. Changing M changes the sampled kernel.
