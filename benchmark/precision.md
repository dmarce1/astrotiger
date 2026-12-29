# Lossless storage checks

The comparison runs one solver case per process. Both versions use the same
probe sources, compiler, arithmetic flags and machine. Physical fields, solver
coefficients at evaluation time, fluxes, accumulations and particle coordinates
remain binary64. The restriction weights in the FLD owners still use the
original sequence of long-double divisions.

## Representations and limits

* A 3D AMR ghost stores its padded cell index, first donor, group index in a
  patch-local overflow pool, child and count. A patch with more than 2³²
  padded cells is rejected when building halos. Face schedules use 32-bit
  ordinals when possible and fall back
  to serial traversal above that range. The parallel schedule is absent in
  the serial memory probe.
* Composite FLD stores the side in finest-cell units, including ghost slots.
  The hierarchy limits it to 32,768. Products are widened first, so even the
  largest cube fits within 45 magnitude bits. The fine-grid mass still includes
  boundary corrections. Regrids keep a depth per donor and a shared table.
* Fixed subgrids recover centers from the original origin and cell indices.
  CUDA hydro shares binary64 width and step scale per distinct metric. A
  separate initial scale is retained for imported cells. CUDA MHD scales the
  rounded reciprocal of the root spacing by an exact power of two. Monte
  Carlo transport combines the root spacing with a dyadic level factor.
* A particle block stores one common binary64 mass followed, when necessary,
  by an explicit column starting at the first bitwise mismatch. Ordered AMR
  streams pair two 32-bit IDs when the gap fits in 21 bits. Individual IDs
  retain the prior exact 53-bit range. Existing checkpoint rows are unchanged.
* FMM allocates one binary64 moment tensor per box, with direct indexing.
  Activity flags let the solver skip empty source boxes. A box with
  cancelling positive and negative sources remains active. The eight
  parity rows store ±1 in signed bytes. With 170 entries per row, the
  default 3D table saves 8 × 170 × (8 − 1) = 9,520 bytes of static storage.
  The heap measurements below exclude that table.
* `Rational` accepts integer components up to 64 bits wide, normalizes
  their signs and checks the reduced result against
  signed 64-bit limits using double-width intermediates. It constructs the
  third-order RK weights and exact Hermite derivatives at compile time.
  Hermite stores checked 32-bit integers and widens before evaluation.
  Changes to the rounding order of existing non-dyadic transfer operators
  are deliberately excluded.

## Design references

[p4est's coordinate system](https://p4est.github.io/api/p4est-latest/forest_coordinates.html)
uses integer lattice positions for adaptive cells. This works here because
the mesh already has exact integer coordinates. The positions of freely
moving particles have no such invariant. The
[ExaHyPE ADER-DG experiments, section 7](https://arxiv.org/pdf/2504.06889#page=22)
also show that sensitivity to reduced precision depends on the kernel.
These checks therefore leave the evolved modes at full precision.
[Boost.Rational](https://www.boost.org/doc/libs/1_92_0/libs/rational/rational.html)
uses relatively prime components with a positive denominator. The local
class follows that convention and range-checks the reduced result after
computing each operation in a wider integer type.

## Measurements on MrCharlie

The reference is `7ddecd55`. The probes ran in release mode with GCC 13,
CUDA 12.0 (GCC 8 host compiler) and a Quadro P400. Comparing the same backend
before and after with `cmp` gave **18/18 CPU and 7/7 CUDA files identical**.
Each file compares one backend across the two revisions. This check does
not establish equality across backends or on other hardware.

The original mixed-precision run on `14298ad5` passed 384 targeted CPU tests
and 82 device checks. The CPU selection covers AMR, gravity, FLD, Monte
Carlo FLD, dark matter, 2LPT, MHD, WENO and the rational coefficients.
Five two-site HPX checks covered AMR boundary and slab exchange, gray and
multigroup diffusion owners, and distributed 2LPT. For the latter, the
maximum absolute differences from serial in position and momentum were
both zero across 686 particles.

### CPU heap deltas

| Case | Before (B) | After (B) | Saved (B) | Saved (%) |
|---|---:|---:|---:|---:|
| Uniform AMR ghosts | 17,229,424 | 9,246,320 | 7,983,104 | 46.33 |
| 2× AMR ghosts | 2,381,808 | 1,272,256 | 1,109,552 | 46.58 |
| 3× AMR ghosts | 3,374,880 | 1,965,744 | 1,409,136 | 41.75 |
| 2× AMR face schedule, two workers | 2,970,848 | 1,483,520 | 1,487,328 | 50.06 |
| 2× composite FLD | 13,056,416 | 12,071,904 | 984,512 | 7.54 |
| 3× composite FLD | 15,059,984 | 14,095,216 | 964,768 | 6.41 |
| Fixed 8³ CT grid | 997,744 | 985,408 | 12,336 | 1.24 |
| Equal masses | 3,674,112 | 3,149,824 | 524,288 | 14.27 |
| Last mass differs by one ULP | 3,674,112 | 3,149,856 | 524,256 | 14.27 |
| Alternating masses | 3,674,112 | 3,678,208 | -4,096 | -0.11 |
| Contiguous 32-bit IDs, packet | 4,198,400 | 3,936,256 | 262,144 | 6.24 |
| Wide IDs, packet | 4,198,400 | 4,198,400 | 0 | 0.00 |

The uniform 64³ case has 249,856 ghosts on 8³ blocks. Refined cases start
at 32³ and tag the center, giving 36,352 and 46,080 active cells. The
separate two-worker case has 100,224 scheduled faces on a refined 64³
mesh. HPX allocations and allocator reuse can move this heap reading.
The particle cases use 65,536 rows. Alternating masses require a second
allocation, with the same 3,670,016 bytes of payload as before and one
additional allocator page in this run. The paired packet payload fell from
4,194,304 to 3,932,160 bytes. No bytes are attributed to wide-ID packing.

### FMM storage follow-up

The FMM probes were repeated on MrCharlie with the packed storage in
`7f36bea4` and with dense moment storage restored. Both builds used the
same signed-byte parity tables. The input labels describe the source
field. Both cases now allocate the same number of moment tensors.

| 32³ source field | Packed heap (B) | Restored heap (B) | Increase (B) |
|---|---:|---:|---:|
| Three signed sources | 1,464,176 | 2,254,656 | 790,480 |
| Dense field | 2,254,336 | 2,254,656 | 320 |

Each 262,144-byte potential file matched both the packed run and the
original `7ddecd55` reference byte for byte. The three-source case has
two adjacent cells of opposite sign and one distant source. A positive
atmosphere in an isolated solve generally fills every box. For periodic
gravity, mean subtraction usually gives empty mass cells a nonzero
source. In both situations the packed storage offered little benefit.

### Peak live CUDA allocations

| Case | Before (B) | After (B) | Saved (B) | Saved (%) |
|---|---:|---:|---:|---:|
| 2D RK | 87,772 | 86,668 | 1,104 | 1.26 |
| 3D rotating RK | 916,596 | 910,116 | 6,480 | 0.71 |
| 3D rotating ADER | 719,940 | 713,460 | 6,480 | 0.90 |
| 3D CT MHD | 4,969,760 | 4,966,496 | 3,264 | 0.07 |
| 2× composite FLD | 13,718,060 | 13,209,132 | 508,928 | 3.71 |
| 3× composite FLD | 15,876,428 | 15,231,308 | 645,120 | 4.06 |
| Monte Carlo transport | 6,384 | 6,144 | 240 | 3.76 |

The fluid probes use a width-six root mesh with a refined corner.
The RK and ADER cases each run synchronized and subcycled steps.
The ray case crosses both ways at each of 24 coarse/fine quadrants.
Hydro topology records dropped from 56 to 32 bytes in 2D and from 72 to
48 bytes in 3D, plus 24 bytes per shared metric. MHD geometry fell from
40 to 28 bytes in 3D. Each Monte Carlo leaf fell from 48 to 32 bytes.
The measured peaks include the other allocations made by these workloads.

## Reproduction

Use two separate source trees. Copy `benchmark/precision*` from the candidate
to the baseline as well. The probes require Linux with glibc 2.33 or newer.
Use the same HPX, dependency paths and configuration in each tree. For
example, on a machine with the required CPU and CUDA development packages,

```sh
cmake -S . -B build \
  -DCMAKE_PROJECT_octoII_INCLUDE="$PWD/benchmark/precision.cmake" \
  -DCMAKE_BUILD_TYPE=Release -DOCTOII_BUILD_MMS=OFF -DOCTOII_JAMES=ON \
  -DCMAKE_CXX_FLAGS_RELEASE="-O1 -g0 -DNDEBUG -fno-fast-math -ffp-contract=off" \
  -DOCTOII_CUDA=ON -DCMAKE_CUDA_ARCHITECTURES=61 \
  -DCMAKE_CUDA_HOST_COMPILER=/usr/bin/g++-8 \
  -DCMAKE_CUDA_FLAGS_RELEASE="-O2 -DNDEBUG"
cmake --build build --target precision_memory precision_particles precision_fluid precision_faces
mkdir -p results
# Two available CPUs in the process mask are required by precision_faces.
build/precision_faces results/faces.bin
for test in ghost ghost2 ghost3 fld2 fld3 sparse dense gpu2 gpu3 rays; do
    build/precision_memory "$test" "results/$test.bin"
done
for test in equal unequal mixed packet wide; do
    build/precision_particles "$test" "results/$test.bin"
done
for backend in cpu gpu; do
    for test in rk2 rk3 ader3 mhd; do
        build/precision_fluid "$test" "$backend" "results/${backend}_$test.bin"
    done
done
build/precision_fluid fixed cpu results/cpu_fixed.bin
```

Select the CUDA architecture and host compiler for your system. For a CPU-only
build set `OCTOII_CUDA=OFF` and omit GPU cases. Compare the
matching files with `cmp`. Files use native byte order. The ghost cases dump
points, child indices, all donors in order and the full interface list.
Fluid dumps include timesteps, all modal fields and the CT potential where
present. FLD dumps include the residual and all values after each step.
FMM emits the potential at every interior cell. The particle probe writes
the reconstructed rows and the decoded IDs for the communication cases.

Heap measurements are the changes in `mallinfo2().uordblks + hblkhd`
around each construction or solve. They include allocator rounding, vector
capacity and retained allocations. They exclude stack and static data.
GPU probes wrap successful CUDA allocation and free calls and report the
largest total of live requested bytes. Driver and context overhead are
excluded. These cases use different physics and meshes. Their savings
should be interpreted separately.
