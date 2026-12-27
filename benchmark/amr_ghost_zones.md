# Ghost widths by operation

Depth is measured in cells at the receiving level. A stencil radius of one
can require zero stored ghost cells on a periodic grid. A single coarse
neighbor can span two fine layers. Scratch space, packet contents and
stencil reach are tracked separately.

## Hydro on patches

| Operation | Neighbor cells used | Field data |
| --- | --- | --- |
| Euler moment limiter | One face layer | All conserved and dual-energy modes. A bound reads both a lower mode and the moment facing it. |
| SRHD and Helmholtz component limiters | One face layer | For degree two, means and slopes (3 modes in 2D, 4 in 3D). A coarse polynomial prolonged onto a fine patch needs its quadratics as well. |
| Euler dual-energy switch | One layer including edges and corners | Maximum of the energy mean over the whole 3×3 or 3×3×3 stencil. No other field is needed solely for a diagonal neighbor. |
| Fluid and partial-density fluxes | One face layer | Full face donors for limited RK states or ADER space-time polynomials. No separate partial-density payload for zero or one species. |
| Composition correction and gravitational work | One face layer | Species donor fractions or budgets, or one scalar potential, balance or share per interface donor. |
| Mean checks, positivity scaling, material sources | Zero | Local fields and quadrature nodes. |

Across a 2:1 interface, a face integral needs the 2^(D−1) touching children.
A volume projection and a coarse entropy maximum need all 2^D children.
Dropping the second fine layer from those two calculations changes the
discretization. The triangular restriction in
[amr_transfer.hpp](../include/amr_transfer.hpp) prevents high child modes
from feeding lower parent modes.

[ExchangePlanD](../include/amr_exchange.hpp) builds the geometry.
[Partition](../include/amr_distribution.hpp) merges repeated requests per
peer and donor. It assigns face slots first, extra volume slots second and
diagonal-only slots last, preserving the original wire order. Each stencil
tracks whether its receivers are at the same, finer or coarser level.
[HydroPacket](../include/amr_halo_fields.hpp) uses those masks to select
fields and histories without another message or transmitting indices.

Refined hydro defaults to subcycling. Use `--amr.subcycle=false` for a
common step. With subcycling, the timestep at level L is the coarsest
active step divided by 2^(L−Lmin).
A waiting parent still supplies data. A diagonal-only donor needs the
initial energy mean and the first two RK increments, or only the P0 and P2
time coefficients of the ADER energy mean at the midpoint. A mixed face
also needs its predictor for the provisional solve and reflux. A donor
serving multiple stencils supplies their union.

The CPU patch limiter allocates V + 2 sum(V / n[d]) slots per required
mode for a box of volume V and axis lengths n[d]. A 4³ leaf uses 160
slots per mode instead of 216. The full 216-slot shell is retained for
the single energy maximum. Remote storage adds diagonal slots only to
the host energy rows that can be read. CUDA hydro batches import just
the face and volume slots. The host handles the entropy stencil.

## Other paths

| Operation | Reach and storage |
| --- | --- |
| Uniform DG hydro, MHD and radiation | Periodic indices and face traces use owned storage. The component and characteristic limiters transform only one physical face of lower modes at a time. A singleton needs both physical faces together. Local updates need no neighbor strip. |
| Adaptive MHD | Face solves use the touching subfaces. Constrained transport uses incident edges and faces. The plan omits hydro limiter ghosts. |
| Periodic finite-volume M1–M4 | One axial neighbor. Wrapped cells use owned storage. A Gaussian pulse stores only ceil(n/2)³ cells per state, forming reflected values at faces. A zero-duration evolution needs no second state. The CUDA interface still accepts existing padded callers. |
| Adaptive M1–M4 | Face means only. A planar beam exchanges along x only. No limiter-volume or entropy stencil. |
| Coupled gas and M1 with independent meshes | The local source exchange integrates the overlapping volumes. Each transport operator keeps its own face reach. |
| Flux-limited diffusion | The Cartesian reconstruction uses immediate neighbors for a slope. Reconstructing the adjacent cell can reach the second cell in owned storage. Adaptive face evaluation and diffusion matrix products use adjacent cells. |
| Uniform multigrid | The finest potential uses radius order/2 for the axial derivatives. Coarse error solves use one layer. Interpolation can read edges and corners. The scalar RHS has no potential halo. Periodic device kernels can wrap directly. |
| Distributed Poisson and particle work | One low and one high x plane for a nonempty slab. Transverse directions wrap locally. The saved particle work needs only the preceding plane at a split. Empty owners participate without allocating a slab halo. |
| Linear GR and first-order CCZ4 DG | Adjacent traces for spatial face terms. Pointwise sources are local. |

FFT strides, isolated-boundary convolution padding and the physical
boundary data of a Poisson solve serve different purposes from extra
layers of evolved cells. They must be sized by those operators.

The distinction between a face stencil and a full shell parallels
[PETSc's star stencil](https://petsc.org/main/manualpages/DMDA/DMDA_STENCIL_STAR/).
[AMReX's boundary fills](https://amrex-codes.github.io/amrex/docs_html/Basics.html)
also separate components and ghost depth. The field choices above follow
the actual DG and source operators in this repository.

## Reproducible checks

Run the `AmrHalos.*`, `Subgrid.UniformLimiterMatchesPaddedFaces` and
`PeriodicRadiation.CompactMirrorMatchesPaddedOctant` GoogleTests.
In a CUDA build also run `CudaRadiation.*`. The mirror tests use an
independent padded sweep on CPU and compare legacy, compact and full
periodic grids on the GPU.

With the project's two-locality HPX launcher configured, build
`check_amr_partial` and run `ctest -V -R AmrDistributed.FieldHalos`.
[The test](../tests/test_amr_partial.cpp) initializes a periodic width-8
mesh of two-cell octree blocks with three active levels, assigns patches
to two owners, exchanges a scalar potential and advances two steps. It
checks every owned gas mode and every partial-density mode against the
same layout on one locality. Each site prints its own payload and
nonempty packet counts. Sum the two rows per case. These counters
exclude transport headers, runtime protocol traffic and allocator overhead.

## Two-locality payload comparison

On Sagan the same CPU test and mesh were used with the pre-change
`1633d33f` implementation and the field-selective exchange. Both used
HPX with Helmholtz enabled. RK and ADER use three partial densities,
as does the Helmholtz test. SRHD has none. The maximum absolute
difference from the corresponding single-locality run was zero in
every case, including the timestep and the gravity donor check.

| Physics | Dimensions | Stepping | Original bytes | Selected bytes | Saved | Packets in each run |
| --- | --- | --- | ---: | ---: | ---: | ---: |
| RK | 2D | synchronized | 541,544 | 487,064 | 10.1% | 38 |
| ADER | 2D | synchronized | 250,792 | 225,048 | 10.3% | 18 |
| SRHD | 2D | synchronized | 340,784 | 226,048 | 33.7% | 32 |
| RK | 3D | synchronized | 8,883,904 | 8,275,944 | 6.8% | 38 |
| ADER | 3D | synchronized | 3,763,264 | 3,504,504 | 6.9% | 18 |
| SRHD | 3D | synchronized | 6,104,128 | 3,764,968 | 38.3% | 32 |
| Helmholtz | 2D | synchronized | 448,400 | 320,896 | 28.4% | 32 |
| RK | 2D | subcycled | 1,293,080 | 912,472 | 29.4% | 122 |
| ADER | 2D | subcycled | 438,824 | 380,584 | 13.3% | 42 |
| SRHD | 2D | subcycled | 753,200 | 422,656 | 43.9% | 116 |
| RK | 3D | subcycled | 18,763,168 | 14,588,888 | 22.2% | 122 |
| ADER | 3D | subcycled | 5,968,192 | 5,533,992 | 7.3% | 42 |
| SRHD | 3D | subcycled | 12,014,528 | 6,719,688 | 44.1% | 116 |
| Helmholtz | 2D | subcycled | 1,096,832 | 648,016 | 40.9% | 116 |
| **Total** | | | **60,660,640** | **46,010,768** | **24.2%** | **884** |

These are application counters on a deliberately interleaved layout.
The saving depends on which donors cross rank boundaries. The table
does not measure peak memory, wire bytes or execution time.

The two-locality test was also run with CUDA enabled on an RTX 3090.
Every case matched its same-backend one-locality reference. Euler RK,
ADER and 2D SRHD used device paths. The 3D SRHD and Helmholtz cases
used their host fallbacks. The standard CTest registration selects CPU.
