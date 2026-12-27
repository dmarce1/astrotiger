# Distributed Euler gravity on CUDA

Use the normal distributed AMR launcher with a CUDA build. Set `ASTROTIGER_CUDA=1` in the environment of every HPX locality and expose the appropriate GPU to each process. A forced request fails collectively if any locality lacks a device. Automatic selection requires agreement across owners. Set `ASTROTIGER_CUDA=0` to run the CPU reference. Compare `gpu_poisson_cells` with `poisson_cells` in the distributed report to check coverage across intervals and regrids.

## What runs where

The stationary periodic 3-D Euler solver uses the same 24 symmetric multigrid V-cycles with RK or ADER and either time schedule. HPX distributes hydro patches and Poisson slabs independently. Each GPU deposits overlapping leaf averages and particle clouds, solves its part of each multigrid level, and samples the potential, centered acceleration and residual work. Transfers between owners use the existing HPX routes and host buffers. No locality constructs a replicated Poisson grid. Small levels may have fewer active slabs than localities.

The ordered sums for centering, gauge, residual diagnostics and the shared force and torque fit stay on the host. This preserves the order of floating-point additions across partitions. The GPU applies the affine correction and both DG kicks, and computes particle updates and their work. Particle IDs, migration and routing remain with HPX. Intermediate data cross the host at communication and patch integration boundaries.

Every accepted substep contributes to the integrated mass register. Retrying a step overwrites the initial kick debit. At synchronization, the midpoint potentials are exchanged on boundary strips. Each owner gathers its side of each face or fine mortar using its own cell volume. A cell can borrow heat only from its face neighbors. All owners must agree on admissibility before energy is committed.

At an adaptive event the complete leaf state is already on the console. Its GPU tags and projects a candidate hierarchy. HPX computes the candidate field at fixed time on the distributed slabs. The console GPU debits the new gas and particle binding and settles heat before replacing the accepted mesh. Species-bearing regrids retain the existing host projection. The CPU and single-locality paths remain available.

## Related approaches

[Nyx](https://arxiv.org/abs/1301.4498) couples AMR gas dynamics to particle–mesh gravity with subcycling. [GAMER](https://arxiv.org/abs/0907.3390) uses GPU hydrodynamics and gravity with a host-managed adaptive hierarchy. This implementation retains AstroTiger’s existing HPX communication, DG mass fluxes and binding-energy remap.

## Correctness check

Build `cuda_gravity_hpx` and run `AmrDistributed.CudaGravity` in a CUDA build configured with `ASTROTIGER_AMR_LAUNCHER`. The test needs two HPX localities with visible GPUs. It compares every gas coefficient and particle against a CPU reference, exercises coarsening and refinement with a Poisson resolution change, and checks that all reported Poisson cells took the GPU path. Box angular momentum and center of mass are checked during regrids and in a quiet-boundary subcycle. The quiet case holds CUDA hydro fixed and compares the distributed GPU gravity update with a single-locality CPU field and kicks. The eight general cases use all-CPU reference evolution. Periodic wrapping can change those two box moments during general transport.

## Interpolation arithmetic on MrCharlie

The interpolation weights use integer overlap lengths in all three
directions. Dividing their product by the cube of the **global** Poisson
width gives the fractional volume. A slab uses the same width as every
other owner, even when it owns only one plane. The resident solver already
knows the full cell count, a power of two at most 2048³. Both paths now
pass the inverse count as one double per kernel launch, preserving the
original product order in each cell. The patch adds no buffers or HPX
traffic. It leaves the paired residual products unfused to preserve exact
cancellation under the project's strict rounding policy.

On the Quadro P400, two runs of the resident [CFL and cycle
probe](cuda_euler_cfl/README.md) reproduced all 4,978,352 reference bytes.
Two HPX localities sharing this GPU over loopback TCP also reproduced the
control's printed diagnostics in all eight coupled cases and both quiet
tests. The largest relative energy error was 4.71 × 10⁻¹⁷. The cold mortar
and split slab checks passed. These results cover a single physical GPU.

The sm_61 interpolation kernel sizes from `cuobjdump -sass`, counting
instruction slots including padding, fell from 612 to 600 for the resident
kernel and 804 to 750 for the slab kernel. Neither revised kernel spilled
registers. These are static counts. No wall time speedup is inferred.
