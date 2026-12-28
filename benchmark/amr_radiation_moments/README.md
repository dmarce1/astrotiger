# Gaussian M1 owner pilot

This is a private CPU test for `gaussian_pulse_m1`. It registers no public
driver. The production reference is `gaussian<RadiationState>` in
`src/radiation_run.cpp`. The unit-periodic slab has 256 base cells, order
3 DG, zero initial flux and stationary scattering with extinction 5.
`RadiationState<double, 1>` stores flux before energy. There are six
coefficients per cell. This test uses unit light speed through t = 0.2.

[Rosdahl et al.](https://arxiv.org/abs/1304.7126) used M1 transport on AMR
with first-order Godunov updates. [DG-IMEX two-moment work](https://arxiv.org/abs/2309.04429)
couples a DG spatial discretization to implicit-explicit stages.
The pilot keeps `Scattering<3, 1>`, its four IMEX stages, the matched
Bernstein M1 cone limiter, Lobatto flux quadrature and the HLL solve.
The static mixed mesh refines [1/4, 3/4) by two. All leaves advance
synchronously. Each interior patch face carries one positive-x numerical
flux. A remote boundary exchanges one two-component endpoint trace in
each direction. Both owners solve the same oriented interface with the
centre-to-centre optical depth. Stage messages carry no volume modes or neighbor addresses. The geometry and placement must agree across participants.

The references are test-only. A serial owner covers the same leaves in
canonical order for bit comparisons. A separate `HyperSubgrid` runs the
original periodic discretization. On the uniform mesh this is the
original Gaussian M1 problem. On the mixed mesh the independent control
uses a piecewise affine coordinate map, advancing 384 computational cells
at the fine spacing and halving the transport increment for each physical
coarse cell. Scattering is applied in physical time. All faces are thin
in this case, so the HLL optical-depth correction is identically one.
The catalog's P1 telegraph comparison describes a different closure.

The tests check every accepted step, all modes, energy, signed flux,
reflection parity including odd Legendre modes, and the independent
[longitudinal pressure law](https://www.astro.umd.edu/sites/default/files/theses/people/2013Skinner.pdf#page=32).
They also minimize the quadratic polynomials
E and E ± F over each entire cell. The two-site run reverses owner labels
as a second check and exercises a failed one-sided initialization and
inconsistent step sizes.

## Static meshes on MrCharlie

We tested this pilot on 0534c80 using GCC 13.3 with contraction disabled
and one HPX worker per locality. The table gives maximum absolute differences over
initial conditions and every accepted step. The serial owner comparison
checks the bit patterns of all six coefficients. The mixed tests include
the natural 320/64 cell split and its reversal.

| Mesh | Steps | Bit mismatches | HyperSubgrid | Reflection | Energy |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uniform 256 | 427 | 0 | 0 | 1.499e-15 | 4.441e-16 |
| Mixed 384 | 854 | 0 | 2.776e-15 | 2.276e-15 | 3.886e-16 |

The final two-owner sums, checked separately for both placements, cover
384 cells. The energy error was −1.388e-16 and the net flux was −1.55e-17.
The largest error in the independent angular pressure check was 1.665e-16.

Each mixed run has 3,416 stages. One coarse–fine face and the periodic
seam cross owners. At each stage, each owner sends two traces together
in a 32-byte buffer. Both owners together send 218,624 trace bytes in
6,832 nonempty peer buffers. The stepper calls 3,416 HPX exchanges and
5,124 four-double maximum reductions per locality for stage acceptance
and clock checks. These are logical counts. They exclude framework
overhead, initialization and test diagnostics including the separate
final owner budget. No wire measurement or speedup is claimed.

## Moving DG mesh

The moving case starts with a fine patch on [3/8, 5/8). Every 64 accepted
steps it compares absolute mean fluxes on the right half of the slab,
averaging siblings first. It rounds the peak position to the nearest
four base cells and mirrors a 32-base-cell band about the slab midpoint.
Both fine bands stay inside the domain. The central coarse strip uses
patches of at most 16 cells, so the natural load-balancing cut can move.
These are pilot choices for this symmetric pulse. All 320 active leaves
advance together. This is separate from the FV driver.

Following [Schaal et al.](https://arxiv.org/abs/1506.06140), the remap uses
the existing Legendre child expansion and mass-adjoint L² projection.
Coarsening happens at the donor and refinement at the destination. Each
peer sends just the overlapping rows it loses, batched in physical order.
Each transferred row contains all three modes of F and E, with no indices.
Equal-level transfers copy all six doubles. The receiver applies the
existing mean-preserving M1 limiter, consistent with the approach of
[Hunter et al.](https://arxiv.org/abs/2501.06388). One negative vote after
exchange discards the candidate everywhere. Retrying the remap preserves
the accepted transport step.

The independent moving control runs a mapped 320-cell `HyperSubgrid`.
It computes the peak separately and integrates the old polynomial against
each receiving Legendre mode using three-point Gauss quadrature over the
physical overlap. Three points integrate the degree-four products exactly
in exact arithmetic. The test compares the initial state, every accepted
step and every committed move. It also checks both means on each base
footprint across remaps.

A private HDF5 checkpoint stores the accepted clock, band geometry,
schema and 320 × 6 values in increasing physical order. The console
stages at most 15,360 bytes of mode payload and maps contiguous slabs to
the new owners. The two-locality test writes at step 704, rejects a copy
with a negative final energy mean and reloads the intact file with
reversed ownership. A separate one-locality test restarts that same file.
Both compare every mode against uninterrupted serial evolution through
step 854, including subsequent regridding.

### Moving case on MrCharlie

All three CTests passed twice on base `0c7e0cf` with this private target.
The 31 sorted diagnostic rows agreed exactly. The one- and two-locality
runs each checked 274,880 leaf states through t = 0.2. Each state has
six coefficients. Both runs made four mesh changes, refined 32 parent
footprints and coarsened 32. The natural two-owner partition migrated
64 leaves without changing their level. The veto and retry of the first
move contributed to traffic but counted as one committed change.

| Check | Maximum absolute error or count |
| --- | ---: |
| Serial owner bit mismatches | 0 |
| Full-cell cone violations | 0 |
| Independent moving grid | 2.665e-15 |
| Base-cell mean change across remaps | 1.388e-17 |
| Reflection parity | 2.442e-15 |
| Energy | 1.074e-14 |
| Signed flux | 3.157e-17 |
| Pressure law | 1.665e-16 |
| Restart bit mismatches per 48,320 leaf states | 0 |

The two owners together sent 5,952 bytes in five nonempty remap buffers,
including the veto. Each joined five remap exchanges and 33 maximum
reductions for peak selection and acceptance. Across both owners, the
3,416 transport stages sent 218,624 trace bytes in 6,832 buffers. Per
owner, 2,816 traces crossed a coarse–fine cut. These logical counts
exclude HPX framing, file I/O and test diagnostics. The pilot covers a
periodic 1D slab with one dyadic refinement level. Public DG dispatch,
subcycling and other closures remain outside its scope.

## Reproduce

Use an HPX installation with the MPI parcelport enabled and TCP disabled.
Set `HPX_DIR` and supply a two-locality HPX launcher with one worker per
process. Each process must have its assigned CPU mask.

```sh
cmake -S benchmark/amr_radiation_moments -B "$build" \
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_FLAGS_RELEASE="-O2 -DNDEBUG -march=native" \
  -DHPX_DIR="$HPX_DIR" \
  -DOCTOII_AMR_LAUNCHER="$launcher"
cmake --build "$build" --target check_amr_moment_owners
ctest --test-dir "$build" -V --no-tests=error -R '^Moments[.]'
```
