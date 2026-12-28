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
centre-to-centre optical depth. No volume modes or neighbor addresses
are sent. The geometry and placement must agree across participants.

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

## MrCharlie validation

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

This checkpoint covers a static synchronized slab. Regridding, migration,
restart, other closures, subcycling and public problem selection remain
outside this pilot.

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
