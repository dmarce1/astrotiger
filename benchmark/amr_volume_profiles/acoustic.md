# Diagonal acoustic modes on a resident octree

For an adaptive run, `acoustic_left_3d`, `acoustic_right_3d` and
`acoustic_standing_3d` use the same physical cube as the existing
[volume profiles](../volume_hydro.md). Leave `grid.boxLength` at its input
default. The problem fixes the physical side length to √3. Select modal
order 3, RK and an ideal gas with γ = 5/3. The uniform finite-volume
problem retains its original route.

## Physical coordinates and time

[Stone et al., §8.1 and §8.6](https://arxiv.org/pdf/0804.0402#page=15)
test sound propagation at unit sound speed and show how to incline plane
waves on a multidimensional grid. Their standing mode cancels the
rightward sound speed with a background velocity of −1. OctoII's existing
diagonal geometry uses a different inclination from the paper's 3D MHD
example.

Write L = √3, q = X/L and τ = t/L. Then both terms of the source-free Euler
equation acquire the same factor 1/L. This is the usual
[reference-length scaling of the Euler equations](https://www.cfdlectures.com/materials/Governing%20Equations%20in%20CFD%20and%20Their%20Solutions.pdf#page=113)
at unit reference speed. No change to the state, Riemann solver or
refinement stencil is needed. Apply the transform to the absolute solver
clock, including the requested endpoint. Physical integrals acquire L³.

With normal **n** = (1,1,1)/√3 the dimensionless phase at t = 0 is
**n** · **X** = q₁ + q₂ + q₃. Put δ = 10⁻⁶ sin(2π **n** · **X**).
The density and pressure are 1 + δ and 0.6 + δ. The velocity is
**n** times −δ, +δ or −1 + δ, respectively. All three modes have physical
wavelength 1. Left and right propagate at speeds −1 and +1. The standing
pattern has speed zero.

Snapshots store physical coordinates and physical time. Version 10
checkpoints additionally store `acoustic_direction` (−1, +1 or 0),
`acoustic_length` and the exact `acoustic_tau`. Keeping τ avoids a second
rounding on restart. Intermediate output times are τL. For a clipped
endpoint the saved physical time is the requested time and τ = t/L.
Readers verify the clock relationship, direction, domain, subcycling,
regridding schedule and offset before restoring the fields. Automatic
regridding stores the offset even when zero and checks it against the
occupied level span. An explicit fixed schedule has no offset attribute.

## Reproduction

Use the [optional HPX test setup](README.md#reproduction). Add
`-DOCTOII_AMR_ACOUSTIC_PERIOD=ON` at configuration to include a full period.

```sh
cmake --build "$build" --target check_amr_volume_profiles
ctest --test-dir "$build" -R '^AmrVolume\.Acoustic' -V
```

The single-locality fixture writes a checkpoint on the original mixed
hierarchy after the first accepted step. The two-locality test reloads it,
repartitions and continues against the uninterrupted serial mesh. Both
compare all six fields and every modal coefficient, physical and solver
clocks and regridding decisions through t = 0.02. The tests include
hyphenated owner names, analytic extrema, incompatible restarts, corrupt
attributes and invalid offset writes with no published file.

At a 12³ base width, octree block size two and one 2:1 level, the maximum
adjacent mean density jump is about 5 × 10⁻⁷. For moving modes the relative
total energy jump is larger by about 5/3. For the standing mode the drift
changes the kinetic term and density dominates. Thresholds 7.8 × 10⁻⁷
(moving) and 4.7 × 10⁻⁷ (standing) select the strongest faces, producing
576 coarse and 9,216 fine cells. The standard threshold of 0.08 is too
large for a 10⁻⁶ wave. These test thresholds are specific to this resolution.

The full-period check uses the same first-step checkpoint, compares
against serial through the first step after repartition and then evolves
the two owners to t = 1. It tags every fourth cycle. At each quarter period
it fits density perturbations to cell-averaged sine and cosine functions,
weighted by leaf volume. Each column includes sinc(πh)³ for logical width
h and sinc(x) = sin(x)/x. The fit solves both coefficients jointly so
it also applies on a mixed mesh. For sine coefficient a and cosine
coefficient b the phase is atan2(−b,a), compared modulo 2π to 2πct with
c = −1, +1 or 0. The phase at t = 1 alone cannot distinguish the three cases.

## Mixed-mesh restart results on MrCharlie

The focused test used one HPX thread per locality, strict floating point
and a synchronized regrid interval of four. Both one and two localities
matched the uninterrupted serial coefficients exactly through t = 0.02.
Each two-locality case updated 4,896 remote cells on its first step.
At the fourth step the mesh refined to 13,824 cells. The maximum sampled
absolute change in any physical integral was 4.27 × 10⁻¹⁴.

| Mode | Cycles | Amplitude ratio | Phase error (rad) | Halo bytes | Peer buffers |
| --- | ---: | ---: | ---: | ---: | ---: |
| Left | 5 | 0.99998306 | −1.9681 × 10⁻⁵ | 52,313,232 | 80 |
| Right | 5 | 0.99998306 | +1.9681 × 10⁻⁵ | 52,313,232 | 80 |
| Standing | 7 | 0.99997406 | +2.2550 × 10⁻⁵ | 74,813,168 | 112 |

These are logical hydro halo counters on two localities, including the
pre-restart step. They exclude regrid and checkpoint transfers, diagnostic
field reads and protocol overhead. Both counters were zero on one locality.
