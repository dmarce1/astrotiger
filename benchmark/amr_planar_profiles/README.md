# Planar advection on distributed AMR

This optional CPU test runs the periodic Euler solver with the air model
(γ = 7/5), third-order DG, and both synchronized and subcycled RK stepping.
It uses a 16² base mesh with 2² octree tiles, one refinement level at ratio 2
and a fixed regrid interval of four cycles.

| Problem | Side length | Background velocity | Stop time | Refinement threshold |
| --- | ---: | --- | ---: | ---: |
| `advected_square` | 1 | (142.3, −31.4) | 1/142.3 | 0.08 |
| `advected_square_slow` | 1 | (1, −1) | 1 | 0.08 |
| `isentropic_vortex` | 10 | (1, 1) | 10 | 0.04 |

Each run spans one crossing in x. The fast square is displaced by
−31.4/142.3 in y at the end. Its [published test](https://arxiv.org/pdf/1409.7395#page=14)
continues to t = 10. The slow drift is OctoII's variant. The initial
square edges are cell faces because the width is divisible by four.
The [strength-five vortex](https://arxiv.org/pdf/1712.08317#page=17)
uses physical coordinates X = 10q and solver time τ = t/10.

## Reproduction

Configure a dedicated CPU build with testing enabled. Set
`CMAKE_PROJECT_octoII_INCLUDE` to the absolute path of
`benchmark/amr_planar_profiles/pilot.cmake`. Set `OCTOII_AMR_LAUNCHER`
and `OCTOII_AMR_THREE_LAUNCHER` to the site's two- and three-locality HPX
launch commands to enable repartition checks.

```sh
cmake --build "$build" --target check_amr_planar_profiles
ctest --test-dir "$build" -j1 -V -R '^AmrPlanar\.'
```

The two-locality test writes a checkpoint at cycle five. The one- and
three-locality tests read it, rejecting a mismatched problem first. Without
a launcher the one-locality test writes and reads its own file. Each test
compares all five fields and all their modes bitwise with an uninterrupted
serial mesh at initialization, after accepted steps and mesh changes, and
after restart. A forced coarsening and refinement follow the error checks.

## Reading the output

- `PROFILE` compares cell averages with [the FV references](../literature_hydro.md).
  Squares use exact periodic overlap. The vortex uses four-point Gauss–Legendre
  integration on each axis. Errors are volume means of absolute differences.
  Velocity adds the two component errors. Pressure is recovered from each
  averaged state. `maxField` scales each absolute field error by the larger
  of one and the magnitude of the corresponding reference field.
- `PASS` reports the maximum scaled drift in physical mass, momentum and
  energy. Each absolute change is divided by the larger of one and the
  magnitude of that initial integral. Density and pressure minima cover
  accepted cell means and Gauss–Lobatto nodes including remaps. Residual
  pressure uses total energy minus kinetic energy even when dual energy is
  active. `tauSamples` counts fallback in the sampled means, including repeat
  checks after restart and remapping.
- `natural` includes the initial refinement and subsequent changes triggered
  by the solver. The traffic counters cover advance calls only. They exclude
  the test's coefficient reads, remapping, checkpoint files and transport
  overhead.

## One-crossing regression on MrCharlie

The two-locality CPU run gave the following volume-averaged absolute density
errors. These are coarse-grid regression values at one resolution.

| Problem | Synchronized | Subcycled | Minimum nodal density across both | Minimum nodal pressure across both |
| --- | ---: | ---: | ---: | ---: |
| Fast square | 0.12035 | 0.12212 | 0.90737 | 2.5 |
| Slow square | 0.13718 | 0.13732 | 0.95349 | 2.5 |
| Vortex | 0.003441 | 0.003439 | 0.48658 | 0.35940 |

Both square contacts spread while the velocity and pressure stayed nearly
uniform. The fast run used dual-energy pressure recovery. The smallest nodal
pressure calculated independently from the energy residual was also 2.5
to the precision shown.
