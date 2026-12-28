# Resident 3D Kelvin–Helmholtz and Gresho checks

The public AMR route uses the periodic unit cube, γ = 5/3 and order 3.
With no adaptive request these names retain the uniform finite-volume
driver. The [volume reference](../volume_hydro.md) defines the same
continuous initial states. The AMR code samples them at the DG projection
nodes. Its coefficients need not equal the FV driver's cell quadrature.

* [McNally et al., equations 1–5](https://arxiv.org/pdf/1111.1764#page=3)
  give the smooth shear and sinusoidal perturbation. OctoII multiplies
  the transverse velocity by cos(2πz). The point check covers both layers
  and the interface at three heights.
* [Springel, equations 121–122](https://arxiv.org/pdf/0901.4107#page=42)
  gives the azimuthal speed and balancing pressure. OctoII tilts the
  vortex through the cube. The check independently constructs the polar
  velocity and pressure, including the origin and periodic images.
* [CASTRO, §6.1.2](https://arxiv.org/pdf/1005.0114#page=15) describes
  gradient-based refinement. This check uses OctoII's existing maximum
  relative face jump in density or total energy. No new tagger is needed.

## Reproduction

Set `CMAKE_PROJECT_octoII_INCLUDE` to the absolute path of
`benchmark/amr_volume_profiles/pilot.cmake` when configuring a CPU build
with testing enabled. For the second test set `OCTOII_AMR_LAUNCHER` to
the site's usual two-locality HPX launcher. Use a dedicated build directory
so that each run owns its checkpoint prefix.

```sh
cmake --build "$build" --target check_amr_volume_profiles
ctest --test-dir "$build" -R '^AmrVolume\.' -V
```

The first test writes checkpoints at t = 10⁻⁵. The second uses the same
files on two localities. For the longer check, repeat the printed
`AmrVolume.Two` command in its working directory with `--end=0.1`.
The requested locality count is checked at runtime. The checkpoint files
are reused only for the same 12³ base, 2³ blocks, one 2:1 level, synchronized
RK and fixed refinement settings. The serial comparison advances
continuously across the restart.

The executable checks the canonical serial spellings against hyphenated
owner spellings, including `sod-3d` and `blast-3d`, and rejects an unknown
3D Euler initializer. It compares all six fields and every mode bitwise
after initialization, regridding, a rejected read onto a live destination,
successful restart and each accepted cycle with its tag pass. It also
checks finite fields, positive cell-mean density, entropy tracer and
pressure computed from total energy, all three momenta, mass and energy
integrals, accepted owner work and nonzero first-step momentum change on
the last owner. After the fixed-threshold evolution it forces coarsening
and then restores the physical threshold to exercise both remap directions.

## MrCharlie CPU results

The focused checks used strict floating point (`-O1 -fno-fast-math
-ffp-contract=off`) and one HPX thread per locality on base `9337c2b`
with the three production files in this change. Both tests passed through
t = 0.005, taking five cycles for the shear and eight for the vortex.
One locality reported zero remote updates, halo bytes and buffers.
These are the initial tagging controls, measured on the projected means.

| Profile | Threshold | Max density jump | Max energy jump | Leaves in cells |
| --- | ---: | ---: | ---: | ---: |
| Kelvin–Helmholtz | 0.20 | 0.3831163 | 0.0268815 | 5,760 |
| Gresho | 0.06 | 0 | 0.0928845 | 3,744 |

Both meshes remained mixed at t = 0.1. Tagging ran every cycle. Only the
initial split and the two deliberate final remaps changed the layout.
The two-locality results below include the pre-restart step. Traffic is
the solver's logical hydro halo payload and peer buffers. It excludes
checkpoint I/O, control messages and diagnostic reads by this test.

| Profile | Cycles | Cell updates | Remote updates | Halo bytes | Buffers | Min ρ | Min p | Max absolute integral drift |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Kelvin–Helmholtz | 78 | 449,280 | 224,640 | 432,564,912 | 1,248 | 1.000184 | 2.49024 | 3.33e−14 |
| Gresho | 137 | 512,928 | 256,464 | 669,234,040 | 2,192 | 0.993551 | 5.01697 | 1.95e−14 |

These comparisons exercise the RK owner implementation on coarse test
meshes. They do not establish a convergence rate or resolved instability
growth. Public dispatch and option rejection use the separate catalog and
combined-driver checks.
