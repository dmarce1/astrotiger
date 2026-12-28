# Spherical rotor on a periodic 3D mesh

The adaptive `mhd_rotor_3d` driver uses the same [spherical profile](volume_mhd.md)
as the uniform finite-volume run. The density and angular velocity taper with
the full spherical radius between 0.1 and 0.115. Only the x and y components
of velocity are nonzero. The constant x field of 5/√(4π) is the background
flux. Its periodic vector potential is zero. This uses OctoII's existing
discrete curl and face transport. For background on vector potential
initialization, see [WOMBAT](https://arxiv.org/pdf/1701.07452#page=17).

Use an ideal gas with γ = 1.4, modal order 3, HLL, CT and synchronized RK.
The base width below is eight with one level of factor-two refinement.

```sh
./build/octoII --run.problem=mhd_rotor_3d --run.finalTime=0.15 \
  --grid.cellsPerAxis=8 --grid.order=3 --hydro.gamma=1.4 \
  --hydro.integrator=rk --hydro.reconstruction=modal \
  --hydro.mhdSolver=hll --hydro.mhdCleaning=ct \
  --amr.layout=octree --amr.blockSize=2 --amr.levels=1 --amr.ratio=2 \
  --amr.threshold=0.08 --amr.regridInterval=4 --amr.subcycle=false
```

For distributed evolution add `--amr.distributed=true` and run with the
project HPX launcher. The default uniform order-one run still uses the
finite-volume driver and its original solver settings.

## Correctness checks

With `BUILD_TESTING` and `OCTOII_AMR_LAUNCHER` configured, the short test
checks five initial states and one refined step on two HPX localities.
An independent primitive state and tensor-product quadrature check
conserved cell averages. For Orszag–Tang the reference integrates the
transverse sine modes analytically. The two-locality run checks the
layout and every modal field and potential bitwise against the serial
solver after each accepted step and remap.

```sh
cmake --build build --target check_amr_mhd_volume
ctest --test-dir build -R '^AmrDistributed.MhdVolume$' --output-on-failure
./build/check_amr_mhd_volume --sustain=mhd_rotor_3d --solver=hll --hpx:threads=1
```

Repeat the last command under the two-locality HPX launcher with
`--sites=2` and one worker on each locality. The sustained test uses
the same options and refinement schedule as the example above.

On MrCharlie with GCC 13.3, `-O1 -march=native -fno-fast-math -ffp-contract=off`,
one and two localities reached 0.15 in 230 synchronized steps. The seven
layout changes (including initial refinement) left 2,304 leaf cells and
896 coarse/fine faces. The maximum absolute drift over the eight totals
was 7.11 × 10⁻¹⁵. Maximum modal divergence and normal jump were
6.44 × 10⁻¹⁵ and 3.56 × 10⁻¹⁵. Mean density and gas pressure stayed
above 0.787 and 0.326 respectively. These bounds cover the initial
refinement, each accepted step and each changed mesh.

The two-locality run recorded 527,424 remote cell evaluations, 838,368
face evaluations and 13,152 mixed-level edge visits across owners.
The solver counted 2,244,215,628 logical payload bytes in 2,760 buffers
including replies, excluding HPX overhead. The one-locality run recorded
zero transfers. The check establishes parity at this resolution and
refinement schedule. It does not establish convergence or stability for
other meshes.

## Limits of the existing DG3 update

Constrained transport controls the divergence and normal field jumps.
Pressure and density must also stay positive at volume and mortar nodes.
[Wu and Shu](https://arxiv.org/abs/1807.00246) analyze that separate
requirement for a DG scheme with a positivity limiter and a different
MHD formulation. Their guarantee does not extend to this driver.

The following MrCharlie CPU diagnostics used the same base width, block
size, refinement ratio, level count and cadence as the example above.
The rotor used γ = 1.4 and the other problems used γ = 5/3. The blasts
and rotor used threshold 0.08, Orszag–Tang used 0.30 and the sheet
tagged the two reversal planes explicitly. All profiles passed the
single-step checks. The sustained diagnostics below are excluded from
the public AMR route.

| Profile | Solver and stepping | Accepted steps | Time reached | Outcome |
|---|---|---:|---:|---|
| `mhd_rotor_3d` | HLLD synchronized | 512 | 0.1200863 | Diagnostic budget |
| `mhd_rotor_3d` | HLLD subcycled | 640 | 0.1291974 | Diagnostic budget |
| `mhd_blast_3d` | HLLD synchronized | 12 | 0.00472991 | Admissibility rejection |
| `mhd_blast_axis_3d` | HLLD synchronized | 16 | 0.0115043 | Admissibility rejection |
| `current_sheet_3d` | HLLD synchronized | 6 | 0.0177064 | Admissibility rejection |
| `orszag_tang_3d` | HLLD synchronized | 346 | 0.438383 | Admissibility rejection |
| `orszag_tang_3d` | HLLD subcycled | 313 | 0.438790 | Admissibility rejection |
| `orszag_tang_3d` | HLL synchronized | 348 | 0.461098 | Admissibility rejection |

In the synchronized HLLD rotor, the 481st CFL estimate used a fastest
node with density 1.108 × 10⁻⁵, speed 653.4 and maximum wave speed 670.9.
The same cell had mean density 2.229 and mean pressure 0.709. At fixed
finest spacing 1/16 the step fell from 1.105 × 10⁻³ initially to
8.375 × 10⁻⁶. The diagnostic budget establishes slow progress only.
A separate subcycling stress check with forced coarsening after one
short step triggered an admissibility rejection.

In synchronized HLLD Orszag–Tang, the last retry at t = 0.438383 had
step size 5.759 × 10⁻⁷. A volume node had pressure −8.56 × 10⁻⁷ while
its cell had pressure 0.177 from mean conserved fields. Replacing the
mean magnetic field by that node's field in the mean state gave
pressure 0.192. The loss of positivity was local to the DG state.

To reproduce an excluded case use the diagnostic executable with
`--sustain=<profile>` and `--solver=hlld` or `--solver=hll`. Add
`--subcycle` for the subcycled cases and `--steps=512` or `--steps=640`
for the two rotor budgets respectively. A rejection or an unfinished
interval returns a failure status. These limits apply only to the
diagnostic program. Exact failure steps can depend on floating-point
code generation.
