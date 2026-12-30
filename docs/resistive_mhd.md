# Resistive MHD

Set `--hydro.magneticDiffusivity` to a finite nonnegative constant in
code length squared per code time. Zero is the default and selects ideal MHD.
For a plasma with scalar electrical conductivity $\sigma$, the magnetic
diffusivity is $\eta=1/(\mu_0\sigma)$ in SI before unit conversion.
The solver uses magnetic permeability one.

For a 2D uniform run and a 3D run with subcycling, use

```sh
./build/octoII --run.problem=alfven_wave --grid.cellsPerAxis=16 \
    --hydro.magneticDiffusivity=0.005 --output.enabled=false
./build/octoII --run.problem=alfven_wave_3d --grid.cellsPerAxis=8 \
    --amr.levels=1 --amr.subcycle=true --hydro.magneticDiffusivity=0.005 \
    --run.finalTime=0.01 --output.enabled=false
```

Positive diffusivity uses the single-locality CPU path for periodic 2D and
3D Newtonian MHD with modal DG, constrained transport (CT), and explicit RK.
It accepts HLLD or HLL. Uniform and refined meshes use the patch solver.
CUDA builds use the host for these updates. Fixed-boundary and finite-volume
solvers, GLM, ADER, WENO, and distributed MHD reject this option. Existing
benchmark restrictions on problem, gas, mesh, and stepping still apply.
For a problem with length $L$, the patch solver works in $x/L,t/L$ and uses
$\eta/L$. Checkpoints store this scaled diffusivity. Resume with the same
value on the command line. Legacy ideal checkpoints require zero.

## Discretization

The ideal induction flux in direction $i$ gains
$R_{ij}=\eta(\partial_j B_i-\partial_i B_j)$ for component $j$.
The total energy flux gains $\sum_j B_j R_{ij}$, the resistive Poynting flux.
The magnetic energy loss heats the gas through the conserved total energy.
Adding a separate Joule source to total energy would count the heating twice.
The implementation differentiates the curl of the CT potential. In 2D it
also differentiates the out-of-plane field in the fluid basis.

At a face with adjacent spacings $h_L,h_R$, the scheme averages both
polynomial flux traces on each mortar and adds
$\eta N^2(B_{j,L}-B_{j,R})/\min(h_L,h_R)$ for each tangential component.
Here $N$ is the DG order. The mean magnetic trace multiplies the same
numerical induction flux for energy. Shared CT edges and the RK flux
registers therefore see resistive contributions at the fine-step times.
For finest spacing $h$ and dimension $D$, the explicit step adds a
conservative rate $4 D N^4 \eta/h^2$ to the ideal inverse timestep.
Large diffusivities or deep AMR hierarchies can make this expensive.

## Checks

The Alfvén benchmarks retain the ideal travelling wave as the initial
condition. The diagnostic `wave_l1` uses cell averages of the exact damped
solution for that initial condition. In the complex transverse basis the
amplitudes satisfy $\dot b=ikv-\eta k^2b$, $\dot v=ikb$,
$v(0)=-b(0)$, with $k=2\pi\sqrt D$. Both damped modes contribute.
Other benchmark references retain their original ideal-MHD definitions.

The `Ohmic.*` cases in `mhd_tests` exercise decay and pressure rise in a
force-free helix, energy redistribution from a nonuniform field, the
zero-diffusivity limit, and restart compatibility. The damped-wave cases
measure convergence and check magnetic divergence and normal jumps at the
RK stages and intermediate and closing fine steps.

[Masson et al.](https://arxiv.org/abs/1206.2476) treated Ohmic diffusion
on AMR and used diffusion and Alfvén tests.
[Marinacci et al.](https://arxiv.org/abs/1710.10265) discuss energy fluxes
and CT with a magnetic vector potential.
[Interior penalty DG for the resistive induction equation](https://doi.org/10.1016/j.amc.2017.07.018)
motivates the jump penalty. The mortar and CT assembly and timestep factor
above are specific to this solver.
