# Seven ideal MHD benchmarks

The nine run names below use the existing [MHD solver](mhd.md). The two wave families and two blast orientations have separate names. Run one case per output directory to keep the snapshots and the final `<name>.csv` profile together.

| Case | `--run.problem` | Default mesh | Order | End time | Reference or comparison |
| --- | --- | --- | --- | --- | --- |
| B1 | `mhd_vortex` | 32² | 3 | 20 | Translated vortex at times 5 and 20 |
| B2 | `fast_magnetosonic` | 32² | 3 | 1/(2√2) | Positive fast wave at speed 2 |
| B2 | `slow_magnetosonic` | 32² | 3 | √2 | Positive slow wave at speed 1/2 |
| B3 | `mhd_rotor` | 64² | 2 | 0.15 | Magnetic braking and symmetry |
| B4 | `field_loop` | 64² | 2 | 2 | Return of a weak loop and magnetic energy retention |
| B5 | `ryu_jones_2a` | 256 | 2 | 0.2 | Seven discontinuities with constant far states |
| B6 | `mhd_blast`, `mhd_blast_axis` | 64² | 2 | 0.2 | Compression parallel and perpendicular to the field |
| B7 | `current_sheet` | 64² | 2 | 10 | Magnetic, thermal and kinetic energy histories |

The rotor uses γ = 1.4. The other cases use γ = 5/3. Each case checks this setting to keep the specified initial data and references consistent. Magnetic units have μ₀ = 1. The two-dimensional patch driver uses periodic boundaries, including on a uniform mesh with zero refinement levels. Keep `grid.boxLength=1` and use a base width divisible by the AMR block size. Current sheets also need a multiple of four so that their interfaces fall on cell faces. The shock tube uses its fixed one-dimensional mesh.

```sh
APEX_DISABLE=1 ./build/astrotiger --hpx:threads=1 --hpx:use-process-mask \
    --run.problem=mhd_vortex --amr.levels=1 --grid.cellsPerAxis=32
APEX_DISABLE=1 ./build/astrotiger --hpx:threads=1 --hpx:use-process-mask \
    --run.problem=field_loop --hydro.mhdSolver=hll --hydro.mhdCleaning=glm
APEX_DISABLE=1 ./build/mhd_tests --gtest_filter='LiteratureMHD.*'
```

## Reading the measurements

The solver uses a unit square internally. For the vortex and loop, the published box lengths are 20 and 2. The code divides the physical time increment and vector potential by the box length. Silo coordinates stay in the unit square. CSV coordinates, cell widths and timestamps use the original physical units. A CSV row represents an active leaf. Velocity, gas pressure, magnetic pressure and sonic Mach number use its conserved averages. Each reference pressure uses the same conversion after averaging conserved fields. For a vector, the L1 diagnostic sums absolute component errors before area averaging.

Every periodic run checks all eight physical conserved integrals. The run reports the largest modal divergence and normal trace jump, including coarse–fine faces. Divergence is measured per unit computational length. Divide by the physical box length for the original units. When a mesh changes, the `regrid_before_*` and `regrid_after_*` fields give the extrema over those changes and `regrid_energy_error_max` gives the largest absolute change of the mean total energy. CT uses the compatible curl and reconstructed traces. GLM can leave finite divergence and normal jumps.

Compare HLLD and HLL with the same cleaning method, then switch between CT and GLM at fixed solver. Retain the same physical end time, base mesh and refinement policy. The vortex and waves use unlimited third order. The field loop uses second order without the shock limiter. The rotor, blasts and sheets use the limited second-order scheme. Every case retains the physical-state checks. The rotor and blasts use the ordinary density and energy indicator. The vortex, wave and loop follow prescribed moving refinement regions. The current-sheet refinement bands stay at the initial sheet positions.

## Smooth and nearly passive transport

**B1.** [Guillet et al., §5.2.2, Eqs. 59–61](https://arxiv.org/pdf/1806.02343#page=13) set both strengths to unity. At displacement $(x,y)$ from the translated center, let $f=\exp[(1-x^2-y^2)/2]/(2\pi)$. The magnetic field and velocity perturbation are $f(-y,x)$, and $p=1-|B|^2/2$. The unperturbed density and both background velocities are one. The vortex returns after crossing the periodic box. The Gaussian tails at the edges are exponentially small. An independent 8 × 8 Gauss rule computes each translated reference average at the actual leaf width.

**B2.** [Gardiner & Stone, §5.4 and Appendix A](https://arxiv.org/pdf/astro-ph/0501557#page=35) give the right eigenvectors in conserved variables. The wave normal here is $(1,1)/\sqrt2$ and the tangent is $(-1,1)/\sqrt2$. In this frame the background has $\rho=1$, $p=3/5$, zero flow and $B=(1,\sqrt2,1/2)$. A cosine of amplitude $10^{-6}$ has one period along each grid axis. Its leaf average contains two factors of $\mathrm{sinc}(\pi h)$.

The linearized perturbation in $(p,v,B)$ projects onto the selected propagating eigenvector by an ordinary dot product divided by its squared norm of two. The entropy perturbation is $\delta\rho-\delta p$ at this background. `leakage_rms_scaled` measures the RMS residual after removing the selected mode, including entropy and normal-field errors. Both this residual and `mode_l1_scaled` divide by the input amplitude. A volume-weighted sine and cosine fit gives the amplitude ratio and signed phase error in radians relative to linear propagation. `pressure_nonlinear_l1` compares the full pressure perturbation of the evolved means with its linearization. It measures the nonlinear part of pressure recovery alone. The reference neglects finite-amplitude evolution, so numerical convergence against it can reach a floor.

**B4.** [Guillet et al., §5.4.1 and Figs. 23–25](https://arxiv.org/pdf/1806.02343#page=26) advect a magnetic loop on $[-1,1]^2$ with velocity $(2,1)$ and $A_z=10^{-3}\max(0,0.3-r)$. CT projects the potential before taking its discrete curl. `passive_B_l1` compares against a translated loop using the same independent quadrature as B1. This is a weak-field approximation with quadrature uncertainty near the edge. `magnetic_energy_ratio` compares the final magnetic energy to its value at the beginning of the run or restart. The refinement region follows the loop despite the small perturbation in total energy. [Chandrashekar & Kumar, §8.8](https://arxiv.org/pdf/2007.13056#page=34) identify excess dissipation from slope limiting in this nearly linear problem and use a shock detector. Here the loop has no gas shock, so the driver disables slope limiting throughout this case.

## Nonlinear comparisons

**B3.** [Chandrashekar & Kumar, §8.7, Figs. 19–20](https://arxiv.org/pdf/2007.13056#page=29) prescribe a density-ten rotor with edge speed 2 at radius 0.1, tapering to rest and unit density by 0.115. The pressure is one and $B_x=5/\sqrt{4\pi}$. Compare the Mach number and magnetic pressure on cuts through the center. `core_Lz` and `ambient_Lz` split the cell-center estimate of angular momentum at radius 0.115. These are fixed spatial regions, so the measured transfer includes material crossing their boundary.

**B5.** [Ryu & Jones, §4, Fig. 2a](https://arxiv.org/pdf/astro-ph/9404074#page=19) and [Price & Monaghan, Fig. 4](https://laplace.physics.ubc.ca/People/ajpenner/MHD_Papers/PriceI.pdf#page=11) specify the seven-wave tube. Every magnetic component includes the factor $1/\sqrt{4\pi}$. Constant reservoirs prescribe their physical fluxes at both boundaries. The mean mass is $1.04+1.296t$. Runs stop before the rightmost shock can reach the reservoir. The [reference](../include/mhd_literature.hpp) was calculated by solving $[F]=s[U]$ simultaneously for six intermediate states and seven propagation speeds, starting from the fast, rotational, slow, contact, slow, rotational and fast pattern. [Unit tests](../tests/test_mhd_literature.cpp) check all seven jumps and the integrated flux budget. The reference integrates the plateaus over each cell, including fractional cells crossed by discontinuities.

**B6.** [Guillet et al., §5.3.6, Figs. 20–21](https://arxiv.org/pdf/1806.02343#page=22) use pressure 10 inside radius 0.1 and 0.1 outside, a uniform unit field at 45°, unit density and zero velocity. The axis variant rotates the field to the x direction. The two reported radii are the outermost cell-center distances along each cut with density above 1.05. Zero means that no sampled cell passed this threshold. Use the CSV for field profiles and compare radii under refinement. The threshold is an operational estimate of the front position.

**Pressure check for limited 2D CT.** [Chandrashekar & Kumar, §7.2](https://arxiv.org/pdf/2007.13056#page=20) discuss the conflict between local positivity limiting and preserving a shared magnetic trace. The following choice of energy slope is specific to AstroTiger. The bilinear limited potential gives an affine in-plane field. Flattening total energy while holding that field fixed can yield negative corner pressure even when the cell mean is admissible. For a troubled node the limiter uses the reference energy

$$
E_*=\bar E+\bar{\mathbf B}_{xy}\cdot(\mathbf B_{xy}-\bar{\mathbf B}_{xy}).
$$

This keeps the linear magnetic-energy term, leaving only $|\mathbf B_{xy}-\bar{\mathbf B}_{xy}|^2/2$ to subtract from the internal energy of the mean. The limiter blends the fluid slopes toward that reference while preserving the means, potential and normal field. All flux nodes, including coarse half faces, are checked again after rescaling. An inadmissible mean or failed check still rejects the step. This is a local remedy for the oblique blast and carries no general positivity guarantee.

**B7.** [Guillet et al., §5.4.2, Figs. 26–28](https://arxiv.org/pdf/1806.02343#page=27) use $B_y=\pm1/\sqrt{4\pi}$ with reversals at 1/4 and 3/4, $\beta=0.1$, $v_x=0.1\sin(2\pi y)$ and unit density. The log samples the energy partition at integer times through 10. Magnetic energy integrates the squared polynomial field, including the full CT modes. Kinetic energy uses cell averages and the thermal residual therefore includes unresolved kinetic energy. All energies are per unit area. `mean_abs_Bx` measures transverse bending. Use field snapshots for reconnection morphology since ideal MHD sets no physical reconnection rate.

The symmetry check for B3, B6 and B7 compares density under a half turn after conservative restriction to the common base grid. This diagnostic can miss fine-scale asymmetries, so compare the native profiles too.

## Local solver checks

The following direct grid runs used HLLD, CT and the published end times. The adaptive runs used one octree refinement level, block size 2 and threshold 0.08. The test applied the first refinement after projecting the initial data and retagged every eight coarse steps. These measurements are examples for comparison across meshes and stepping policies. They are sensitive to limiter and regridding choices.

| Problem | Base width | Stepping | Magnetic energy retained | Minimum pressure from means | Maximum normal jump |
| --- | ---: | --- | ---: | ---: | ---: |
| Field loop | 64 | Uniform | 0.88930 | 0.9999995 | 2.60e−18 |
| Field loop | 16 | Synchronized | 0.75452 | 0.9999998 | 1.52e−18 |
| Field loop | 16 | Subcycled | 0.75794 | 0.9999998 | 1.30e−18 |
| Oblique blast | 64 | Uniform | — | 0.08772 | 2.66e−15 |
| Oblique blast | 32 | Synchronized | — | 0.07889 | 2.39e−15 |
| Oblique blast | 32 | Subcycled | — | 0.08418 | 3.11e−15 |

For the four adaptive runs, the largest absolute change in mean total energy was $1.43\times10^{-14}$ or less. The largest final modal divergence was below $2.17\times10^{-19}$. The uniform loop retained only 0.02321 of its initial magnetic energy with the shock limiter enabled at every stage. The uniform oblique blast with the old flat-energy reference stopped near $t=0.0103$ when a corner pressure became negative despite an admissible cell mean.
