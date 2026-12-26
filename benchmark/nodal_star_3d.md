# A Cartesian polytrope with a free surface

**MrCharlie · Three-dimensional Euler–Poisson · Cubic nodal DG · Polytropic index 3/2**

**Both fluxes held the discrete star for the first two dynamical times on all three grids. LLF had less late drift on the longest run.** On 8³ elements the largest density change through 100 dynamical times was 1.09 × 10⁻¹¹ with internal LLF and 6.48 × 10⁻⁹ with internal HLLC. Neither solver put mass onto an initially empty node in the equilibrium runs. I would keep LLF as the default for a stationary star. The moving-surface tests exposed positivity problems with both fluxes.

**Follow-up.** The [conservative energy repair](nodal_positive_gravity.md) addresses the moving-surface failures below. Use `original unprojected original` after the CFL number to reproduce this earlier comparison.

## How well the star held

The star starts at rest. I solved the discrete hydrostatic relation ρ = [max(0, 1 + Φ<sub>center</sub> − Φ)]<sup>3/2</sup> by iterating with the same isolated gravity solver used during evolution. This enforces the appropriate inequality on empty nodes too. No stored profile or fixed stellar mask enters the update.

These are maxima over all full steps to the stated end time. Density and pressure changes are absolute, with central values 1 and 0.4 initially. Mach numbers use the local sound speed at nodes with density at least 10⁻⁶. That diagnostic threshold is also used to track the outermost resolved radius. Density, total mass and total energy include every node. The threshold has no effect on the calculation.

| Grid | Flux | Dyn. times | Max Δρ | Max Δp | Max Mach | Rel. energy drift |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 100 | 1.09 × 10⁻¹¹ | 5.56 × 10⁻¹² | 6.69 × 10⁻¹⁰ | 4.00 × 10⁻¹⁴ |
| 8³ | HLLC | 100 | 6.48 × 10⁻⁹ | 3.30 × 10⁻⁹ | 1.33 × 10⁻⁶ | 7.46 × 10⁻¹⁵ |
| 12³ | LLF | 10 | 2.90 × 10⁻¹⁴ | 9.38 × 10⁻¹⁵ | 3.74 × 10⁻¹² | 4.54 × 10⁻¹⁵ |
| 12³ | HLLC | 10 | 3.44 × 10⁻¹⁴ | 5.77 × 10⁻¹⁵ | 7.35 × 10⁻¹² | 5.02 × 10⁻¹⁵ |
| 16³ | LLF | 2 | 1.08 × 10⁻¹⁴ | 2.78 × 10⁻¹⁵ | 1.84 × 10⁻¹² | 1.12 × 10⁻¹⁵ |
| 16³ | HLLC | 2 | 1.54 × 10⁻¹⁴ | 3.00 × 10⁻¹⁵ | 1.94 × 10⁻¹² | 2.51 × 10⁻¹⁵ |

**Compare grids at the same time.** At two dynamical times the largest density change across all six runs was 1.54 × 10⁻¹⁴. The finer grids ran for shorter times, so their small final changes cannot establish their behavior through 100 dynamical times. The two 8³ results were still nearly identical at ten dynamical times, about 2.5 × 10⁻¹⁴. By 50 they had reached 1.14 × 10⁻¹² for LLF and 4.01 × 10⁻¹² for HLLC. HLLC’s error continued growing more rapidly.

In the two long runs, maximum center-of-mass displacements were 2.44 × 10⁻¹¹ and 1.47 × 10⁻⁸ respectively. Fractional changes in the root mean square radius stayed below 1.12 × 10⁻¹⁰. The outermost resolved radius and occupied node count stayed unchanged. Across the six runs the absolute fractional mass drift stayed below 1.12 × 10⁻¹⁴. There were no retries or element-wide positivity rescales. The face limiter did act. For example, it reduced 1,170,540 face corrections in the long LLF run and 1,111,814 in the matching HLLC run.

On 8³ elements, 32 occupied elements per stage used the DG correction and 152 used the surface FV treatment. On 16³ those counts were 480 and 728. The star spans about 6, 9 and 12 elements across its diameter on the three grids. These are coarse stellar models.

## How close is that equilibrium to Lane–Emden?

Holding a discrete equilibrium is only one test. At fixed central density the discrete star has more mass than the continuum model. The excess was 3.93%, 1.78% and 1.02% on 8³, 12³ and 16³ respectively. These are initial discretization differences. The corresponding discrete masses were 35.447, 34.714 and 34.452, compared with 34.106 for the continuum solution.

I also initialized the gas directly from an independently integrated Lane–Emden profile and let the discrete field act on it without first matching the grid. The following peaks cover the first dynamical time on each grid. Radius change is a fraction of the initial root mean square radius. Mass on new nodes is a fraction of initial mass occupying points that began in vacuum.

| Grid | Flux | Max Δρ | Max Mach | Rel. RMS radius | Mass on new nodes |
| :--- | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 0.0822 | 0.672 | 0.0231 | 1.98 × 10⁻⁵ |
| 8³ | HLLC | 0.0838 | 0.867 | 0.0229 | 1.18 × 10⁻⁵ |
| 12³ | LLF | 0.0404 | 0.857 | 0.0115 | 9.09 × 10⁻⁷ |
| 12³ | HLLC | 0.0405 | 0.949 | 0.0115 | 6.20 × 10⁻⁷ |
| 16³ | LLF | 0.0233 | 0.62 | 0.00666 | 3.65 × 10⁻⁷ |
| 16³ | HLLC | 0.0233 | 0.889 | 0.00666 | 2.42 × 10⁻⁷ |

Refining the grid reduced the readjustment substantially. Both fluxes gave about 2.33% peak density change relative to central density at 16³ through one dynamical time. The difference between the two initializations was much larger than the difference between the two fluxes.

## Can the surface actually move?

I gave the discrete star an outward radial velocity of 0.06 r/R and added the corresponding kinetic energy. The star expanded and gas reached previously empty nodes. Edge shift is the largest absolute change of the outermost resolved radius in code units. The table includes the last available output time for each case.

| Grid | Flux | Time | Rel. RMS radius | Mass on new nodes | Edge shift | Rel. mass drift |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | LLF | 1 | 0.0328 | 1.00 × 10⁻⁴ | 0.121 | 6.67 × 10⁻¹⁷ |
| 8³ | HLLC | 1 | 0.0323 | 6.93 × 10⁻⁵ | 0.121 | 9.88 × 10⁻¹⁷ |
| 12³ | LLF | 1 | 0.039 | 0.00124 | 0.185 | 2.62 × 10⁻¹⁷ |
| 12³ | HLLC | 1 | 0.0386 | 0.00107 | 0.185 | 1.09 × 10⁻¹⁶ |
| 16³ | LLF | 0.892 | 0.0404 | 0.0011 | 0.194 | 4.64 × 10⁻¹⁷ |
| 16³ | HLLC | 1 | 0.0405 | 0.00129 | 0.237 | 3.42 × 10⁻¹⁷ |

**One radial expansion failed.** The 16³ LLF run rejected its next step at 0.946 dynamical times in the gravity work update. Its last printed checkpoint was at 0.892. The matching HLLC run reached one dynamical time. At 12³, LLF and HLLC needed three and five step subdivisions respectively.

**Uniform translation was harder.** With velocity 0.08 along x, the 8³ star should have moved 0.3327 in one dynamical time. It moved 0.3073 with LLF and 0.3054 with HLLC, short by 7.6% and 8.2%. At 12³ both fluxes rejected their first step during RK mixing. Local diagnostic reruns reproduced the moving-star failures. After the last subdivision the 12³ cases had negative raw thermal energy at density about 4.3 × 10⁻¹⁵. The 16³ LLF expansion had the same issue at about 5.6 × 10⁻²⁸. The next issue to resolve is how gravitational work and RK mixing distribute energy into newly occupied, very dilute gas.

**Controls.** Turning off the hydrostatic correction while keeping self-gravity led to a rejected third step for both fluxes on 8³ and 12³. Pure hydrostatically reconstructed FV held the discrete profile to within 2.30 × 10⁻¹⁴ in density through five dynamical times on 8³ and three on 12³. Reducing the nominal CFL to 0.24 also kept both DG runs near roundoff over their shorter tests. Of 34 runs, 27 completed, four unbalanced controls stopped and three moving-star cases stopped.

## The experiment

I evolved a self-gravitating polytrope with index 3/2 throughout the Cartesian cube [−5,5]³. The star has central density 1, central enthalpy 1, γ = 5/3 and p = 0.4 ρ<sup>5/3</sup>. The units set 4πG = 1. No radial averaging, octant symmetry, confining wall, atmosphere or density reset enters the evolution. The exterior starts at exact vacuum. The six sides of the computational box face vacuum and allow outflow.

Each cubic element has 4 × 4 × 4 Gauss–Lobatto nodes. Every forward Euler stage recomputes the field after limiting the mass flux. SSPRK(10,4) takes ten such updates of length Δt/6, with the two combinations performed using gravitational energy as well as gas energy. Rejected steps subdivide up to eight times. The nominal full-step CFL parameter 0.48 determines the initial step count per dynamical time, rounded up to an integer. The dynamical time is √(R³/GM) using the continuum radius 3.653754 and each run’s initial quadrature mass. Each flux pair uses identical initial states and requested steps. The driver uses raw thermal pressure throughout.

**Interior.** An element qualifies for the DG correction when its minimum density exceeds 2% of its maximum. This is a relative switch on one element. It never modifies the gas state. The live potential and the highest-potential node set a local isentropic profile U∗, reduced by a single positivity factor. LLF uses the jump of U − U∗ with physical signal speeds. HLLC takes the difference between two full Riemann fluxes, one on U and one on U∗. The equilibrium pressure is removed from the high-order flux. The residual density multiplies the acceleration. The driver uses AstroTiger’s existing troubled-line sensor, signed density budgets and common element positivity factor. At element boundaries both variants use HLLC with its existing HLLE safeguard for failed star states.

**Surface.** Elements containing vacuum or a very steep density drop use finite volumes. The classification is recalculated at every stage. For each internal face set Φ<sub>f</sub> to the larger of the two potentials. On each gas side lift the gas to that potential with z = max(0, 1 − (Φ<sub>f</sub> − Φ)/h). Density scales by z<sup>3/2</sup>, pressure by z<sup>5/2</sup>, and velocity is unchanged. The Riemann flux is shared. Each nodal momentum residual subtracts its own lifted pressure. Potential energy transport uses Φ<sub>f</sub> times the same mass flux. LLF uses its zero-state limit. HLLC uses an exact one-sided expansion fan if only one reconstructed side is gas. Two empty sides have zero flux. A clipped lift can delay motion across a steep potential rise, so translation and expansion are useful tests of the free boundary.

**Isolated gravity.** The uniform gravity mesh has 3M + 1 points per axis for M elements. Trilinear deposition of the nodal masses and transpose interpolation of the potential give a weighted symmetric operator. A zero-padded FFT convolution uses the isolated Newtonian kernel with its central value averaged over a mesh cube. The force uses centered differences before interpolation. Gravity work follows the limited mass flux. The forward Euler energy correction is −Δρ ΔΦ/2, with the corresponding quadratic correction when mixing stages. No momentum projection is used. The local hydrostatic pressure corrections need not conserve total momentum exactly.

Local checks on all three grids gave potential and acceleration differences below 1.6 × 10⁻¹⁵ against direct sums of the same mesh kernel. Co-located DG endpoints agreed exactly. The relative reciprocity defect stayed below 1.1 × 10⁻¹⁶. A single balanced Euler update changed any conserved field by at most 2.23 × 10⁻¹⁶. Both fluxes passed short address, leak and undefined-behavior sanitizer checks on the 8³ mesh. The results here concern a standalone scalar driver using the project’s nodal operators and limiter. They do not establish stability at a general moving vacuum front or accuracy on AMR grids.

## Reproduction and references

I built the benchmark on Sagan against AstroTiger `nodal_subcell_hllc` at `49c6846` with GCC 13.4 and FFTW. The evolution comparisons ran on MrCharlie, an Intel Xeon Gold 5118. The matching executable SHA-256 hashes were verified before running. Each case used one core, with several independent cases executing concurrently. The experiment targets equilibrium and motion. The simultaneous runs do not give isolated timing measurements.

```sh
g++-13 -std=c++23 -O3 -DNDEBUG -march=x86-64-v3 -ffp-contract=off \
    -Iinclude benchmark/nodal_star_3d.cpp -lfftw3 -o star3d
./star3d LLF 8 discrete wb 100 0.48 original unprojected original
./star3d HLLC 8 discrete wb 100 0.48 original unprojected original
```

[Grosheintz-Laval and Käppeli](https://arxiv.org/abs/1807.04074) reconstruct local hydrostatic profiles. [Chen and Ribot](https://www.lestudium-ias.com/system/files/guoxianchen_lestudiumjournal_2019.pdf) extend hydrostatic reconstruction to vacuum fronts. [Clawpack’s Euler chapter](https://www.clawpack.org/riemann_book/html/Euler.html) describes simple waves and vacuum. [FLUPS, §2](https://arxiv.org/pdf/2006.09300#page=5) explains the domain-doubling convolution. [Zhang, Xing and Endeve](https://arxiv.org/abs/2205.04448) treat hydrostatic balance and energy for spherical Euler–Poisson DG. I found no previous controlled comparison of these two internal fluxes with this limiter and a Cartesian stellar surface.

[Matched runs and failure records](results/nodal_star_3d_mrcharlie.csv)
