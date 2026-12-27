# Gray angular moments on ten radiation problems

All four orders use the same spatial resolution, end time and physical light speed
within each row. These are the ten single-grid gray tests shared by M1 through M4
at `ebdbb6dac0537191fede4da92675da54f4231e3c`. The older spherical tests and
the separate 3D literature suite lack an M4 driver at this revision.

## Full-time accuracy

The **1D Gaussian** is the clearest case for M4. It reduced the radiation
energy error by a factor of 2.69 relative to M3 and 119 relative to M1.
Flux errors on the same pulse were 24.96%, 3.493%, 0.321% and 0.209%.
For **moving gas**, M2 captured essentially all the benefit of raising
angular order. In the **Marshak wave** and **3D Gaussian**, M1 was closer
to the transport solution. These are comparisons of the complete schemes.
The spatial discretization, numerical flux, time stepping and treatment of
boundaries all affect the results.

The table shows relative energy L1 errors in percent, except the absolute
radial integral for the line source. See [profiles](profiles.png) for
representative cuts and [all errors](errors.csv) for flux and material
errors, mesh changes and reference sensitivity. The last column measures
the change when refining the reference, in the same units as the row.

| Problem | Grid | End time | M1 | M2 | M3 | M4 | Reference change |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Streaming front | 128 phases | 0.2 | 3.255 | 3.255 | 3.255 | 3.255 | exact |
| Oblique wave | 64 phases | 0.2 | 5.266 | 8.606 | 8.606 | 8.606 | exact |
| Single shadow | 48 × 29 | 1.2 | 8.119 | 8.119 | 8.119 | 8.119 | 0.150 |
| Double shadow | 48 × 29 | 1.2 | 6.515 | 7.024 | 7.024 | 7.024 | 0.0313 |
| Crossing beams | 32 × 128 | 6 | 128.32 | 136.77 | 136.77 | 136.77 | exact |
| Line source (length) | 16² | 1 | 0.24790 | 0.23808 | 0.23791 | 0.23791 | 1.66 × 10⁻⁹ |
| Marshak wave | 256 | 1 | 13.601 | 21.565 | 21.656 | 21.614 | 0.00119 |
| Moving gas | 64 | 0.05 | 0.2278 | 0.08140 | 0.08140 | 0.08140 | 1.89 × 10⁻¹¹ |
| 3D Gaussian | 16³ | 0.2 | 30.573 | 52.091 | 52.091 | 52.091 | 9.22 × 10⁻¹⁰ |
| 1D Gaussian | 256 | 0.2 | 11.6765 | 0.9050 | 0.2638 | 0.09824 | 5.11 × 10⁻⁸ |

**The crossing beams remain poorly resolved.** The numerical solution
puts energy outside the narrow rays and misses their peaks. Both contributions
count in the absolute difference, so the relative L1 can exceed 100%
even when the energy budget closes. Doubling the mesh to 64 × 256 raised
the errors to 135.66% and 142.43% for M1 and M2–M4, respectively.
The reference also resolves sharper edges on a finer mesh. Neither mesh
demonstrates convergence or a reliable advantage for crossing rays.

On the finer 32² line source, M1 scored 0.14820, M2 0.12104, M3 0.12080
and M4 0.12091. Mesh refinement had a larger effect than moving beyond M2.
The 32³ Gaussian at the catalog resolution gave errors of 18.18%, 30.76%,
30.75% and 30.75%. The 16³ cube was used for repeated timings.

## Matched accuracy and runtime

[Comparison chart](comparison.png) · [Summary with ranges](summary.csv) ·
[Individual batches](samples.csv) · [Profile data](cuts.csv)

The exclusive measurements use one hardware thread on MrCharlie
(Xeon Gold 5118, CPU 19, GCC 13.3, native Release). The first nine tests use
the grids and end times above. To fit the exclusive reservation, the timed
1D Gaussian covers 22 outer steps through t = 0.01 for all four models.
The full profile takes 427 outer steps. The two intervals have different
error rankings. At t = 0.01 M3 has the smallest energy error, with a relative
L1 of 3.07 × 10⁻⁹ compared with 3.88 × 10⁻⁸ for M4. Use the matching
interval for cost comparisons. Angular inversion and realizability checks
depend on the evolving state, so extrapolating by step count is unreliable.

M1 was fastest in all ten timed rows. In seven of the ten full-duration
tests it also had the lowest energy error or tied to roundoff. For moving
gas, M2 cut the energy error by 64% relative to M1 at 7.58 times the
wall time. Neither M3 nor M4 improved appreciably on M2 there. The
16² line source is a particularly expensive use of higher moments.
M2 reduced the radial score by about 4% at over 1,600 times the cost.
The 16³ Gaussian also shows why the cost of a special beam solution
cannot be used to predict general angular inversion costs.

| Problem | Steps | M1 ms | M2 ms | M3 ms | M4 ms |
| --- | ---: | ---: | ---: | ---: | ---: |
| Streaming front | 16 | 0.141 | 0.307 | 0.583 | 0.451 |
| Oblique wave | 24 | 0.439 | 0.679 | 1.46 | 2.66 |
| Single shadow | 137 | 10.8 | 28.2 | 33.9 | 28.8 |
| Double shadow | 137 | 13.2 | 31.4 | 47.0 | 75.5 |
| Crossing beams | 452 | 110 | 253 | 390 | 630 |
| Line source | 10 | 0.146 | 241 | 264 | 534 |
| Marshak wave | 640 | 10.5 | 75.7 | 124 | 142 |
| Moving gas | 4 for M1, 6 otherwise | 0.221 | 1.68 | 2.55 | 3.77 |
| 3D Gaussian | 6 | 1.80 | 367 | 374 | 695 |
| 1D Gaussian through t = 0.01 | 22 | 2.01 | 45.5 | 73.6 | 2,880 |

These medians summarize four batches per cell of the table. The raw samples
include the number of solves per batch. Treat small differences cautiously.
For instance the single-shadow ranges overlap for M2 and M4, and the 3D
Gaussian ranges overlap for M2 and M3.

### Full 1D Gaussian cost on a shared node

One extra run per model reached t = 0.2, with 427 outer steps in each run.
This [separate sample](pulse_shared.csv) ran in order M1 through M4 on
MrCharlie CPU 22 from 22:32:42 to 22:40:22 CST on 26 December 2026.
Other cores were busy. These times give a rough cost for planning and are
excluded from the four-round medians and speed ratios.

| Model | Energy error | Flux error | One shared-node run |
| --- | ---: | ---: | ---: |
| M1 | 11.6765% | 24.964% | 0.0647 s |
| M2 | 0.9050% | 3.493% | 2.585 s |
| M3 | 0.2638% | 0.321% | 4.071 s |
| M4 | 0.09824% | 0.209% | 453.1 s |

These errors use the independent angular solution. The telegraph columns
in the shared sample record the driver's separate P1 diagnostics for
reproduction. They illustrate the risk of measuring agreement with P1
when evaluating angular accuracy. For example, M1 has the smallest
telegraph L2 energy difference and the largest transport L1 energy error.
These measurements predate the [M4 Gaussian optimization](axial_m4/README.md).
The follow-up study profiles the general angular solves, removes them from
this symmetric pulse and checks all five output moments at both end times.

## What is measured

The [harness](study.cpp) calls the application's problem functions directly. The
one-dimensional Gaussian uses DG order 3. All other cases use first order, including
the moving gas slab where M2 through M4 normally default to order 3. There is no
AMR, frequency grouping or reduced light speed. M2 through M4 use 64 polar
nodes and 128 azimuths for general angular fits. The comparisons include all
effects of the production algorithms. For example, M1 uses HLL in the streaming
and Marshak problems while M2 through M4 use Lax–Friedrichs. The moving gas CFL
is 0.8 for M1 and 0.6 for M2 through M4. All four sample the initial cosine at cell
centers at first order. The planar problems share Lax–Friedrichs, with
different treatment of the incoming and outgoing light.

Each energy error is `sum |E − Eref| / sum |Eref − B|`. B is 0.0001 in
the slab Gaussian, 1 in the cube and zero elsewhere. The flux column uses
the sum of Euclidean norms, normalized by the reference flux norm. Gas columns
are relative spatial L1 errors of the total gas energy and momentum or the
Marshak material energy. Norms use cell averages on the reported mesh, including
the full cube even though only an octant plus guards is advanced. The line source
uses a different metric because its front is singular.

### Reference solutions

- **Streaming** uses the exact translated cell averages in the solver output.
  The step and inclined sinusoid have only N distinct planes on the N³ grid.
  All four models can represent a single ray exactly. This tests the transport
  discretization and special beam paths.
- **Crossing and shadow tests** use the [planar references](planar.py), adapting
  [the existing ray integrals](../volume_radiation_reference.py) to the central
  plane. The periodic crossing apertures are integrated over each cell. For each
  absorbing cloud, trace each illuminated direction to its inlet and integrate
  the opacity along that characteristic using 128 Gauss nodes over the cloud
  plus the analytic uniform background. Compare 4² and 8² subcell quadratures.
  The planar models follow [Jiang, Stone and Davis](https://arxiv.org/pdf/1403.6126#page=10).
  The higher-order schemes explicitly check and restore two-ray alignment after
  each step, so these cases rarely discriminate among M2, M3 and M4.
- **Line source** uses the [project's projected transport solution](../literature_suite/line_reference.py)
  from [Bennett and McClarren, equations 8 and 38–41](https://arxiv.org/pdf/2205.15783#page=10).
  Assign mass to radial bins by cell-center radius. Compare the enclosed energy
  to the continuum integral at each outer bin edge. The score is
  `h sum |C(jh) − Cref(jh)|` for j from 1 through N, h = 4/N. This has units
  of length and retains leakage. The initial impulse is spread over cells
  touching the origin. Reference quadrature orders are 96 and 128.
- **Scattering Gaussians** use a [Fourier angular transport calculation](gaussian.py).
  For each wave number k, solve
  `dI/dt = −i |k| μ I + 5 (⟨I⟩ − I)` with isotropic initial data. Rotate the
  flux back along k and integrate the Fourier basis over the cell using sinc
  factors. Spatial frequencies above the mesh Nyquist frequency are included
  before sampling. The first omitted Gaussian coefficient is below 10⁻¹⁸.
  Compare 32 and 64 Gauss ordinates with 256 and 512 classical RK4 steps.
  This solves the angular transport equation for the periodic data, whereas
  the driver's telegraph diagnostics use a P1 reference. For infinite-medium
  pulse solutions see [Bennett and McClarren](https://arxiv.org/abs/2205.15783).
- **Moving gas** uses [laboratory-frame discrete ordinates](exchange.py)
  with the collision term from [Jiang, equations 2–8](https://arxiv.org/pdf/2102.02212#page=3).
  The source is `(10 B + 30 ⟨D²I⟩)/D³ − 40 D I` with Doppler factor
  `D = (1 − βμ)/sqrt(1 − β²)`. Gas receives the opposite energy and momentum
  source. There are no gas fluxes. Compare 64 and 128 periodic Fourier samples,
  16 and 32 ordinates and 128 and 256 RK4 steps. Integrate over the 64 reporting
  cells. Check total energy 0.01015 and momentum 0.01 separately.
- **Marshak wave** uses a [separate angular calculation](marshak.cpp) on the
  finite slab. The reference solves `I_t + μ I_x = 100 (e − I)` and
  `e_t = 100 (⟨I⟩ − e)`. Both initial energies and the right incident intensity
  are 10⁻¹². The left incident intensity is 4. A third-order upwind finite-volume
  discretization and three-stage SSPRK advance 1,024 and 2,048 cells with
  16 and 32 Gauss ordinates per hemisphere and Δt = Δx/2. Average down to
  256 cells. This uses the actual two incident baths and equal capacities.
  Published [transport](https://www.sciencedirect.com/science/article/abs/pii/0022407383900493)
  and [diffusion](https://www.sciencedirect.com/science/article/abs/pii/0022407396845249) Marshak
  solutions use their own boundary assumptions.

The `reference_change` column uses the same energy metric between the two
reference calculations, with the finer result as denominator. It measures
sensitivity to the stated refinement. It gives no error bound. Mesh changes in
the numerical runs also include source representation and quadrature effects.

## Timing and reproduction

[Raw samples](samples.csv) give seconds per call. Each of the four measured
rounds rotates the sequence of models by one position. A separate calibration
outside these statistics runs each model once to select the number of
calls per batch (target 25 ms, capped at 512). A steady clock surrounds the
batch of invocations of the production problem function. This includes setup,
evolution, diagnostics and the solver's built-in reference where present.
Process startup, profile output, independent transport calculations and plotting
are outside the timer. These are serial whole-problem costs. The reported
minimum and maximum describe run-to-run variation over four batches.

To reproduce, use an empty scratch directory on MrCharlie with a copy of the
pinned source under `source` and this directory under `source/benchmark`.
The measured gray_study executable had SHA-256 digest
`6b7c0dd7957f5636f068740832ebda3c242b8d21e750568857a499c89367fe7c`.
Both measured runs used that same executable. The benchmark adds no targets to
a default build. It includes [target.cmake](target.cmake) only for this study.
Set `HPX_DIR` to the HPX package directory and use the reserved CPU in place
of 19 if needed. The reference scripts use NumPy 2.2.6 and the plots use
Matplotlib 3.10.9. Run the timing command only under an exclusive reservation.

```bash
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 APEX_DISABLE=1
study="$PWD/source/benchmark/radiation_moments"
project=$(sed -nE 's/^project\(([[:alnum:]_]+).*/\1/p' source/CMakeLists.txt)
prefix=$(printf '%s' "$project" | tr '[:lower:]' '[:upper:]')
cmake -S source -B build -DHPX_DIR="$HPX_DIR" -DBUILD_TESTING=OFF \
  "-D${prefix}_BUILD_MMS"=OFF "-D${prefix}_CUDA"=OFF "-D${prefix}_JAMES"=ON \
  -DCMAKE_BUILD_TYPE=Release "-DCMAKE_PROJECT_${project}_INCLUDE"="$study/target.cmake"
cmake --build build --target gray_study -j2
g++ -std=c++23 -O3 -march=native -Isource/include "$study/marshak.cpp" -o build/marshak_ref
build/marshak_ref > marshak_ref.txt
python3 "$study/run.py" build/gray_study profiles
python3 "$study/run.py" build/gray_study extra
python3 "$study/run.py" build/gray_study pulse --pulse-time .01
python3 "$study/analyze.py" --extra --pulse-time .01
taskset -c 19 python3 "$study/run.py" build/gray_study timings --rounds 4 --pulse-time .01
python3 "$study/report.py"
```

To reproduce the full-duration feasibility sample separately, run the following
once under a shared-node reservation. The solver prints a mean in seconds,
which is the duration of one call here.

```bash
for model in 1 2 3 4
do
  taskset -c 22 build/gray_study gaussian_pulse "$model" 256 .2 1
done
```
