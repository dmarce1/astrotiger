# Why the 3D Alfvén magnetic convergence rate starts below three

The 2.8 fit is a **finite-resolution effect** in the reconstructed magnetic
field. On the uniform mesh the one-period magnetic L2 error approaches
$1.55 h^3$ over the measured range. The coefficient is still growing on
the original grids. It changes very little at high resolution. The same
solver, HLLD flux, CT energy projection and CFL rule were used for the
main comparison. On the refined mesh the [48³ to 64³ runs](#full-3d-amr-comparison)
give orders **2.9791 synchronized** and **2.9797 subcycled**.

## Uniform mesh

The recorded magnetic L2 errors from the full 3D cube and the
translation-reduced calculation agree within 6.0e-16 at initialization, a quarter period
and a full period for the five overlapping widths 8, 12, 16, 20 and 24.
The checks include identical accepted cycle counts. The new full 24³
cube gives 1.02648954e-4 at one period. Widths above 24 in this table
use the reduced uniform calculation only.

| Width | Magnetic L2 | Order from preceding row | L2 / h³ |
|---:|---:|---:|---:|
| 8 | 2.20328e-3 | — | 1.1281 |
| 16 | 3.11804e-4 | 2.821 | 1.2771 |
| 32 | 4.52116e-5 | 2.786 | 1.4815 |
| 64 | 5.82923e-6 | 2.955 | 1.5281 |
| 128 | 7.35237e-7 | 2.987 | 1.5419 |
| 256 | 9.21240e-8 | 2.997 | 1.5456 |

The last three widths in the complete series (128, 192, 256) give a
least-squares order of 2.9965. The [original comparison](../convergence/README.md)
used a four-width fit through 20³, giving 2.793. The data cover one
smooth periodic wave at a fixed final time.

### Which part of the solution accounts for the shortfall?

Write $C_n=n^3 E_n$ for base width $n$. The order measured over a doubling is

$$p=3-\log_2(C_{2n}/C_n).$$

On 16→32, $C$ rises from 1.2771 to 1.4815. To locate that change,
`spectrum.hpp` subtracts the analytic field at the 5³ Gauss points
and transforms the residual into orthogonal Legendre coefficients.
The squared contributions add to the measured squared error. Grouping
the coefficients by total polynomial degree gives the following norms
scaled by $n^3$.

| Width | Mean | Linear | Quadratic | Cubic | Degree ≥4 |
|---:|---:|---:|---:|---:|---:|
| 16 | 0.160 | 0.210 | 0.743 | 0.572 | 0.826 |
| 32 | 0.052 | 0.123 | 0.863 | 0.541 | 1.067 |
| 64 | 0.018 | 0.065 | 0.883 | 0.528 | 1.128 |
| 128 | 0.010 | 0.033 | 0.889 | 0.524 | 1.145 |
| 256 | 0.007 | 0.016 | 0.891 | 0.523 | 1.150 |

The degree ≥4 group accounts for **81.1% of the net increase in
$C^2$** on 16→32. Quadratics add 34.3%. The other degrees offset part
of this increase. These are signed shares of a difference between
grids. They describe the fitted slope. The fraction of error at a
single resolution is a different quantity.

Within the RT2 field, label a mode by its Legendre powers in the
component direction followed by its two tangential directions, ordered
largest first. Sum over vector components and tangential permutations.
The largest positive contributions to this same change in $C^2$ come
from (2,2,0) at 37.9%, (1,1,0) at 27.5%, and (3,1,0) at 15.6%.

Those three coefficients are fixed by the P2 moments and the normal
face traces. For each tangential pair let $b_a$ denote the magnetic
coefficient of normal degree $a$. The two normal traces have coefficients
$b_0+b_2\pm(b_1+b_3)$ because $P_a(\pm1)=(\pm1)^a$.
For (2,2,0) the even sum and (0,2,0) fix the result. For (3,1,0) the
odd sum and (1,1,0) fix it. The energy projection leaves all three
unchanged at the instant it acts. It can still influence later fluxes
through other coefficients. The test with the projection enabled
recovers third order.

### Timestep and numerical flux controls

Capping $\Delta t$ at $1/(36n)$ took 2.09 times as many uniform
steps. The magnetic error changed by −0.059% at 16, −0.013% at 32
and −0.004% at 64. The 16→32 order changed from 2.7859 to 2.7852.
Reducing the timestep does not remove the shortfall.

[Mignone & Del Zanna (2021)](https://www.sciencedirect.com/science/article/pii/S0021999120305222)
discuss how the underlying Riemann solver supplies the electric fields
used by CT. To separate that dependence from the effect of the fluid
flux, a diagnostic evaluates HLL and HLLD on the same two input traces
at each face, using one solver for mass, momentum and energy and the
other for induction. All volume fluxes and the CT assembly are unchanged.
The mixed choices are diagnostic controls only.

| Fluid flux | Induction flux | Order 16→32 | Order 32→64 | Magnetic L2 at 64 |
|---|---|---:|---:|---:|
| HLLD | HLLD | 2.786 | 2.955 | 5.8292e-6 |
| HLLD | HLL | 2.881 | 2.964 | 4.0039e-6 |
| HLL | HLLD | 2.870 | 2.921 | 5.7301e-6 |
| HLL | HLL | 2.974 | 2.960 | 4.0072e-6 |

Both choices affect the coarse-grid slope. At 64 the size of the error
tracks the induction flux closely. With HLLD fluid flux, switching
induction to HLL changes the scaled degree ≥4 norm from 1.128 to 0.706.
Switching just the fluid flux changes it to 1.093. The comparison
identifies a sensitivity to numerical fluxes. It does not isolate an
individual term within HLLD or justify changing the default solver.

## Full 3D AMR comparison

All refined runs used complete 3D meshes. One static refinement covers
the central eighth of the volume at twice the base resolution. The
period, initial data, CFL rule and quadrature match the uniform study.
The table gives one-period vector magnetic L2 errors. Each rate uses
the preceding width. The uniform columns above 24 use the translation
symmetry described below. All AMR columns use full 3D calculations.

| Base width | Uniform | Rate | AMR synchronized | Rate | AMR subcycled | Rate |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 2.20328e-3 | — | 2.09309e-3 | — | 2.10206e-3 | — |
| 12 | 6.7789e-4 | 2.907 | 6.45122e-4 | 2.903 | 6.47354e-4 | 2.905 |
| 16 | 3.11804e-4 | 2.700 | 2.95909e-4 | 2.709 | 2.96740e-4 | 2.711 |
| 20 | 1.7012e-4 | 2.715 | 1.61086e-4 | 2.725 | 1.61432e-4 | 2.728 |
| 24 | 1.02649e-4 | 2.771 | 9.70188e-5 | 2.781 | 9.71863e-5 | 2.783 |
| 32 | 4.52116e-5 | 2.850 | 4.26098e-5 | 2.860 | 4.26642e-5 | 2.862 |
| 48 | 1.37243e-5 | 2.940 | 1.29026e-5 | 2.946 | 1.29129e-5 | 2.948 |
| 64 | 5.82923e-6 | 2.976 | 5.47610e-6 | 2.979 | 5.47946e-6 | 2.980 |

Over the first six widths the fitted orders are 2.786 uniform, 2.793
synchronized and 2.795 subcycled. Across 16→32 the degree ≥4 share
of the increase in scaled squared error is 82.2% synchronized and
82.6% subcycled, close to 81.1% on the uniform mesh. Subcycling raises
the AMR norm by 0.43% at 8, 0.13% at 32, 0.080% at 48 and 0.061% at 64.
From 48 to 64 the scaled error $n^3 E_B$ grows by only 0.60% and 0.58%
respectively. The measured rates are consistent with third order on
this smooth wave and static hierarchy.

At 32 the cells sharing a coarse–fine face cover 6.89% of the volume.
They account for 6.37% and 6.53% of squared error respectively. The
interface RMS errors fall at order 2.890 for both methods on 24→32.
On 48→64 they fall at orders 2.9723 and 2.9709, reaching 5.220e-6
and 5.291e-6 at 64. Both are slightly below the corresponding global
norms on the unit cube.

All 18 overlapping AMR snapshots reproduce the published magnetic
norms and accepted cycle counts. Across the original 36 AMR snapshots the largest
absolute divergence coefficient was 2.50e-16 and the maximum normal
field mismatch was 2.34e-15 or less. The maximum P2 change on
reprojection was 1.05e-17 or less, and the minimum sampled pressure
was 0.09352. Across the original 99 primary snapshots, including
uniform controls, the maximum normal mismatch was 3.45e-15 or less.
These checks are at synchronized outputs, including the initial state.

### Full-period checks at 48³ and 64³

The refined cube $[1/4,3/4]^3$ occupies 12.5% of the domain at both
widths, giving 207,360 and 491,520 leaf cells. The [endpoint errors
and orders](extended_rates.csv) use $p=\log(E_{48}/E_{64})/\log(64/48)$
for the last interval. The table gives the final maximum absolute
Legendre coefficient of the divergence in any leaf and the largest
absolute jump of the normal field at face nodes, including coarse–fine
subfaces.

| Base | Subcycling | Coarse steps | Fine steps | Max divergence coefficient | Max normal jump |
|---:|:---|---:|---:|---:|---:|
| 48³ | Off | 957 | 957 | 1.87e-16 | 3.66e-15 |
| 48³ | On | 479 | 958 | 1.87e-16 | 3.44e-15 |
| 64³ | Off | 1275 | 1275 | 1.11e-16 | 4.55e-15 |
| 64³ | On | 638 | 1276 | 1.11e-16 | 5.00e-15 |

Across all [112 synchronized samples](extended_samples.csv) the largest
divergence coefficient was 2.22e-16 and the largest normal jump was
5.66e-15. These are roundoff-level residuals. The sample times include
initialization, every 32 coarse steps, a quarter period and one period.
The smallest sampled pressure was 0.099939, and the largest P2 coefficient
change on reprojection was 7.81e-18. A [separate substep audit](../substeps.md)
checks the live field between these synchronization times.

## Measurement and reproduction

All trajectories use the [same setup and magnetic norm](../convergence/README.md#what-the-test-measures)
as the earlier CPU comparison on `6fc9ece`. The benchmark links the
ordinary patch solver and the one-thread serial adapter. There is no
inter-locality code in the measurements. The solver advances to $T/4$
and then $T=1/\sqrt{3}$. The error is the absolute vector L2 norm of
the full curl plus background relative to the analytic wave. The
diagnostic checks the sums of squared component and Legendre errors
against the independent direct quadrature at each output. The degree ≥4
group includes all higher degrees resolved by that quadrature. It is
not a Taylor expansion of the exact solution.

### Uniform translation symmetry

The analytic diagonal wave is invariant under integer cell shifts
that conserve $s=(i+j+k)\bmod n$. [Mignone et al. (2012)](https://arxiv.org/pdf/1110.0740#page=11)
use such shifts to handle oblique MHD test problems. Here the diagnostic
represents each phase by the 3D cell $(s,0,0)$ with physical spacing
$1/n$ in every direction. Across *each* positive face the next
phase is $s+1$. A CT edge has four incident quadrants with phases
$s,s-1,s-1,s-2$ modulo $n$, including both distinct slots at $s-1$.
The flux, 3D polynomials, electric fields, projection, timestep selection
and RK update are all retained. Only the uniform mesh connectivity
and number of stored cells change.

Each representative stands for $n^2$ equal-volume cells. `split.py`
therefore multiplies the strip driver's raw L1 errors and integral
drifts by $n^2$ and the L2 errors by $n$. The separate modal diagnostic
already includes the multiplicity in the squared norm. Extrema require
no rescaling. This symmetry could suppress a transverse instability.
That is one reason for the overlapping full cubes. It cannot represent
the centered AMR layout.

### Commands

On MrCharlie, the original 3D runs used assigned CPU pairs 12/36,
14/38 and 20/44. The larger runs used the same solver and diagnostic
executable, with the two 64³ cases on CPU 14 and CPU 23. Some runs
were paused for other teams' timings.
The results are accuracy measurements and contain no timing claims.

Start in a fresh directory. Set `REPO` to the repository, `STUDY` to
`benchmark/amr_mhd_nested` and `CPUS` to the CPU IDs allocated to the
study. GCC 13.3 was used with `-std=c++23 -O3 -march=native -DNDEBUG`.
Use Python 3.10 or later with assertions enabled. The programs create
exclusive logs. The first build starts two compilers concurrently.
Bind the parent shell to the allocation first, for example with
`taskset -c "$CPUS" bash`. Then run the following in that shell.

~~~bash
set -eu
mkdir -p source prior/diagnosis
git -C "$REPO" archive 6fc9ece include src/amr_mhd.cpp | tar -C source -xf -
cp "$STUDY"/{wave.cpp,serial.cpp,norms.hpp} prior/
cp "$STUDY"/convergence/{build.sh,errors.csv} prior/
cp "$STUDY"/diagnosis/{*.sh,*.py,*.inc,*.hpp,*.gp} prior/diagnosis/
cd prior
bash build.sh ../source
cd diagnosis
bash build_modes.sh ../../source ..
python3 cases.py strip 8 12 16 20 24 32 48 64 96 128 192 256
python3 cases.py strip 16 32 64 128 --small
python3 cases.py strip 16 32 64 128 --hll
python3 cases.py cube 24
bash controls.sh ../../source ..
mkdir more
cp strip cases.py more/
(cd more && python3 cases.py strip 8 12 16 20 24 32 48 64 96 128)
python3 cases.py cube 8 12 16 20 24 32 --depth 1
python3 cases.py cube 8 12 16 20 24 32 --depth 1 --sub
python3 split.py
python3 budget.py
python3 compare.py
gnuplot plot.gp
~~~

The second strip sweep supplies individual shape checks for the first
ten widths. Only these per-shape outputs were added after the first
uniform sweep. The script verifies that both sweeps have the same
magnetic errors. The final plotting command uses gnuplot's pngcairo terminal.

### Reproduce the larger AMR runs

Run `python3 -B extended.py` in this directory to recompute the
orders from the saved samples and verify the rates table. The script
uses `fields.csv` for the 32³ reference and the uniform comparison.
In the CSV files `sub=0` denotes synchronized steps and `sub=1`
denotes two fine steps per coarse step.

To regenerate the two CSV files from simulations, follow the commands
above through `bash build_modes.sh ../../source ..`. In the resulting
`prior/diagnosis` directory, use the following commands with `STUDY`
set to the absolute path of `benchmark/amr_mhd_nested`.

~~~bash
set -eu
cp "$STUDY"/diagnosis/fields.csv .
mkdir full_amr_48_64
for n in 48 64; do
    for sub in 0 1; do
        ./cube "$n" 1 "$sub" 1 32 0 1 0.25 >"full_amr_48_64/cube-$n-1-$sub-hlld-cfl.log"
    done
done
python3 -B extended.py full_amr_48_64
python3 -B extended.py
~~~

[Field diagnostics](fields.csv) · [Adjacent-width rates](rates.csv) ·
[AMR comparison](comparison.csv) · [Flux controls](fluxes.csv) ·
[Legendre mode groups](shapes.csv)
