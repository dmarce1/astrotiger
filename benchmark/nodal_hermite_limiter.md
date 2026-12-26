# Does the mixed Hermite projection dissipate more rotational energy?

**We found no measurable extra dissipation in the recovered rotating star.** The [replay with the original gravity library](results/nodal_hermite_limiter_archive.csv) reproduces the increase from 1,585 to 2,180 limited faces. Of the net increase of 595, 492 (82.7%) fall in the bin up through one unit of floating-point spacing (ULP). The other 103 (17.3%) fall between one and 6.31 ULPs. The kinetic energy change from bypassing the limiter is below $5\times10^{-18}$ of the initial kinetic energy in both cases. Its sign changes across builds.

## One recovered step

We evolved a uniformly rotating polytrope on MrCharlie with $16^3$ cubic LGL elements, degree-three independent reciprocal Hermite gravity, HLLC and $t=0.01t_{dyn}$. The solver is SSPRK(10,4) with CFL 0.24, neighbor heat exchange, angular momentum projection and directed transport. Each projection builds its own initial star and independently recovered reference. Within a projection the limited and bypassed runs start from identical floating-point data.

Both builds use the same MrCharlie driver objects. The archived pair links the CPU gravity library used in the [original comparison](nodal_hermite_mixed.md). The [native pair](results/nodal_hermite_limiter.csv) links a fresh library compiled from the same historical gravity sources on MrCharlie. Replacing only the library changes the count increase from 595 to 282. This isolates sensitivity to the gravity build without identifying a specific compiler instruction.

| Quantity | Archived previous | Archived mixed | Native previous | Native mixed |
|---|---:|---:|---:|---:|
| Maximum initial density mismatch vs recovered model | 1.25e−14 | 1.10e−14 | 1.64e−14 | 1.20e−14 |
| Sensor-active lines | 26,800 | 26,800 | 26,800 | 26,800 |
| Limited faces out of 794,880 | 1,585 | 2,180 | 1,743 | 2,025 |
| Zero density factor | 1,194 | 1,093 | 1,159 | 1,262 |
| Partial density factor | 391 | 1,087 | 584 | 763 |
| Same rounded density at both endpoints in isolation | 1,201 | 1,446 | 1,181 | 1,257 |
| Withheld density at most 1 ULP | 1,434 | 1,926 | 1,514 | 1,690 |
| Over 1 through 8 ULPs | 151 | 254 | 229 | 335 |
| Over 8 ULPs | 0 | 0 | 0 | 0 |
| Maximum ULPs | 3.27 | 6.30 | 3.66 | 6.12 |
| Gross rejected mass / initial mass | 1.287e−20 | 1.983e−20 | 1.603e−20 | 1.544e−20 |
| Peak density drift, limiter on | 9.16e−16 | 6.66e−16 | 1.11e−15 | 8.08e−16 |
| Peak density drift, bypass | 9.12e−16 | 6.66e−16 | 1.11e−15 | 7.98e−16 |
| Largest final pointwise density difference | 7.77e−16 | 5.55e−16 | 5.55e−16 | 5.55e−16 |
| Final density difference, normalized L1 | 5.69e−17 | 6.03e−17 | 6.11e−17 | 6.00e−17 |
| Final momentum difference, normalized L1 | 2.00e−16 | 2.00e−16 | 2.04e−16 | 2.07e−16 |
| Signed kinetic loss / initial kinetic energy | −4.43e−18 | −4.22e−19 | 1.28e−19 | 3.20e−18 |
| Integrated absolute kinetic change / initial kinetic energy | 2.06e−16 | 2.09e−16 | 2.14e−16 | 2.11e−16 |
| Signed thermal gain / initial kinetic energy | 1.91e−17 | −2.60e−17 | −7.81e−17 | 6.14e−17 |

The original increase consists of **696 more partial reductions and 101 fewer complete rejections**. Matching stage, element and face gives 498 shared hits, 1,087 exclusive to the previous projection and 1,682 exclusive to the mixed one. Of the 1,682 newly triggered faces, 1,484 withheld at most one ULP, and 1,100 gave the same rounded densities on both endpoints in isolation. The 492 and 103 above are differences between bins. The two projections do not have a nested set of events.

The density allowance vanishes at a predicted local extremum in the constrained direction. A small change in the residual from subtracting nearly equal live and fitted fluxes can toggle the decision. The sensor counts agree while the face pattern changes. Some tiny increments do affect stored numbers and can seed later changes. Gross withheld mass rises 54% in the archived pair and falls 3.7% in the native pair, always below $2\times10^{-20}$ of the initial mass. The energy differences do not show a consistent heating signal. One recovered step cannot establish a long-term rate.

## Controls

The supplied equilibrium (`spinwb`) gave zero limited faces and exactly zero density drift with both projections on both meshes. Both solver paths used identical initial data and the same physical rotation. The recovered equilibrium (`auto`) uses integral constraints and has a finite mismatch before evolution. Supplying the exact reference removes this seed, including the contribution of finite recovery tolerance. This control alone cannot distinguish finite iteration error from floating-point cancellation.

On $8^3$ the compact projections coincide. Both independent builds gave identical results for each control, including face identities and recorded factors. The equilibrium runs took five steps to $t=0.1t_{dyn}$. The sensitivity check used the driver's `tiny` radial velocity perturbation of amplitude $10^{-9}$ about the supplied model and one step to $t=0.01t_{dyn}$.

| Case | Limited | At most 1 ULP | Over 64 ULPs | Largest ULP count | Gross rejected mass fraction | Largest final density difference |
|---|---:|---:|---:|---:|---:|---:|
| HLLC recovered | 1,471 | 1,470 | 0 | 1.11 | 5.49e−19 | 4.44e−15 |
| LLF recovered | 1,584 | 1,571 | 0 | 1.28 | 7.43e−19 | 2.22e−15 |
| HLLC perturbed | 432 | 0 | 432 | 9,756 | 5.56e−15 | 1.72e−11 |

The perturbed star produces fewer hits yet much larger corrections even over a shorter interval. The largest density difference is the maximum pointwise difference between the limited and bypassed solutions. In the perturbed run the limiter lowered kinetic energy in the rotating frame by $1.01\times10^{-22}$ of the initial bulk kinetic energy, about $7.7\times10^{-6}$ of the final rotating-frame kinetic energy. This comparison is a sensitivity check for a resolved perturbation.

## What the audit measures

The [subcell limiting review](https://arxiv.org/abs/2202.00576) describes combining low and high order fluxes under local bounds. [Käppeli](https://link.springer.com/article/10.1007/s41115-022-00014-6) reviews balancing a stellar equilibrium to machine precision. Neither supplies a universal cutoff for labeling a limited face as roundoff. Following [Higham's discussion of cancellation](https://epubs.siam.org/doi/abs/10.1137/1.9780898718027.ch1), the comparison uses the size of the update relative to the state and a separate dynamical control.

* Each interior element has 144 internal faces per Euler stage. The trace records a face once when its density factor $\theta<1$, keyed by stage, element and face. The `exclusive` columns select events absent from the other projection. A zero density allowance can set $\theta=0$ even when the request is tiny.
* Write $A_\rho$ for the live high-minus-low mass flux minus its reference counterpart. At each endpoint $j$ the withheld density increment has magnitude $b_j=\Delta t_{FE}(1-\theta)|A_\rho|/\Delta x_j$. The trace divides each $b_j$ by the spacing from that endpoint’s predictor density to the next larger binary64 value and records the larger ratio. The CSV reports cumulative counts through 0.5, 1, 8 and 64 such spacings (ULPs). The `same` count means that adding this face alone to its two predictors gives the same rounded densities with either factor. The actual solver adds all incident corrections together and scales every gas component.
* The gross rejected mass fraction sums $0.6\,w_j b_j/M_0$ using one endpoint's volume weight $w_j$ per face. Each forward Euler call uses $\Delta t/6$. The final SSPRK(10,4) weights for the first five increments are $0.4(0.9)+0.6(0.4)=0.6$ and for the last five they are $0.6$. This measures withheld transfer through the faces. There is no corresponding loss of mass from the domain.
* For a separate measurement of the actual effect, the benchmark replays all stages from the same start and reference with $\theta=1$. Gravity, the sensor, positivity checks, transport and conservation corrections remain enabled. The audit rejects any trial with a retry, fallback, thermal shortfall, positivity rescale or count mismatch. The paired difference includes subsequent changes to the nonlinear trajectory. It measures the incremental effect of density limiting, including floating-point effects. It cannot measure all dissipation of the base scheme.
* The density and momentum columns are final volume-weighted $L^1$ differences divided by initial mass and integrated momentum magnitude, respectively. The energy columns use initial kinetic energy as the denominator. Positive kinetic loss means the limited run has less kinetic energy. Positive thermal gain means it has more internal energy. The absolute kinetic change integrates the unsigned local differences. Relative motion uses velocities in the frame rotating with the initial star.
* To resolve small differences, the driver evaluates $K_f-K_l=\tfrac12[(v_f+v_l)\cdot(p_f-p_l)-(v_f\cdot v_l)(\rho_f-\rho_l)]$ at each node in extended precision, with $f$ denoting the bypass and $l$ the limited solution. It sums these local differences before normalization. The thermal gain is the kinetic loss minus the change in total gas energy from $l$ to $f$.

## Validation scope

The native comparison used GCC 13.3 on MrCharlie with eight double lanes on physical cores 10 and 11 and their SMT siblings. The scalar and SIMD traces matched by stage, element, edge, factor, withheld density in ULPs, isolated endpoint test and rejected mass, including all printed digits. The final metrics agreed across both kernels. The archive replay on cores 12 and 13 uses the same kernels with the earlier gravity library. The 28 native and 8 archived rows each represent limited and bypassed evolutions. The archived pair reproduced the original four recovered runs' limited counts, stages, interior counts, density drift, mass and energy balance to the recorded precision. None required a fallback, retry, shortfall or positivity rescale. Maximum relative mass and energy balance residuals including the bypass were $1.01\times10^{-16}$ and $1.13\times10^{-15}$ or less.

A separate build on integrated revision `d3e6db4` plus the limiter diagnostics reproduced the $8^3$ perturbed control. The ordinary SIMD executable and the opt-in audit agreed on stages, interior elements, active lines, limited faces, peak density drift, mass balance and energy balance to the ordinary output precision. The matched projection data use the historical solver revision described below. These are correctness runs on a shared host. They provide no timing comparison.

## Reproduction

Use the [original comparison](nodal_hermite_mixed.md) gravity sources at `c35acbe` and a single CPU gravity library for both methods. The mixed rows are in `3ddccc6`. The instrumented driver and three limiter headers come from this checkout. Specify the stellar controls explicitly so the intervening change to defaults has no effect. Run the following in Bash from the repository root with GCC, FFTW and Python 3 on a reserved MrCharlie CPU. Set `cpu` to that CPU and `out` to a new scratch directory.

```bash
set -eu
mkdir -p "$out"/{old,new}
git archive c35acbe include src/{gravity.cpp,gravity_boundary.hpp,gravity_james.cpp,gravity_multipole.cpp} |
    tar -C "$out/old" -xf -
cp include/nodal_{stellar,hydro,simd_gravity}.hpp "$out/old/include/"
cp -r "$out/old/include" "$out/new/"
for header in nodal_gravity.hpp nodal_reciprocal.hpp; do
    git show "3ddccc6:include/$header" > "$out/new/include/$header"
done
flags=(-O3 -DNDEBUG -std=gnu++23 -march=native -ffp-contract=off -DASTROTIGER_JAMES
       -DASTROTIGER_NODAL_MULTIGRID -DASTROTIGER_NODAL_TIMING -DASTROTIGER_NODAL_SIMD_GRAVITY)
for src in gravity gravity_james gravity_multipole; do
    taskset -c "$cpu" g++ "${flags[@]}" -I"$out/old/include" -c "$out/old/src/$src.cpp" -o "$out/$src.o"
done
export ASTROTIGER_SURFACE=simd ASTROTIGER_GRAVITY_SMOOTHER=simd ASTROTIGER_GRAVITY_HERMITE=jet3
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for dir in "$out/old" "$out/new"; do
    taskset -c "$cpu" g++ "${flags[@]}" -DASTROTIGER_STELLAR_LIMITER_AUDIT -I"$dir/include" \
        -c benchmark/nodal_star_3d.cpp -o "$dir/audit.o"
    taskset -c "$cpu" g++ "$dir/audit.o" "$out"/gravity*.o -lfftw3 -o "$dir/audit"
    while read -r flux n initial mode duration; do
        stem="$dir/${n}_${flux}_${initial}"
        ASTROTIGER_LIMITER_TRACE="$stem.faces" taskset -c "$cpu" "$dir/audit" \
            "$flux" "$n" "$initial" "$mode" "$duration" 0.24 neighbor angular directed > "$stem.csv"
    done <<'CASES'
HLLC 16 spin auto 0.01
HLLC 8 spin auto 0.1
LLF 8 spin auto 0.1
HLLC 8 tiny spinwb 0.01
CASES
done
taskset -c "$cpu" python3 benchmark/nodal_hermite_limiter.py "$out/old" "$out/new" "$out/results.csv"
```

The audit switch requires both the compile definition and the trace path. Each automatic recovery also exercises the supplied equilibrium. The SIMD binary runs a separate scalar evolution from the same initial data. The analysis script checks the two kernels' face records and final metrics, verifies the counts against the solver statistics and compares both projections on the compact grid where the mixed rows are inactive.

For the archived pair, preserve the same two driver object files and relink them with the archived `libgravity.a` (SHA-256 `55ffcf94a3b16b788725c623eb2328c4f7d119b1eba4c246bd3899415e3f6dc2`). With `archive` set to the directory containing that library, run the following after defining the same flags and environments.

```bash
for method in old new; do
    dir="$out/$method"
    replay="$out/archive/$method"
    mkdir -p "$replay"
    taskset -c "$cpu" g++ "$dir/audit.o" "$archive/libgravity.a" -lfftw3 -o "$replay/audit"
    ASTROTIGER_LIMITER_TRACE="$replay/16_HLLC_spin.faces" taskset -c "$cpu" "$replay/audit" \
        HLLC 16 spin auto 0.01 0.24 neighbor angular directed > "$replay/16_HLLC_spin.csv"
done
taskset -c "$cpu" python3 benchmark/nodal_hermite_limiter.py --full-only \
    "$out/archive/old" "$out/archive/new" "$out/replay.csv"
```

The original archive was built with the CMake Release gravity target on Sagan (GCC 15.2, native CPU flags). It is a separate build artifact. The native comparison can be reproduced from source alone. Exact hit counts are sensitive to floating-point code generation and should be compared within a build.
