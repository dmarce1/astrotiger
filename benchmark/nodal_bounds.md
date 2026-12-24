# Local density bounds for cubic nodal DG

**The cubic rule recovered fourth order on both smooth-wave phases at $\Delta t/h=1/4$, with no modal sensor and no fitted threshold.** On the 64² tilted Sod tube at full-step CFL 1.2 it reduced density and pressure errors by 4.37% and 5.50% relative to the sensor. The final minimum nodal pressure fell from 0.09700 to 0.09506. The capped curvature rule had a smaller pressure undershoot.

[All nodal measurements](results/nodal_bounds_mrcharlie.csv) and [interior samples](results/nodal_bounds_gauss_mrcharlie.csv) were obtained on MrCharlie CPU 5. Sagan built the executables. All 28 nodal tests passed. The comparison covers numerical accuracy. Timings were excluded.

## Smooth periodic contact

Density $L^1$ error after one period at $\Delta t/h=1/4$. The sensor and all three relaxed rules passed every correction unchanged, so they produced identical errors at the reported precision.

| Elements | Strict bounds | Sensor, relaxed, curvature and cubic |
|---:|---:|---:|
| 16 | 1.793e-3 | 2.291e-6 |
| 32 | 4.303e-4 | 1.423e-7 |
| 64 | 9.571e-5 | 8.877e-9 |
| 128 | 2.181e-5 | 5.546e-10 |
| 256 | 5.315e-6 | 3.466e-11 |
| Observed order | 2.100 | 4.003 |

Order is $\log_2(E_{16}/E_{256})/4$. Shifting the initial phase by 0.137 gave orders 2.142 and 4.003 respectively. With the larger $\Delta t/h=3/8$ no method maintained fourth order at either phase. The cubic rule gave orders 1.017 and 1.019. The sensor had larger errors at 256 elements than at 16. This experiment separates the effect of the step from the effect of the phase. It does not locate the stability limit.

## Tilted Sod

Absolute nodal $L^1$ errors and pressure at $t=0.06$. The first full step used CFL $3/7$, followed by CFL 1.2. Every run took 14 steps.

| Density rule | Density error | Pressure error | Final min p | Min stage p | Limited faces | Element rescales |
|---|---:|---:|---:|---:|---:|---:|
| Sensor | 0.0060651 | 0.0046370 | 0.09700 | 0.01945 | 4.39% | 128 |
| Strict | 0.0058510 | 0.0043842 | 0.09621 | 0.02161 | 38.83% | 0 |
| Relaxed | 0.0058994 | 0.0045560 | 0.09714 | 0.03695 | 8.33% | 0 |
| Curvature | 0.0058101 | 0.0044228 | 0.09769 | 0.02720 | 32.21% | 0 |
| Cubic | 0.0057998 | 0.0043822 | 0.09506 | 0.03980 | 36.60% | 128 |

All runs retained positive nodal density, raw pressure and tracer. The largest absolute change in any conserved integral was $2.3\times10^{-16}$ or less for Sod. Limited faces count internal face updates with any reduction, including element rescales. The final exact minimum pressure is 0.1. At the second schedule, $3/7$ followed by $6/7$, the cubic rule gave 0.0053879 and 0.0041758 versus 0.0055904 and 0.0042764 with the sensor, all in 19 steps.

I also sampled the reconstructed conserved variables at $12\times12$ Gauss points per element after every accepted step at CFL 1.2. The cubic rule lowered interior density and pressure errors from 0.0059025 and 0.0046780 to 0.0055753 and 0.0043180. The final sampled minimum pressure decreased from 0.09120 to 0.08873. All sampled densities, pressures and tracers remained positive. Finite sampling cannot establish positivity everywhere in the polynomial.

The interior check used [the existing sampler](nodal_ader_samples.cpp) with its solver type instantiated for each policy in a temporary build. To reproduce one row, set the solver alias to the desired policy and run the sampler with arguments **rk10 0.2 0.07142857142857142**. Those two CFL arguments and the Gauss CSV use forward Euler units, one sixth of the full-step CFL.

## What changes in the corrector

The [sensor-based FCT solver](nodal_fct.md) limits the internal difference between the DG and LLF fluxes. Its default density sensor uses the highest Legendre coefficients to decide which nodes get local bounds. The options below enforce a bound at every node without evaluating modal coefficients. All variants share boundary fluxes, the frozen subcell FV predictor, conservative face corrections and the element positivity check for density, raw thermal pressure and the entropy tracer.

At each forward Euler update let $L_i$ and $H_i$ be the minimum and maximum FV-predicted densities among node $i$ and its immediate axial neighbors, including the opposite trace at an element boundary. With strict bounds, an FV maximum has zero room for an upward correction. Repeating this step flattens advected peaks even when the solution is smooth.

Let $h$ be the element width divided by the domain length, and $r=h^{3/2}$.

* **Strict** uses $[L_i,H_i]$ everywhere.
* **Relaxed** uses $[(1-r)L_i,(1+r)H_i]$ everywhere.
* **Curvature** uses $[L_i-\min(A_i,rL_i), H_i+\min(A_i,rH_i)]$. Both $A_i$ and $B_i$ sum contributions from the axial lines through node $i$.
* **Cubic** uses $[L_i-B_i,H_i+B_i]$ with the minimum absolute curvature of the cubic in each direction. It is independent of $r$.

For four Lobatto densities $(a,b,c,d)$ at the **input** of the stage, let $t=(x_1-x_0)/(x_2-x_0)$. The two interior nodes have signed residuals relative to a line through their immediate neighbors,

$$
e_L=(1-t)(a-b)+t(c-b),\qquad
e_R=(1-t)(d-c)+t(b-c).
$$

For the cubic rule, the line contribution to $B_i$ is

$$
|\operatorname{minmod}(2e_L-e_R,\,2e_R-e_L)|.
$$

The coefficients follow from cubic interpolation. Normalize the line coordinate to $s\in[0,1]$ and write $q(s)$ for its density polynomial. With $K=(s_1-s_0)(s_2-s_1)/2$, the interpolation residuals are exactly $Kq''(1/3)$ and $Kq''(2/3)$ since the two triples have centroids at those points. The second derivative is linear. Extrapolating to the endpoints and taking the magnitude of the minmod gives $K\min_{0\le s\le 1}|q''(s)|$. An inflection gives zero extra room. Consistent curvature permits the correction to restore a smooth peak or trough. The rule always enforces a finite density range. It can still need the separate positivity check.

For the capped curvature rule, each line contributes to $A_i$ an amount $|\operatorname{minmod}(e_L,e_R)|$. This is the smaller magnitude when the signs agree and zero otherwise. Linear data and a single piecewise constant jump give zero. At a smooth quadratic extremum both residuals agree and scale as $h^2$. Computing these differences needs only the four existing densities. No new halo or grid-sized arrays are needed.

[Guermond, Popov and Tomas (2019), §7.6](https://people.tamu.edu/~guermond/PUBLICATIONS/guermond_popov_tomas_CMAME_2019.pdf#page=31) describe relaxing bounds with second differences and a mesh-dependent cap. Their exponent 3/2 is heuristic. We normalize by element width here and use the two nonuniform cubic Lobatto triples. [Chaplin and Colella (2017)](https://msp.org/camcos/2017/12-1/camcos-v12-n1-p01-p.pdf#page=14) use a parabolic reconstruction at detected smooth extrema. Our formulas have no troubled-cell switch.

For the two mesh-dependent rules, the cap shrinks with refinement yet decays more slowly than the $O(h^2)$ variation around a smooth nondegenerate extremum at positive density. Curvature limits the actual relaxation further. This scaling motivates the experiment. It does not establish fourth-order accuracy for arbitrary solutions. Relaxing the range permits overshoots of the strict FV bounds. A valid low-order predictor is still required.

## Reproduce the comparison

Use the standalone [comparison driver](nodal_bounds.cpp) and [nodal tests](../tests/test_nodal_hydro.cpp). Build on Sagan and run the resulting executables on MrCharlie. No HPX runtime is involved in either executable. With the project configured, the CMake targets are `nodal_bounds` and `nodal_tests`. The direct build used GCC 13 and these flags.

```sh
g++-13 -std=c++23 -O3 -DNDEBUG -march=skylake-avx512 -mprefer-vector-width=512 -Iinclude -static -s benchmark/nodal_bounds.cpp -o nodal_bounds
g++-13 -std=c++23 -O3 -DNDEBUG -march=skylake-avx512 -mprefer-vector-width=512 -Iinclude -static -s -ffp-contract=off tests/test_nodal_hydro.cpp -lgtest_main -lgtest -pthread -o nodal_tests
```

```sh
taskset -c 5 ./nodal_tests
taskset -c 5 ./nodal_bounds > nodal_bounds_mrcharlie.csv
```

To use the threshold-free cubic rule in the SIMD solver, select it at compile time.

```cpp
nodal::SimdHydro<2, 4, nodal::DensityBounds::cubic> grid(
    64, RiemannSolver::hllc, nodal::Integrator::ssprk104);
```

The same third template argument selects the policy in `nodal::Hydro` with `nodal::Method::fct`. Existing calls default to `DensityBounds::sensor`. Each curvature-based rule requires four nodes per direction.

Both problems use Q3 Lobatto DG, SIMD across elements, HLLC on element boundaries, LLF on internal subcell faces and SSPRK(10,4). Errors use nodal Lobatto quadrature and absolute differences against the analytic solution. The CSV reports full-step CFL caps. The solver receives one sixth of these values.

* The smooth periodic contact has $\rho=1+0.2\sin(2\pi(x-x_0-t))$, $v=p=1$. It travels one period to $t=1$. The driver crosses $x_0=0$ and $0.137$ with $\Delta t/h=1/4$ and $3/8$, shortening the last step as needed. The CSV uses **shifted** for the phase offset and **large** for the larger step. The imposed step, checked at runtime, determines each wave's actual CFL below 1.2.
* The 45° periodic Sod tube uses 64 × 64 elements with [area-fraction initialization](nodal_sod.hpp). The full-step CFL is $3/7$ on the first step, then 1.2 or $6/7$ through $t=0.06$.
