# Tilted Sod at matched accuracy on MrCharlie

**Nodal Q₃ at 64² ran 6.40× as fast as pressure-bounded modal P₃ at 140².** The warmed medians were 0.746 s and 4.769 s. This was the first tested modal mesh to meet both nodal L1 error targets. Both methods took 14 steps.

## Accuracy threshold

The test used the same periodic 45° Sod tube, γ = 5/3 and final time 0.06 as the [modal CFL study](modal_cfl.md). Both schemes use HLLC at element faces and SSPRK(10,4). Modal P₃ used the optional [pressure bound](modal_sod.hpp) and full-step CFL 2.6 from the start. Nodal Q₃ used SIMD a posteriori subcell flux correction with the reference schedule of 3/7 on the first step and 1.2 thereafter. Only the final step was shortened to reach the end time. Neither solver retried a step.

I required both density and pressure errors to be at most their nodal values on the same quadrature rule. The [resolution sweep](results/equal_accuracy_sweep_mrcharlie.csv) covered 14 modal widths from 64 to 160, including every multiple of four from 120 through 160. Multiples of four preserve the analytic diagonal cut used for initialization. Initial element means agreed with the exact means to 10⁻¹². Errors are quadrature-weighted absolute L1 differences from the exact solution over the unit square.

| Scheme | Mesh | Steps | Lobatto 4² ρ | Lobatto 4² p | Gauss 12² ρ | Gauss 12² p | Gauss 24² ρ | Gauss 24² p |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Nodal Q₃ | 64² | 14 | 0.006065 | 0.004637 | 0.005903 | 0.004678 | 0.005927 | 0.004708 |
| Modal P₃ | 136² | 13 | 0.006034 | 0.004776 | 0.006047 | 0.004767 | 0.006053 | 0.004777 |
| Modal P₃ | 140² | 14 | 0.005775 | 0.004536 | 0.005725 | 0.004404 | 0.005751 | 0.004431 |
| Modal P₃ | 144² | 14 | 0.005691 | 0.004487 | 0.005662 | 0.004477 | 0.005657 | 0.004477 |

At 136² the modal density error was 0.5% lower at the Lobatto points but pressure error was 3.0% higher. Both interior errors were higher. At 140² the modal Lobatto errors were 4.8% and 2.2% lower, respectively. An independent [denser quadrature run](results/equal_accuracy_gauss24_mrcharlie.csv) confirmed this crossover with density and pressure errors 3.0% and 5.9% lower. The discrete resolution increase slightly overshoots the target. The comparison uses measured runs with no interpolation.

An equal L1 target does not imply equal undershoot. At 140² the minimum final pressure on the 24 × 24 Gauss grid was 0.0750 versus 0.0904 for nodal and 0.1 for the exact solution. [Separate positivity checks](results/equal_accuracy_positivity_mrcharlie.csv) passed at all 14 modal widths with zero entropy recoveries. These covered cell averages, 5 × 5 Lobatto points and 4 × 4 Bernstein controls at initialization, each limited stage and every full update. Final diagnostic samples for both methods also required no recovery. Drift in each conserved integral stayed below 8.8 × 10⁻¹⁷.

## Performance

The [timing runs](results/equal_accuracy_timing_mrcharlie.csv) used one HPX worker pinned to CPU 5 on MrCharlie, confirmed with HPX and OS thread placement. Times in seconds cover evolution including limiting and timestep estimates. Initialization, diagnostics and output are outside the timer. Each width was paired with a fresh nodal control. The table gives medians with ranges, and the ratio of those two medians.

| Modal mesh | Measured pairs | Modal seconds | Nodal 64² seconds | Modal / nodal |
|---:|---:|---:|---:|---:|
| 136² | 4 | 4.038 (4.016–4.071) | 0.742 (0.739–0.802) | 5.44× |
| 140² | 10 | 4.769 (4.751–4.816) | 0.746 (0.733–0.759) | 6.40× |
| 144² | 4 | 4.987 (4.984–5.086) | 0.745 (0.740–0.747) | 6.70× |

The [pilot batches](results/equal_accuracy_pilot_mrcharlie.csv) showed a consistent startup effect. Across twelve processes the first nodal evolution took a median 0.911 s and the second took 0.746 s. For the reported measurements I used longer processes, alternating which method ran first and discarding the first two passes for both methods at each width. The timing CSV retains the warmups.

At 140² the modal run updates 19,600 elements per stage versus 4,096 for nodal. That is 4.79× as many elements and 196,000 versus 65,536 solution values per field, a factor of 2.99. Refinement offsets the larger modal CFL. Both solvers executed 140 stages, so the total runtime ratio also gives the per-stage ratio. The 144² comparison checks the next width divisible by all eight SIMD lanes.

## Reproduction

Sagan built the [comparison](nodal_comparison.cpp) and [probe](modal_cfl.cpp) from `6e73c71` plus the benchmark width options. The solver and DG operator tree `8b980f10` were unchanged. I used the [same GCC 13 and HPX 2.0 setup](modal_cfl.md#reproduction) as the CFL sweep, targeting Skylake AVX-512 with eight double lanes. For the denser accuracy check I changed only the Gauss diagnostic in a separate build from `gauss.add<12, Quadrature::gaussLegendre>` to `gauss.add<24, Quadrature::gaussLegendre>`.

Build both targets with a compatible toolchain, then run on MrCharlie. Omit `--modal-width` from the comparison to include all widths and the nodal control. For the paired timing runs, discard the first two passes of each invocation.

```sh
export APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
for width in 140 144 136
do
    repeats=6
    if test "$width" = 140
    then
        repeats=12
    fi
    taskset -c 5 ./nodal_comparison --case=equal_accuracy --modal-width="$width" --repeats="$repeats" \
        --hpx:threads=1 --hpx:use-process-mask --hpx:print-bind
    printf '1 2.6 2.6\n' | taskset -c 5 ./modal_cfl --modal-width="$width" \
        --hpx:threads=1 --hpx:use-process-mask
done
```
