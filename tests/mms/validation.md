# Periodic MMS convergence on MrCharlie

The [full matrix](matrix.csv) records the 47 distinct combinations of Euler
or magnetic fluid or no gas, Newtonian gravity, GR, M1 and the aprox13
network, excluding the empty case. Some combinations are simultaneous
independent equations. The [interaction table](README.md#selecting-physics)
specifies which terms exchange energy, momentum or matter.

The six individual runs preceded the nine coupled regressions, then the
exhaustive matrix. Widths 8, 16 and 32 yielded **320 passing L2 rates**
across 160 blocks. The acceptance threshold was 1.5 on both doublings for
each block. The smallest rate was 1.596 for potential in `mhd+gravity+gr`.
That combination includes an artificial extra Newtonian body force.

The single, coupled, unknown-module and HPX-only checks all passed
with and without nuclear support. Without a network, all 23 applicable
selections passed all 128 rate checks. Two additional runs reproduced
the aprox13 matrix byte for byte. The first included the GR, chemistry
and multigrid updates in `a8b66c5`. The second also included the Euler
and nuclear changes through `98d4963`.

## Further refinement

The [five finer studies](refined.csv) use widths 16, 32 and 64. Each study
has its own reference grid (512 samples here, 256 in the matrix). The
last two columns below report the width-64 relative error and the rate
from 32 to 64.

| Selection | Measured block | Relative L2 | Order |
| --- | --- | ---: | ---: |
| hydro | gas | 3.334e−5 | 2.487 |
| gravity | potential | 8.036e−4 | 2.002 |
| gravity | acceleration | 8.033e−4 | 2.001 |
| hydro+gravity | gas | 3.909e−5 | 2.383 |
| hydro+gravity | potential | 4.089e−4 | 1.892 |
| hydro+gravity | acceleration | 1.223e−3 | 2.037 |
| hydro+gr+nuclear | Valencia fluid | 7.289e−6 | 2.147 |
| hydro+gr+nuclear | spacetime | 7.755e−5 | 2.021 |
| hydro+gr+nuclear | mass fractions | 5.207e−8 | 2.078 |
| mhd+gravity+gr | magnetic fluid | 2.218e−5 | 2.598 |
| mhd+gravity+gr | spacetime | 7.766e−5 | 2.021 |
| mhd+gravity+gr | potential | 6.171e−4 | 1.814 |
| mhd+gravity+gr | acceleration | 9.896e−4 | 2.108 |

For the 26 block errors at widths 16 and 32 shared between the two studies,
doubling the Fourier reference resolution changed the relative L2 norms by
at most 1.62 × 10⁻⁹ of their original values.

The last potential rate improved from 1.596 to 1.609 to 1.814. Further
refinement would be needed to establish its asymptotic order. Rates above
two on these small meshes also do not establish higher formal order.
These results measure the second-order verification harness with production
kernels, including the three-dimensional periodic multigrid solve. They
do not measure full 3D DG evolution, distributed scaling or standalone
accuracy of the reaction integrator.

## Reproduction

Run the [build instructions](README.md#build-and-run) using source
`978ad4b`, hpxfft `f562349` and its nested FFTW `a7b679c5`. The CPU
run used GCC 13.3, Release with C and C++ release flags `-O1 -DNDEBUG`,
one HPX 2.0 locality, one HPX worker, allocator caching disabled,
`ASTROTIGER_JAMES=ON` and `ASTROTIGER_NUCLEAR_NETWORK=aprox13`.
The results were obtained on December 26–27, 2026 (CST).

```sh
export APEX_DISABLE=1
driver=build-mms/tests/mms/mms_physics
"$driver" --hpx:use-process-mask --physics=matrix --check >matrix.csv
for mode in hydro gravity hydro+gravity hydro+gr+nuclear mhd+gravity+gr
do
  "$driver" --hpx:use-process-mask --physics="$mode" --min-width=16 --max-width=64 --check
done | awk 'NR == 1 || $1 !~ /^physics,/' >refined.csv
```
