# Gas acceleration across FFT owner boundaries

A cell average can fit in binary64 even if individual accelerations do
not. The regression uses a periodic cube of side one with six gas cells
and eight Poisson samples per axis. The gas density repeats
$(4.75,\,0.25,\,1.75)$ twice along $x$ and is constant in the other
directions. Projection gives $(4.75,1.75,0.75,1.75)$ twice. The centered
derivative kills the Nyquist component, leaving the grid force
$(0,-K,0,K)$ twice, with $K=4G/\pi$. At $G=1.6\times10^{308}$, $K$
overflows. The expected gas-cell accelerations are
$K(-1/4,-1/2,3/4)$ repeated twice and remain finite.

[Hauser, §3.1](https://ethw.org/w/images/0/03/1996_Hauser_FloatingPointExceptions.pdf#page=6)
discusses intermediate range and wider formats.
[Schwarz and Mikkelsen, §2](https://arxiv.org/abs/1905.10574) use scaled
updates to avoid intermediate overflow in distributed solvers. Here the
CPU gas gather uses the existing Poisson range flag and wide derivative.
It keeps the wider force through the ordered volume sum and narrows once,
after the last contributing slab. This requires a wider exponent range
in `long double` than in `double`. Potential and work stay in binary64. There
is no new array of grid forces. The ordinary path uses the same order of
double operations. The device gather is unchanged.

## Correctness and traffic

The [local regression](../../tests/test_amr_gravity.cpp) checks all 216
cells against the analytic result. The [HPX regression](../../tests/amr_gas_range.hpp)
also checks that the force gather raises neither invalid nor overflow,
and that the constant work field survives forwarding. Both exercise
$G=1$ and the extreme case.

With three HPX localities the physical FFT slabs have 3, 3 and 2 planes.
The two cuts at 3 and 6 split two gas planes of 36 cells each. On
MrCharlie each wide component occupies three double words on the wire
(two significand parts and an exponent). Only a partial sum forwarded
to the next slab needs this representation. Counts below are aggregate
continuation payloads, excluding transport headers and the unchanged
density exchange and final replies.

| Gas gather | Ordinary | Wide | Packets either way |
|---|---:|---:|---:|
| Acceleration and potential | 2,304 B | 5,760 B | 2 |
| With work | 2,880 B | 6,336 B | 2 |

One locality has no continuation traffic. Final replies always use four
or five doubles per cell.

Before the fix the local solve reported an infeasible angular impulse.
The one- and three-owner gas checks also failed. On the combined
P3M, FFT and SCF inputs, both repeats of the 37 local AMR gravity
tests passed. The full distributed gravity test passed twice each with
one and three HPX localities. It also compares the local view with
the coordinate accessor on periodic FFT, P3M and multigrid fields.
The four-plane multigrid case leaves an empty owner on three localities.
The tests use a normalized acceleration tolerance of $10^{-13}$ for
the analytic field. The GPU path was unchanged and was not measured.

## Paired measurement

The [probe](gather.cpp) samples a fixed nonuniform field from a 32³
Poisson mesh onto 24³ gas cells on one CPU. Setup, 24 symmetric
multigrid cycles and the initial gather for each mode are untimed.
The [runner](pairs.py) first verifies all 995,328 output bytes from
the two modes, then discards one warm-up pair. Each of twelve measured
pairs launches both programs in alternating order. Each measurement
averages 16 gathers, with and without the extra work term measured
separately. Peak resident size covers the whole child process, including
library loading. No HPX messages are sent by this single-owner gather.

### MrCharlie results

The reference uses the unmodified slab header from `34b385fb`.
On MrCharlie, one Xeon 5118 hardware thread ran each pair with its
sibling idle. Other cores ran unrelated jobs. The field uses a unit
periodic box, $G=1$ and $\rho=1+0.1\sin[2\pi(i+3j+z)/32]$ at integer
mesh indices. The work array is a copy of the source. The measured
binaries used GCC 13.3 with C++23, `-O2 -DNDEBUG -march=native`,
`-fno-fast-math -ffp-contract=off`. See [all 12 pairs](samples.csv).

| Gather | Reference µs | Revised µs | Paired time ratio | Revised first / last |
|---|---:|---:|---:|---:|
| Snapshot | 3,597.8 | 3,099.1 | 0.8670 | 0.8714 / 0.8601 |
| With work | 3,784.3 | 3,234.8 | 0.8489 | 0.8472 / 0.8492 |

Times are separate medians per gather. Ratios are medians of
revised/reference within each pair. Each mode was faster in all twelve
pairs. Median peak RSS was 16,896 KiB for both binaries. GNU `size`
reported a text increase of 7,072 bytes, with data and BSS unchanged.
The combined field SHA-256 for both programs was
`eee85a07b680b84b3d76b6197a1001f27b80d2cf5ff28c5fcb65cd4877302282`.
No hardware instruction counters were collected.

Two earlier implementations were discarded. They used the same paired
protocol and separate reference builds. Giving the ordinary force its
own temporary array cost 12.76% for snapshots and 11.76% with work.
Restoring in-place sums left costs of 1.72% and 2.41% respectively.
The selected implementation also reads the potential directly from the
existing contiguous slab, using the same local index as the work field
plus the low ghost plane. It leaves acceleration evaluation, summation
order and messages unchanged. As in [the particle gather](../../include/amr_slab_particles.hpp),
a nonempty slab has one ghost plane on each side. Empty owners do
not index it. [PETSc's structured grids](https://petsc.org/main/manualpages/DMDA/DMDAVecGetArrayRead/)
also support read-only access to local storage including halos.

These timings apply to the gather on the historical inputs, before
integration with the new FFT, P3M and SCF changes. The integrated checks
repeat correctness and byte comparisons only. A preliminary four-cycle
setup did not meet the solve tolerance and supplied no measurements.

## Reproduction

Use a Linux Release build with the distributed gravity dependencies and
the HPX FFTW submodule configured. From the project root, set `prior`
to `34b385fb` for the measured header, `tmp` to an empty scratch path
under `/var/tmp` on Sagan and `cpu` to one reserved CPU. Keep the sibling idle. Both programs use
the same support libraries. Only the reference target has the original
slab header first on its include path. Confirm the two header selections
in the compiler dependency files.

```bash
d=benchmark/amr_gas_gather
export TMPDIR=/var/tmp
mkdir -p "$tmp/ref"
git show "$prior:include/amr_slab_gas.hpp" > "$tmp/ref/amr_slab_gas.hpp"
cmake -S . -B "$tmp/build" -DCMAKE_BUILD_TYPE=Release \
    -DOCTOII_DISTRIBUTED_GRAVITY=ON -DOCTOII_JAMES=ON -DOCTOII_CUDA=OFF \
    -DOCTOII_HELMHOLTZ=OFF -DBUILD_TESTING=ON \
    -DCMAKE_CXX_FLAGS_RELEASE="-O2 -DNDEBUG -fno-fast-math -ffp-contract=off" \
    -DCMAKE_PROJECT_octoII_INCLUDE="$PWD/$d/targets.cmake" \
    -DGATHER_REFERENCE="$tmp/ref"
cmake --build "$tmp/build" --target gas_reference gas_candidate
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset -c "$cpu" \
    python3 -B "$d/pairs.py" "$tmp/samples.csv" --build "$tmp/build"
python3 -B "$d/pairs.py" "$d/samples.csv"
```

Use the regular AMR gravity test target with the filter `AmrGravity.*`
and run `gravity_distributed_tests` with `--sites=1` and `--sites=3`
on one and three HPX localities respectively. The paired measurement
does not time the exceptional-range branch or a distributed solve.
