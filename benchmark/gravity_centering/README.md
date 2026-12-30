# Signed periodic gravity at the limits of binary64

The 8³ unit box in [the regression](../../tests/signed_gravity_check.hpp)
uses density `0x1.8p1023` except for one point of opposite sign, with
$G=2^{-1000}$. Subtracting the physical mean overflows at the outlier
before the usual source normalization can help. Both serial solvers
and both single-owner HPX solvers rejected this finite case on MrCharlie.
The control uses densities ±0.75 and $G=2^{24}$, preserving $G\rho$.

[Anderson's safe scaling as implemented in LAPACK](https://www.netlib.org/lapack/explore-html/d8/d76/group__lassq_gae8f40b0a34771b4f2d9c863de3af7be5.html)
separates scale from magnitude in a norm. [Schwarz and Mikkelsen](https://arxiv.org/abs/1905.10574)
carry scale factors through a parallel triangular solve to keep intermediate
results representable. Neither implements this two-pass centering rule.

At the top of the binary64 range the spacing is $2^{971}$. Under
round-to-nearest a shift smaller than $2^{969}$ cannot overflow subtraction
from any finite sample. We check each globally agreed shift before using
it. If either is large, we divide by eight once in the existing RHS
workspace. This leaves room for the two differences and the subsequent
normalization. Restoration includes that factor in extended precision.
A finite sample mean rounded outside the representable interval is clamped
before conversion. This relies on the existing extended exponent range
of `long double` on the test host. Ordinary data keeps the original
summation order and has no additional field traversal, allocation,
message or reduction. The exceptional path makes one extra in-place pass.
The isolated source bypasses centering.

## Verification

The [probe](compare.cpp) compares both outlier signs and corners, balanced
signs and uniform maximum density against power-of-two controls, reusing
the solvers. It checks finite potential and three acceleration components,
the background where exposed, cycle counts and residuals. The scalar
test also exercises borrowed and separate source storage. The one-owner
reproducer and focused debug compilation used the existing strict
dependency build from `d5337726`. Both the optimized fix and the four
translation units recompiled with `-O0 -UNDEBUG` passed with invalid,
divide-by-zero and overflow traps. The 4,194,425 ordinary bytes agreed
across the original and both revised binaries.

For the integrated proof on `3a66d4ba` we refreshed changed dependencies
including TreePM and FMM. The 21 tests in `test_gravity.cpp` and the
one- and three-locality distributed gravity tests passed, including
invalid requests, isolated cases and solver reuse. On each partition
with both ordered and tree reductions the signed comparisons passed
under traps. Every ordinary output file matched its corresponding
baseline byte for byte, including the solver's logical traffic counters.
These checks compare within each reduction order and partition.

## Paired measurements

CPU only on MrCharlie, Xeon Gold 5118, GCC 13.3, C++23, native target,
`-O2 -DNDEBUG -fno-fast-math -ffp-contract=off`. We compared the original
and revised versions of `gravity.cpp`, `amr_poisson.cpp` and
`gravity_fft_distributed.cpp` against the same harness and support objects.
The periodic unit box has $32^3$ cells and $G=1$. With zero-based flat index
$i$, $\rho_i=1+0.25\sin(0.017i)+0.125\cos(0.13i)$. Each process warms
each solver once, then averages twelve solves with reused storage,
excluding setup and filling the source. The timings include solver
normalization, the solve and restoration. Each process uses one pinned
CPU with its sibling idle and one HPX locality. Other cores were shared.
This measures ordinary solves. Distributed performance, instruction
counts and performance on extreme data were not measured.

| Solver | Prior µs | Revised µs | Paired change | Prior first | Revised first |
|---|---:|---:|---:|---:|---:|
| Serial multigrid | 8010.65 | 8042.54 | +0.61% | −0.22% | +1.06% |
| Slab multigrid | 8798.04 | 8788.50 | +0.01% | −0.17% | +0.55% |
| Serial FFT | 873.51 | 891.89 | +2.74% | −0.83% | +5.33% |
| Slab FFT | 662.31 | 674.01 | +0.35% | +3.85% | −4.34% |

The times are medians of [12 alternating pairs on CPU 18](samples.csv).
The last three columns give medians of $100(t_{\rm revised}/t_{\rm prior}-1)$
over all pairs and separately for each run order. The sign changes with
order in all four cases. Serial FFT has the largest observed median cost.
These data do not establish a speedup or resolve a small slowdown.
Median process peak RSS rose from 22,952 to 22,956 KiB. There is no new
field buffer.

The ordinary one-owner cases reported no remote payload. On three
owners, summed multigrid counters were 2,482,352 bytes in 290 packets
and FFT counters were 420,160 bytes in 18 packets for each version
and reduction mode. These are application counters. They exclude any
unreported library-internal or transport overhead. The three-owner
multigrid relative residual differed in its low bits between ordered
and tree reductions, identically before and after the fix.

## Reproduction

Use the same strict Release configuration for both source trees. In
a private copy of the revised tree restore just the three solver
translation units from `3a66d4ba` for the baseline. For each tree,
append this target to the private top-level CMake file.

```cmake
add_executable(center_probe benchmark/gravity_centering/compare.cpp
    src/gravity_run.cpp src/constants.cpp)
target_compile_options(center_probe PRIVATE ${CXX_FLAGS})
target_link_libraries(center_probe PRIVATE amr_parallel gravity FFTW3::fftw3_hpx)
```

Use separate build directories and a reserved CPU. The following
commands assume the project's HPX and FFTW dependencies are available.

```bash
export TMPDIR=/var/tmp APEX_DISABLE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
cmake -S . -B "$build" -DCMAKE_BUILD_TYPE=Release \
    -DOCTOII_DISTRIBUTED_GRAVITY=ON -DOCTOII_JAMES=ON -DOCTOII_CUDA=OFF \
    -DOCTOII_HELMHOLTZ=OFF -DBUILD_TESTING=ON \
    -DCMAKE_CXX_FLAGS_RELEASE="-O2 -DNDEBUG -fno-fast-math -ffp-contract=off"
cmake --build "$build" --target center_probe
args=(--sites=1 --hpx:threads=1 --hpx:use-process-mask --hpx:bind=none --hpx:localities=1)
taskset -c "$cpu" "$build/center_probe" "${args[@]}" --batch=0 --output="$build/control"
taskset -c "$cpu" "$build/center_probe" "${args[@]}" --batch=12
CENTER_TRAPS=1 taskset -c "$cpu" "$build/center_probe" "${args[@]}"
```

The last command tests the fix. Run the original without traps to
see the reported rejections. Alternate original-first and revised-first
pairs, capturing microseconds per solve and process peak RSS. Compare
the two control files with `cmp`. For the multi-owner checks launch
three HPX localities with one worker each, set both site counts to 3
and compare the control files by rank. Run both with
`OCTOII_POISSON_REDUCTION=ordered` and `OCTOII_POISSON_REDUCTION=tree`.
Only use positive batch sizes on a single locality.
