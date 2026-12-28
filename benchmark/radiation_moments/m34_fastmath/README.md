# M3 and M4 predictor and final Newton update

**Keep the current production solver.** Sharing powers sped up M4 prediction
by 6.5% in isolation, but did not improve either public closure. M3 prediction
got slower. Avoiding the final update gave no consistent benefit, even for
weak skew. No extra branch or temporary array was added to the solver.

We tested two ways to remove unused work in the GL64 gray slab closure. The
source under test is [fb000c9](https://github.com/dmarce1/octoII/tree/fb000c9).
The [original study](../m34_solver/README.md) describes the coordinates and
the two acceptance tests. [GCC’s optimization guide](https://gcc.gnu.org/onlinedocs/gcc/Optimize-Options.html)
describes common subexpression elimination and dead code elimination.
That makes the amount of work saved by the source changes a compiler question.
I found no prior measurement of these two edits to this closure.

- **powers** forms t², t³ and t⁴ once and passes the array of four powers
  to the homogeneous rows. The multiplications keep the original
  left-to-right order. In particular, t⁴ is computed as t³ × t.
- **stop** returns false after both fifth-pass acceptance tests have failed,
  before computing a new objective bound and iterate that cannot be consumed.
  Earlier rejects, direct returns, corrected returns and the fallback solver
  are unchanged.
- **both** combines the edits. **base** compiles the original sources.
  **counts** is an instrumented baseline excluded from timing.

## Inputs and measurements

The probe uses a tensor product of interior Chebyshev nodes on the
[training domain](../m34_solver/predict.py), setting the middle abscissa
exactly to zero. M3 has 11³ states and M4 has 7⁴. The even, odd and common
denominator fits use the production tables. The accuracy pass adds weak
odd moments and points across the predictor guards. It compares the
predictor coefficients, acceptance flags, returned closing moments and
domain-error decisions from the public axial closure. The counter build
isolates fifth-pass acceptance and exhaustion in the direct correction
call, excluding its later invocation inside the public closure.

The separate weak-skew set fixes the flux at zero and uses variances
0.181, 0.25, 0.41 and 0.509, both signs of t with binary exponents −500,
−1000, −1010, −1030 and −1060, and z = 0 plus ±0.079 for M4. It times
only the correction. Subnormal arithmetic can dominate this stress case.

Three ordinary timings include the predictor, the guarded correction
including prediction, and the public axial closure including any damped
fallback. Each invocation builds its input grid before starting the clock.
The compiler barrier consumes the output without adding a floating-point
reduction. These rates apply to this state distribution. They do not
measure a complete DG time step or the frequency of fallback in a pulse.

Each round measures all four binaries with the same number of calls per
case. A balanced four-round schedule puts each binary in every position
and balances first-order carryover. The order of the six cases reverses
on alternate rounds. The baseline calibrates each batch once. Ratios are
paired within a round, with values above one indicating a faster candidate.

## Reproduction

From the repository root, use a fresh directory on an allocated CPU with
its sibling idle. The build script copies the two production translation
units and both candidate headers to each private build directory. The
generator checks each replacement count. Compiler options include
`-std=c++23 -O3 -DNDEBUG -march=native -fno-fast-math -ffp-contract=off`,
64 latitudes for both ranks, function and data sections, stack usage
reports and linker garbage collection. The measured binaries contain no
counters.

```bash
set -euo pipefail
study="$PWD/benchmark/radiation_moments/m34_fastmath"
work=$(mktemp -d /var/tmp/m34.XXXXXXXX)
cd "$work"
export TMPDIR=/var/tmp
python3 "$study/build.py"
for v in base powers stop both counts; do
    "./$v/probe" check > "$v/output.bin"
    "./$v/probe" check | cmp - "$v/output.bin"
    cmp base/output.bin "$v/output.bin"
done
python3 "$study/pairs.py" 24 .060 > pairs.csv
```

## Correctness on MrCharlie

The host was an Intel Xeon Gold 5118 with GCC 13.3.0. The 323,352-byte
comparison stream matched byte for byte across all four variants and the
counter build, including two runs of each. Its SHA-256 was
`efb0fbba2339dfa1cdd298c3d7aeb02699450f6ff13d61df278b0b9f1f4b9935`.
All six GraySimd tests passed twice per variant. This is a same-host,
same-compiler comparison.

| Rank and inputs | Cases | Direct correction accepted on pass 5 | Reached unused update | Rejected by public closure |
| --- | ---: | ---: | ---: | ---: |
| M3 grid | 1,331 | 44 | 0 | 0 |
| M4 grid | 2,401 | 40 | 0 | 0 |
| M3 weak skew | 40 | 24 | 14 | 6 |
| M4 weak skew | 120 | 62 | 40 | 10 |
| M3 other guard cases | 150 | 12 | 0 | 0 |
| M4 other guard cases | 152 | 3 | 0 | 0 |

The extra guard cases all closed in a separate comparison before adding
the weak-skew sample. The weak-skew rejections are pre-existing domain
errors. Matching these errors confirms parity. The extreme input failures
remain. Moving the exit test ahead of the last acceptance checks would
also discard successful fifth passes.

## Generated code

These are static counts for the named symbols in the probe from
`nm -S -C` and `objdump -d -C --no-show-raw-insn`. Stack bytes are GCC’s
per-function estimate from `probe.su`. They exclude callees and do not
measure the process high-water mark.

| Symbol and edit | Code bytes before → after | Instructions before → after | Stack bytes before → after |
| --- | ---: | ---: | ---: |
| M3 initial, powers | 1,349 → 1,389 | 267 → 272 | 128 → 160 |
| M4 initial, powers | 1,462 → 1,366 | 225 → 212 | 8 → 8 |
| M3 corrected, stop | 1,701 → 1,698 | 299 → 299 | 416 → 448 |
| M4 corrected, stop | 1,948 → 1,936 | 336 → 336 | 512 → 512 |

Across the initial symbols the number of multiply instructions changed
from 13 to 12 for M3 and stayed at 18 for M4. Repeated powers in the
source do not translate into equivalent repeated work in the binary.
The final-pass guard added one static branch in each correction symbol.
The size and stack changes above were also present in the combined build.

## Exclusive CPU measurements

[Raw observations](pairs.csv) were taken on December 27, 2026, on
MrCharlie CPU 12, with sibling 36 idle. Both sibling locks and the
exclusive node benchmark lock were held. The preflight measured 99.85%
node idle and 99.5% and 100% idle for the two logical CPUs. The four
executables and their correctness outputs were verified before timing.

The baseline column gives median nanoseconds per state. Each candidate
column gives the median of 24 baseline-time / candidate-time ratios,
followed by the number of rounds in which the candidate was faster.
Each matched batch has identical call counts. Medians of paired ratios
can differ from ratios of the two timing medians.

| Rank and stage | Base ns | Powers | Stop | Both |
| --- | ---: | ---: | ---: | ---: |
| M3 initial | 143.74 | 0.99062 (3) | 1.00053 (17) | 0.98984 (2) |
| M4 initial | 48.67 | 1.06495 (22) | 1.00099 (14) | 1.06492 (24) |
| M3 corrected | 925.92 | 0.99296 (3) | 0.99513 (7) | 0.99001 (3) |
| M4 corrected | 995.98 | 0.99932 (12) | 0.99411 (4) | 0.99870 (10) |
| M3 closure | 964.74 | 0.99597 (8) | 0.99937 (10) | 0.99495 (10) |
| M4 closure | 1025.76 | 0.99989 (12) | 0.99460 (6) | 0.99825 (9) |
| M3 weak | 10714.02 | 0.99992 (12) | 0.99671 (9) | 0.99772 (9) |
| M4 weak | 13224.74 | 1.00027 (13) | 1.00034 (13) | 1.00134 (15) |

The public M4 closure with shared powers won 12 of 24 rounds, with a
median ratio of 0.99989. Its middle 12 ratios ranged from 0.98318 to
1.00733. The corresponding M3 closure won 8 rounds. The changes affected
instruction selection, but the isolated M4 predictor accounts for only
about 5% of the baseline M4 closure time on these data. The weak-skew
case does reach the final update, yet the saved work there does not
offset the rest of the correction consistently.

To recompute the ratio columns, group the CSV by rank, stage and round.
For each candidate divide the base seconds by the candidate seconds in
that group. Take the median over rounds, and count ratios greater than
one. The raw CSV SHA-256 is
`8f9a175a3a3232807fb8c5ad9bda22788b90aa27f4560e80e92ee4d7c228f4d8`.
