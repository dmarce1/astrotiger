# Cold current sheet with a fixed CT curl

This is a private [volume test](../tests/check_amr_mhd_volume.cpp) on
`1b750ac` plus the changes in this diagnostic. The pressure trigger recovers
the step at t = 0.01948426724. The run still fails well before the target
t = 10. The public solver, uniform cases and AMR catalog are unchanged.
The [coarse-cell follow-up](amr_mhd_coarse_sheet.md) tests an additional
retry with constraints on both native and fine-facing samples.

## Where the previous retry missed

[Wu and Shu](https://arxiv.org/abs/1807.11467) relate MHD positivity at
quadrature points to magnetic divergence control in their HLL schemes.
[Zala, Kirby and Narayan](https://arxiv.org/abs/2106.08316) treat bounds
as constraints on polynomial coefficients and discuss preserving means.
[Yan, Cao and Wu](https://arxiv.org/abs/2508.08913) address the risk
to normal continuity from local changes to the magnetic polynomial.
I found no proof for this specific recovery with HLLD and a fixed CT curl.

A logging build captured the first invalid scalar node in the failing
`checkPhysical` call of
[checkNodes](../src/amr_mhd/admissibility.ipp) on the twelfth attempt.
For a failed SIMD check, scan the same values in scalar order with
`sanityCheck()` before the throw. Form the anchor by copying the cell
mean conserved state and replacing its three magnetic components with
the node's field. The pressure of the conserved mean is denoted by p̄.
Log the pre-halving dt in the [retry loop](../src/amr_mhd/stepping.ipp).
Indices below are zero-based patch, cell and native Lobatto index out
of 64. Each failing sample was a volume-grid value. Coarse mortar traces
have 16 samples per subface.

| Trigger | Level | Patch / cell / node | Attempt dt | Density | Pressure | p̄ | Anchor pressure |
|---|---:|---|---:|---:|---:|---:|---:|
| None | 1 | 34 / 2 / 44 | 6.07171e-6 | 1.001748 | −1.42581e-6 | 0.00683394 | −9.20334e-7 |
| Weak anchor | 1 | 34 / 0 / 44 | 6.02999e-6 | 1.001925 | −1.30092e-6 | 0.00670350 | −2.66437e-8 |
| Sheet pressure | 0 | 1 / 7 / 31 | 5.72958e-6 | 1.001715 | −6.38036e-7 | 0.00656250 | −4.85859e-7 |

The selector inspects the **restored** state. After rollback at
t = 0.01948426724, patch 34 cell 0 node 44 still had positive pressure
4.88539e-10, only 7.289e-8 of p̄ = 0.00670265. Its anchor pressure
was 1.11518e-6. All anchors in the cell passed the original cutoff of
6.703e-7. Consequently [the original selection](amr_mhd_retry.md)
skipped this cell even though both nodal and anchor pressure became
negative in the failed attempt.

## Bounded comparison

The existing [energy projection](../tests/amr_mhd_retry.hpp) still runs
only after a terminal timestep rejection. With `--sheet-retry`, select
a finest-level cell when its minimum nodal p/p̄ is at most 1/64,
regardless of the anchor. A low density alone cannot trigger this path.
The same local projection changes only the nine nonconstant total energy
coefficients. It keeps the cell integral, density, momentum, vector
potential and magnetic field intact. It allows at most 32 projections
per cell toward p̄/8, checks all 64 native nodes again and requires the
pressure ratio to improve. The solver gets one retry with its ordinary
CFL and physical checks. Failed retries restore the edited coefficients.
There is no pressure floor or extra exchange of correction data.

One-locality pilots with the logging build used a provisional end time
of 0.045 or 0.05, beyond the last attempted CFL step. Dropping the
anchor requirement at the old 1e-4 cutoff recovered step 11 but stalled
at t = 0.02127444. At 1e-3 the pressure trigger reached t = 0.03637695
after 86 accepted steps. At 1/64 it reached essentially the same time
in 76 steps. The latter is an empirical choice for this diagnostic.
A coarse cell then failed. The fine-only projection deliberately leaves
coarse modes alone because validating them would also require all actual
subface samples. These tests give no accuracy or between-node guarantee.

## Reproduce

Use the CPU target and HPX launcher from the
[original experiment](amr_mhd_retry.md#reproduce). The fast control
injects a veto with a strong anchor and a near-zero endpoint pressure,
checks the two selection decisions and aborts the retry to verify
bitwise restoration. Each sustained command below is expected to exit
unsuccessfully on the reference build.

```sh
cmake --build build --target check_amr_mhd_volume
ctest --test-dir build -R '^AmrDistributed.MhdVolume$' --output-on-failure
exe=./build/check_amr_mhd_volume
"$exe" --sustain=current_sheet_3d --solver=hlld --hpx:threads=1
"$exe" --sustain=current_sheet_3d --solver=hlld --hpx:threads=1 --retry-ct
"$exe" --sustain=current_sheet_3d --solver=hlld --hpx:threads=1 --sheet-retry
```

Repeat the three sustained commands with two HPX localities, adding
`--sites=2` and using one worker per locality. The sheet option rejects
missing or different profiles, HLL, subcycling and simultaneous use of
`--retry-ct`. The original controls remain separate.

## Results with the standard solver

The MrCharlie build used GCC 13.3, C++23, `-O1 -march=native`,
`-fno-fast-math -ffp-contract=off` and HPX. The unit periodic sheet used
γ = 5/3, synchronized modal RK DG3, HLLD and CT with base width eight,
octree blocks of width two and one 2× refinement. Tagging both reversals
produced 2,304 cells and 1,024 coarse/fine faces. The mesh stayed mixed
and fixed through the checks every four accepted steps. All runs requested
t = 10 with the original step budget. The normal solver rejected a step
before either limit. `ACCEPTED` reports the restored state and accumulated
checks through the last accepted step.

| Trigger | Accepted steps | Last t | Successful retries | Cell edits | Max drift | Max div B | Max normal jump |
|---|---:|---:|---:|---:|---:|---:|---:|
| None | 6 | 0.01770636097 | 0 | 0 | 2.665e-15 | 2.498e-16 | 4.918e-15 |
| Weak anchor | 10 | 0.01948426724 | 1 | 16 | 3.331e-15 | 2.498e-16 | 4.918e-15 |
| Sheet pressure | 76 | 0.03637700092 | 15 | 560 | 4.330e-15 | 5.785e-16 | 5.705e-15 |

Drift is the maximum absolute change across the eight conserved totals.
The lowest mean density and gas pressure for the sheet trigger were
0.996805 and 0.00396199. Among the edited cells the minimum of the two
normalized nodal ratios was 7.289e-8 before correction and 0.123831
after correction. Counts accumulate over retries and can include the
same cell more than once. At most 80 cells changed in a single recovery.
The largest retained list at retry held 12,288 bytes of vector capacity,
excluding allocator overhead and transient vector growth. The helper
stores only an energy vector and cell location per edit.

The two-locality run advances a serial reference before each distributed
step. The test checks the accepted timestep, update counts, layout,
retry counts, all nine modal fields and CT potential after each step.
At the terminal rejection the test first compares the restored serial
state with the untouched peer. All means, evolved fluid modes and
potential must match bitwise. The [stage](../src/amr_mhd.cpp) caches the
projected magnetic field before closing unresolved interior modes of
the potential. Rollback recomputes that projection. For this comparison
only, every restored nonconstant magnetic mode must equal the fresh
curl and differ from the old cache by at most 32 machine epsilons.
Across the three controls this difference was at most 2.78e-17. The
distributed solver then made its own attempts and rejected the step.
All nine modal fields, including the magnetic cache, and the CT potential
matched bitwise between the two solvers after every accepted step and
after both rollbacks. The previously accepted clock and cell update
counts survived rejection. Separate one-locality runs reproduced the
accepted intervals and recovery histories.

| Two-locality logical traffic | Through last accepted step, bytes / buffers | Of which recovered vetoes | Additional terminal vetoes |
|---|---:|---:|---:|
| None | 240,087,936 / 192 | 0 / 0 | 59,998,944 / 48 |
| Weak anchor | 500,114,080 / 400 | 59,998,944 / 48 | 59,998,944 / 48 |
| Sheet pressure | 4,720,485,248 / 3,776 | 899,984,160 / 720 | 119,997,888 / 96 |

Counts include solver requests and replies, excluding HPX overhead.
With the pressure trigger, 1,087,488 remote cell evaluations, 1,812,480
remote face evaluations and 30,208 mixed-level edge visits contributed
to the accepted interval. At the final stop both the ordinary call and
the single retry failed, adding 27,648 remote cells, 46,080 remote faces
and 768 mixed edge visits. The one-locality runs had zero transfer counts.
The three intervals have different lengths, so these totals do not
measure a speedup.
