# Constrained transport inside an AMR timestep

A curl in each cell guarantees zero interior divergence. A jump in the
normal field still contributes a surface term to the divergence of the
whole mesh. The [Alfvén wave driver](substeps.cpp) measures both on the
live constrained transport (CT) field, including cells waiting for their
next update. The [earlier convergence runs](diagnosis/README.md) sampled
the solution at times when all levels had caught up.

[Balsara (2001)](https://arxiv.org/abs/astro-ph/0112150) uses electric
field correction to maintain the divergence constraint when subcycling.
[AstroBEAR](https://arxiv.org/abs/0710.0424) addresses divergence and curl
when transferring the magnetic field between AMR levels. Here the shared
unknown is the tangential vector potential. Matching its polynomial
trace also matches the normal component of its curl on each subface.

## What failed

With the diagnostics alone on `0230edd` (commit `62dbfb3`), the first
CFL interval on an 8³ base mesh gave the following absolute maxima.

| Refinements | RK stage div B | RK stage coarse–fine jump | RK stage jump on any face | Jump on any face at intermediate fine endpoints | Final jump |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1.94e-16 | 6.66e-16 | 5.25e-3 | 3.49e-3 | 6.66e-16 |
| 2 | 1.94e-16 | 1.96e-3 | 5.25e-3 | 3.49e-3 | 9.99e-16 |
| 3 | 1.94e-16 | 1.96e-3 | 5.25e-3 | 3.49e-3 | 1.78e-15 |

During an RK stage the solver predicts a ring of coarse cells or
temporarily extrapolates a ring of fine cells. A cell outside the ring
could keep a different copy of a shared edge or face. Separately, the
joint Euler stage starts several levels with different timesteps. A
waiting pair of levels could disagree until its own interface update.
The active mixed face already agreed at the Riemann solve.

The CPU and CUDA updates now copy the changed tangential traces to
the cells sharing them, including diagonal neighbors at an edge.
The copy lists depend only on mesh topology. The joint stage also
prolongs the coarse traces to waiting interfaces. A cell in two rings
must respect its own parent's constraint during prediction and restore.
The correction leaves the fluid clocks and flux registers unchanged.

## Measurements after the fix

The periodic three-dimensional wave uses P2 DG, HLLD and a factor of
two in space and time. Each centered refined cube occupies one eighth
of its parent's volume. The period is $1/\sqrt{3}$. The 48³ and 64³
checks cover the first coarse interval only. The smaller runs cover
the full period.

| Base | Refinements | Method | Coarse steps | Stages | Max stage div B | Max stage coarse–fine jump | Intermediate endpoints | Max intermediate div B | Max intermediate coarse–fine jump |
| ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 8³ | 1 | RK | 82 | 656 | 6.66e-16 | 8.88e-16 | 82 | 2.50e-16 | 7.77e-16 |
| 8³ | 2 | RK | 82 | 1476 | 1.33e-15 | 1.44e-15 | 246 | 3.33e-16 | 1.22e-15 |
| 8³ | 3 | RK | 82 | 3116 | 2.66e-15 | 3.33e-15 | 574 | 6.66e-16 | 2.66e-15 |
| 12³ | 1 | RK | 121 | 968 | 9.99e-16 | 1.22e-15 | 121 | 2.76e-16 | 1.11e-15 |
| 8³ | 2 | ADER | 82 | 328 | 2.50e-16 | 1.44e-15 | 164 | 2.50e-16 | 1.22e-15 |
| 48³ | 1 | RK | 1 | 8 | 2.86e-15 | 3.77e-15 | 1 | 6.66e-16 | 3.33e-15 |
| 64³ | 1 | RK | 1 | 8 | 5.33e-15 | 4.55e-15 | 1 | 1.16e-15 | 4.44e-15 |

Each row also has as many closing checks as intermediate ones. Across
all closing checks the largest divergence coefficient was 3.33e-16 and
the largest jump was 4.44e-15. At all three sampling points the maximum
over all faces equaled the coarse–fine maximum in these runs.

* **div B** is the largest absolute Legendre coefficient of the physical
  divergence in any leaf. The check differentiates the full curl plus
  background. The cell's cached P2 projection may be stale mid-step.
* **Jump** is the largest absolute difference of the two normal fields
  at matched face nodes. The coarse polynomial is evaluated on the
  corresponding fine subface. The check runs before the Riemann solver
  assigns a common normal field.
* **Stages** count inputs to RK derivative evaluations or starts of
  ADER ticks. An RK fine endpoint is intermediate if its immediate
  parent's interval remains open. ADER updates the CT field at each
  finest tick and classifies endpoints relative to the next coarser
  clock. Its independent cell predictors at interior time quadrature
  nodes are auxiliary states and can have different normal fields.
  The ADER solver supplies a common normal field for each face flux.
* An explicit `CTChecks` request uses the host and resets on retry.
  Ordinary runs omit the diagnostic sweeps. A separate instrumented
  RTX 3090 run copied the resident potential into a shadow grid for
  256 RK stages, 44 intermediate and 44 closing endpoints (two coarse
  steps each on 4³ and 8³ bases with one to three refinements).
  Maxima were 2.23e-15 for the divergence coefficient and 2.55e-15
  for the jump on any face. The production GPU path omits these copies.

For the 8³ RK wave with one and two refinements, a separate comparison
streamed each accepted timestep, every state coefficient and every
potential coefficient in patch order after each of the 82 coarse steps.
The SHA-256 digests before and after the fix matched for both runs.

## Repeat the host check

From the repository root, on one allocated CPU, use GCC 15.2 or a
compatible C++23 compiler. The arguments are base width, number of
refinements, maximum coarse steps (zero for a period) and integrator.
The driver checks the sample counts and returns status 2 if a maximum
reaches 2e-12. To reproduce the original failure, build from
`62dbfb3` and run the first interval on 8³ with two refinements.

~~~bash
set -eu
export TMPDIR=/var/tmp
out=$(mktemp -d "$TMPDIR/octoII_ct.XXXXXXXX")
g++ -std=c++23 -O3 -march=native -DNDEBUG -fno-fast-math -ffp-contract=off \
    -Iinclude -iquote src src/amr_mhd.cpp benchmark/amr_mhd_nested/{serial,substeps}.cpp \
    -o "$out/audit"
for depth in 1 2 3; do
    "$out/audit" 8 "$depth" 0 rk
done
"$out/audit" 12 1 0 rk
"$out/audit" 8 2 0 ader
for n in 48 64; do
    "$out/audit" "$n" 1 1 rk
done
~~~
