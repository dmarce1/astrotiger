# Two-owner composite Poisson check

This standalone experiment has no production registration. It uses a static
plane interface, CPU double precision and two HPX localities. It has no
particles, root gathering of the field, patch adaptation or hydro update.
It tests a candidate for the gravity discretization separately from the
current periodic auxiliary grid.

## Current periodic gravity controls (P5)

[The five records](a1.jsonl) come from the A1 coverage runs at `93f4831`.
The gas-only rows compare diagnostics across owner counts. The two
gas-plus-particle rows compare checkpoints. These are one synchronized
RK step with mixed level 0 and level 1 leaves, including a fixed-seed
2LPT start at scale factor .02. This rechecks saved evidence against the
manifest and width rule at `df2c7b9`. It does not exercise subsequent changes
to particle interpolation or measure a growth rate.

| Problem | Base | Leaves | Finest equivalent | Periodic field | Comparison |
|---|---:|---:|---:|---:|---|
| Stable Jeans | 20 | 52,800 | 40 | 64 | Exact diagnostics |
| Unstable Jeans | 20 | 52,800 | 40 | 64 | Exact diagnostics |
| Gravitating slab | 18 | 42,120 | 36 | 64 | Exact diagnostics |
| Sedov with particles | 12 | 2,176 | 24 | 16 | Exact checkpoint |
| Fixed-epoch cosmology | 8 | 2,304 | 16 | 16 | Exact checkpoint |

Widths count cells per axis. [The field sizing rule](../../include/amr_gravity.hpp)
doubles from 2 (gas) or 4 (mixed) until the cube contains at least as many
cells as the hierarchy has leaves. It may exceed or fall short of the
finest equivalent width. Each row records two 24-cycle solves, half the
field cells remote in aggregate. For mixed runs the field width is inferred
from the rule and verified against the solve cell counts.

## Manufactured fields (G1)

The potential is a **cell average** on the unit cube. Owner 0 holds the
left half. Owner 1 holds the right half at either the base resolution or
twice that resolution along each axis. There are no covered coarse cells.
Solve `-Δφ = f` with one volume-weighted BiCGStab iteration sequence over
the two slabs. The finite-volume operator need not be symmetric. The test
checks the recomputed residual after termination. Flux balance alone does
not imply discrete reciprocity or dynamical energy conservation.

* Periodic wave with `φ = sin(2π(x + 2y + z) + .37)` and `f = 24π²φ`.
  Remove the volume mean of the source and fix the mean potential to zero.
  Both the internal face and periodic seam change resolution.
* Isolated sphere centered at `(.58,.49,.46)` with `R = .33`,
  `4πG = 1`, and `f = -max(0,1-r²/R²)²`. Integrating the enclosed mass
  gives the analytic potential and gradient in the source and vacuum.
  The outer ghost averages are prescribed from that solution. This excludes
  errors from estimating the exterior using a James or multipole solver.

Four Gauss points per dimension integrate the source, potential and force
reference, including cut cells. The sphere is piecewise polynomial and
the quadrature on cut cells is approximate. The test compares normal
accelerations only. It uses area RMS on all owner interfaces and volume
RMS over every cell of the right half, including both boundary layers.
The latter uses the mean of the two normal face forces. The
`exact_interface_gx_rms` column applies the same flux operation to the
analytic potential averages, without a solve.

### Flux and transfers

The `mode` values in [the measured rows](solve.csv) are 0 for uniform,
1 for quadratic, 2 for cubic tangential with quadratic normal, and 3 for
cubic in every direction. With fine spacing h, let C0 and C1 be the two
coarse averages nearest the face, reconstructed on a fine footprint.
F0 and F1 denote the corresponding fine averages. From coarse to fine,
the derivative that matches normal moments through degree two is
`(F0 + F1 - 2 C0)/(4h)`. Matching also the cubic moment gives
`(4 C1 - 46 C0 + 37 F0 + 5 F1)/(60h)`. These follow by integrating the
monomials over successive intervals of widths 2h, 2h, h, h.

The cubic stencil factors into two traces,
`C0 + (2/21)(C0 - C1)` and `F0 + (5/42)(F1 - F0)`. On its way to
the coarse side, the fine trace is averaged over the four subfaces.
On its way to the fine side, the coarse trace is interpolated in both
tangential directions. In one direction the two cubic half averages
are the parent average plus or minus
`[22 (u₊₁ - u₋₁) - 3 (u₊₂ - u₋₂)]/128`, with the plus sign on the
right. Isolated tangents use one-sided cubic continuation at the edge.
The mean equals the parent. Thus the coarse flux cancels the restricted
outward fine flux without a second exchange. The test checks every face
for the reference and the solve. An early coefficient error in the
normal cubic formula failed the monomial check and was corrected before
recording these results.

A matrix application sends one double per coarse face in each direction
and packs both periodic interfaces together. At base 32 this is 32,768
bytes total for periodic or 16,384 for isolated. Inner products sharing a
dependency are batched. The recorded solver counts include these exchanges
and the periodic gauge fix and exclude setup and diagnostics. They count
logical peer payloads, not actual network packets or HPX overhead. Seven
volume arrays per owner suffice at the solver peak, including the reference
and RHS, plus face storage and runtime buffers. The largest refined owner
has 131,072 cells at base 32, or 7 MiB in those arrays.

### Accuracy and limits

MrCharlie, GCC 13.3, Release, two HPX localities, one worker each. Two
runs reproduced all 30 output rows at the printed precision. The maximum
relative true residual was 9.85e-13 or less. The maximum absolute difference
between the matched normal fluxes was below 8.78e-15. The 27, 48 and 64
tensor monomial tests for modes 1, 2 and 3 had maximum absolute errors
below 2.49e-15.

| Boundary | Base 32, right width | Mode | y,z order | Face RMS, exact φ | Face RMS, solved | Right half RMS, solved |
|---|---|---:|---:|---:|---:|---:|
| Periodic | 32 | 0 | 2 | .01414 | .02841 | .01413 |
| Periodic | 64 | 1 | 2 | .06553 | .06969 | .01685 |
| Periodic | 64 | 2 | 2 | .01439 | .03862 | .01562 |
| Periodic | 64 | 3 | 2 | .003023 | .04030 | .01619 |
| Periodic | 32 | 0 | 4 | .01414 | .01101 | .02511 |
| Periodic | 64 | 3 | 4 | .003023 | .006580 | .006966 |
| Isolated | 32 | 0 | 2 | 5.18e-5 | 8.22e-6 | 4.68e-5 |
| Isolated | 64 | 3 | 2 | 5.44e-6 | 3.07e-5 | 1.44e-5 |

The original second-order periodic refinement check **failed**. Even
with cubic transfer, the solved right-half error is 15% above the uniform
control. The much lower error with exact potential averages suggested
testing the transverse Poisson operator. Changing only the local periodic
y,z second differences to the fourth-order five-point stencil reduced
the refined right-half RMS by 57% with unchanged interface weights.
The matched uniform force worsened even though its potential improved,
consistent with cancellation between potential and force discretization
errors. The refined result beats both uniform controls. This was an
exploratory change on the same wave. The x operator remains second order.

The isolated sphere retained second-order interior differences. Refinement
reduced the right-half RMS by 69%, but its solved interface RMS was
3.73 times the uniform value. Both final composite cases pass the test
that the potential, interface and right-half RMS each fall by at least
a factor of two from base 16 to 32. This says nothing about isolated
boundary closure, arbitrary patch corners, other wave orientations or
whether the production auxiliary solver should be replaced. The uniform
controls here use the same two-slab harness, not the production solver.

## Reproduction

From the repository root with a compatible HPX installation, use a scratch
build directory. On MrCharlie the launcher below starts two HPX localities.
Supply a launcher binding or wrapper to pin each process to a separate
reserved core. All locality communication uses HPX.

```sh
d=benchmark/amr_composite_gravity
python3 -B "$d/auxiliary.py" "$d/a1.jsonl"
cmake -S "$d" -B "$build" -DCMAKE_BUILD_TYPE=Release -DHPX_DIR="$HPX_DIR"
cmake --build "$build" --parallel 2
OMP_NUM_THREADS=1 mpiexec -n 2 "$build/check_composite" \
    --hpx:localities=2 --hpx:threads=1 --hpx:use-process-mask \
    --hpx:ini=hpx.parcel.mpi.enable=1 > measured.csv
```

The checker also accepts A1 `results.json` or JSONL from
[the coverage harness](../check_amr_coverage.py). Supply each selected
case once. The HPX binary rejects a single locality. The assertions use
numerical bounds rather than requiring another platform to reproduce
iteration counts or text output exactly.

## Design references

* [Martin and Cartwright, §3](https://www2.eecs.berkeley.edu/Pubs/TechRpts/1996/Archive/ERL-96-66.pdf#page=8)
  use quadratic interpolation and replace coarse fluxes by averages of
  fine fluxes. [Tomida and Stone, §§3–4](https://arxiv.org/pdf/2302.13903)
  discuss self-gravity interfaces and distinct boundary tests.
* [McCorquodale and Colella](https://msp.org/camcos/2011/6-1/camcos-v6-n1-p01-s.pdf)
  reconstruct from finite-volume averages. [Zhang, Johansen and Colella](https://doi.org/10.1137/110820105)
  construct high-order finite-volume AMR Laplacians. The factored
  cell-average traces and directional order comparison here are specific
  to this experiment.
* [Netlib Templates](https://netlib.org/templates/templates.html) gives
  the BiCGStab recurrence for nonsymmetric systems.
