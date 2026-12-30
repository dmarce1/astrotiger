# Resolution and HLLC sensitivity of rotating-star pulsations

**Doubling the resolution from 8³ to 16³ reduced the fitted damping rate
by a factor of 14.8.** At the finest resolution, halving the HLLC
correction in dense gas reduced the rate by 25.1%. The same change
increased the fitted rate slightly on the coarsest grid.

![Breathing-mode amplitude, half-range fits and flux controls](damping.png)

## Resolution

Each run covers one rotation on MrCharlie. The table uses the mixed
degree-three projection with the density limiter on. The rate $\gamma$
is the fitted decrease in log amplitude per turn. The first and last
measured half-ranges typically span about four pulsations.

| DG grid | Steps | $\gamma$ | Fitted one-turn loss | First to last half-range, ppm | Measured loss | Period in turns |
|---|---:|---:|---:|---:|---:|---:|
| 8³ | 827 | 6.83047 | 99.89% | 281.25 → 0.88 | 99.69% | 0.19095 |
| 12³ | 1,233 | 1.81234 | 83.67% | 459.05 → 107.48 | 76.59% | 0.20481 |
| 16³ | 1,639 | 0.46151 | 36.97% | 538.83 → 383.48 | 28.83% | 0.21498 |

The fitted rate scales approximately as $N^{-3.85}$. Using only 8³ and
12³ gives an exponent of 3.27. Using 12³ and 16³ gives 4.75. Changes
in the sampled equilibrium, period, gravity padding, filter radius and
time step accompany refinement. These three points cannot establish a
formal order. The directly measured spans cover 0.090–0.950,
0.101–0.920 and 0.107–0.859 of a turn, respectively.

## How much does HLLC change the rate?

| Grid | Full $\gamma$ | Half $\gamma$ | Rate removed | Middle-window estimate | Half-weight fitted loss |
|---|---:|---:|---:|---:|---:|
| 8³ | 6.83047 | 6.96791 | −2.01% | −1.75% | 99.91% |
| 12³ | 1.81234 | 1.60586 | 11.39% | 11.80% | 79.93% |
| 16³ | 0.46151 | 0.34574 | 25.08% | 25.08% | 29.23% |

The half-weight rates give an exponent of 4.29 across all three grids.
The middle window retains amplitudes whose midpoints fall between
0.1 and 0.9 turns. For a velocity check the dilation diagnostic gives
rates of 0.45490 and 0.34082 at 16³, a 25.1% reduction. The period changes
from 0.21498 to 0.21421 turns. Even this shift affects a comparison
at a fixed phase. For example, the final radial kinetic energy at
16³ is slightly **lower** with half the HLLC correction, despite the
slower decay of both envelopes.

With a centered interior, **none of the three grids gave a reliable
one-turn decay rate**. At 8³ the last identifiable radius half-range
occurred at 0.284 turns. The final radial kinetic energy reached 15.43
times the initial kick energy. At 12³ and 16³ the predictor rejected
mass or tracer states after 644 and 613 accepted steps, at 0.522 and
0.374 turns. The last accepted radial kinetic energies were respectively
20.54 and 1.07 times the kick. These histories cannot support extrapolating
the half-weight result to zero weight. In particular, a 25% reduction
when halving this correction does not establish a 50% share of total
damping.

### Previous projection and density limiter

| Grid | Previous, off | Previous, on | Mixed, off | Mixed, on |
|---|---:|---:|---:|---:|
| 8³ | 6.89358 | 6.83047 | 6.89358 | 6.83047 |
| 12³ | 1.81259 | 1.81229 | 1.81263 | 1.81234 |
| 16³ | 0.46128 | 0.46146 | 0.46133 | 0.46151 |

These are full-HLLC rates. Changing projection at fixed limiter setting
has little effect at these resolutions. On 8³ the projection filters
coincide. The small difference between the limiter settings on 8³ is
sensitive to the last weak half-range. On 16³ the limiter changes the
mixed rate by about 0.04%.

### Failures and numerical checks

When we reduced the HLLC correction on **all** faces with two gas states,
the predictor rejected a mass or tracer state at every resolution.
These trials stop early, with the following last accepted steps.

| Grid | Half correction | Centered |
|---|---:|---:|
| 8³ | 83 | 86 |
| 12³ | 162 | 132 |
| 16³ | 1 | 1 |

The [partial histories](rejected.csv.gz) stay separate from
[completed histories](runs.csv.gz). No rate uses a partial run.
The four full-HLLC 16³ cases use the [published histories](../results/nodal_hermite_radial.csv.gz).
Rerunning initialization and two accepted steps with the new harness
reproduced every output column exactly for all four cases.

The 16 completed histories contain 19,338 rows including initialization.
The eight partial histories contain 1,730 rows. Among completed runs,
the largest absolute relative mass, energy and angular momentum budget
errors were $2.86\times10^{-16}$, $3.33\times10^{-15}$ and
$1.86\times10^{-16}$ or smaller. No completed run recorded a retry,
shortfall, speed cap, fallback, cut or redistribution. These budget
checks permit energy exchange between coherent motion, disordered motion
and heat. They do not require a persistent breathing mode.

We withhold a decay rate if there are fewer than three half-ranges,
if their midpoints do not bracket the half-turn time, or if the
final radial kinetic energy exceeds the kick. A single kinetic energy measurement depends on phase.

## What the comparisons isolate

We use the same [homologous impulse and stellar model](../nodal_hermite_radial.md)
on MrCharlie. Each calculation starts from its own recovered rotating
equilibrium. The kick is $10^{-3}\mathbf x/t_{\rm dyn}$, the angular speed
is 0.09 and a turn is $2\pi/0.09$. The time step follows the original
Courant prescription. The final step ends at one turn. Each new run checks
the initial gravity field against the serial solver and advances an
unperturbed copy for one step before measuring the perturbed trajectory.

The box has side 10. For $N$ DG elements per direction the gravity cell
width is $5/N$. We pad the gravity domain to the next dyadic grid, centered
on the star. The 8, 12 and 16 element runs therefore use 16, 32 and 32
gravity cells per direction. The 12-element run has extra padding. The
fourth-order stencil, James boundary treatment, 64 independent degree-three
channels and 24 symmetric cycles are fixed. At 8 elements the filter radius
is four. Both projections then use the same transfer. The mixed modification
requires the radius-six stencil available on the other two grids. This is
a resolution study of the coupled method, including the free surface,
gravity and time stepping.

### Flux control

[Fleischmann, Adami and Adams, equations 18–19 and §3.3](https://www.sciencedirect.com/science/article/pii/S0021999120305362/pdf#page=6)
write HLLC as a central term plus a correction and damp selected low-Mach
signal speeds. Here we vary a single constant weight on the **whole**
correction to measure sensitivity in a smooth pulsation. For faces with
gas on both sides we use

$$
F_c=\tfrac12(F_L+F_R),\qquad
F_w=F_c+w(F_{\rm HLLC}-F_c).
$$

Weight one returns HLLC unchanged. Zero returns the arithmetic mean of
the physical fluxes. Both the equilibrium reference and evolving flux
use the same weight, for scalar and SIMD calls. The control covers the
low-order flux inside DG elements, internal FV faces and gas-gas element
boundaries, including the Riemann solver's own fallback. In unlimited
DG cells the high-order correction can cancel the low-order term.
The density limiter bypass sets just its correction factor to one.

The fractional reductions on all gas-gas faces failed a predictor
admissibility check. To keep the dilute edge intact we also run a
second control in which the lower of the two trace densities sets
the weight. With the initial central density normalized to one, let
$r=\min(\rho_L,\rho_R)$ and $b=\min(1,\max(0,1000r-1))$. We substitute
$1-b(1-w)$ for $w$. Full HLLC remains below $10^{-3}$, with the full
requested reduction above $2\times10^{-3}$. This is applied independently
to the reference and live states. The test is inspired by the local
flux blending of [Hu, Adams and Shu](https://arxiv.org/abs/1203.1540).
The fixed density ramp carries no positivity guarantee. In particular,
a zero weight in this test gives a centered **interior**, while the
dilute surface can still damp the star.

The vacuum fan, explicit surface penalty, separate FV diffusion of the
specific perturbation, high-order volume flux, gravity and positivity
treatments remain active as in the original test. Their realized effects
can change with the state. The measured rate difference includes these
interactions. It cannot assign a unique fraction of irreversible heating
to a flux or establish stability for other flows.

### Damping estimate

Following [Cerdá-Durán, §§3–4](https://arxiv.org/pdf/0912.1774#page=6)
we estimate damping from successive oscillation amplitudes and compare
their decay rates across grids. The [original analysis](../nodal_hermite_radial.py)
finds bracketed extrema of fractional RMS radius change, interpolates
each with a parabola and takes half the difference between opposite
extrema. The time of an amplitude is the midpoint of its two extrema.
We fit $\log A=a-\gamma t/T$ with rotation period $T$. The fitted loss
per turn is $100(1-e^{-\gamma})$ percent. The change in rate when the
HLLC weight drops from one to $w$ is $100(1-\gamma_w/\gamma_1)$ percent.
A negative value means reducing the weight increased damping. We also
report the first-to-last measured loss since the star completes a
noninteger number of oscillations per turn.

For positive rates we fit $\gamma\propto N^{-p}$ in log space. Adjacent
pairs give $p=\log(\gamma_a/\gamma_b)/\log(b/a)$. The short time series
has only a few cycles and neighboring amplitudes share an extremum.
These are descriptive slopes. The kick can excite multiple modes. Decay
of the global radius oscillation need not equal irreversible heating.


## Reproducing the control

Start with the historical source extraction, compiler and environment in
the [long-run instructions](../nodal_hermite_long.md#how-to-reproduce-the-run).
Keep the exact library used for the [first impulse](../nodal_hermite_radial.md).
Use the original environment-variable prefix from that code. `frozen` below
contains `old/include`, `old/benchmark`, `mixed/include` and
`archive/libgravity.a`. These can be links to the original artifacts.
[The build](build.sh) verifies the library, stellar source, benchmark
helpers and [all pinned project headers](inputs.txt) before compiling
in a **new** scratch directory. It deliberately refuses mismatched inputs.
The original sources and production solver stay untouched.

Each process computes one independent trajectory. With six reserved
hardware threads on three physical cores, as for the first impulse, use
`OMP_NUM_THREADS=6`, `OMP_DYNAMIC=false`, `OMP_PLACES=threads`,
`OMP_PROC_BIND=close`, `OMP_WAIT_POLICY=passive` and one thread for any
BLAS libraries. Set `cpus` to the assigned mask, `out` to the scratch
directory and `frozen` to the pinned source root. From the repository root,
these commands build one grid and run the full-strength baseline and two
interior controls.

```bash
d=benchmark/nodal_hermite_scaling
n=8
export ASTROTIGER_GRAVITY_HERMITE=jet3 ASTROTIGER_GRAVITY_SMOOTHER=simd ASTROTIGER_SURFACE=simd
taskset -c "$cpus" bash "$d/build.sh" benchmark "$frozen" "$out/m$n" mixed "$n"
taskset -c "$cpus" bash "$d/build.sh" benchmark "$frozen" "$out/h$n" mixed "$n" --interior
taskset -c "$cpus" "$out/m$n/run" 1 on >"$out/m${n}_full_on.csv"
taskset -c "$cpus" "$out/h$n/run" 0.5 on >"$out/h${n}_half_on.csv"
taskset -c "$cpus" "$out/h$n/run" 0 on >"$out/h${n}_center_on.csv"
```

Select `old` instead of `mixed` with a distinct build directory for the
previous projection. Select `off` to bypass the density limiter. The
optional third argument of the executable caps the accepted step count
for a startup check. Weight one follows the original HLLC evaluation.
The unprotected experiments use the first build with weight 0.5 or 0.
Keep their failures and standard error logs separate from the completed
trajectories.


## Checking the archived histories

The [summary](summary.csv) includes fit windows, other observables,
limiter counts, maximum budget errors and exceptional events. With
Python 3 and Pillow for the plot, run these from the project root in
a reserved slot. Choose an empty scratch directory for `tmp`.

```bash
d=benchmark/nodal_hermite_scaling
python3 -B "$d/analyze.py" "$d/runs.csv.gz" --failed "$d/rejected.csv.gz" \
    --archive "$tmp/runs.csv.gz" --failed-archive "$tmp/rejected.csv.gz" \
    --summary "$tmp/summary.csv"
cmp "$tmp/runs.csv.gz" "$d/runs.csv.gz"
cmp "$tmp/rejected.csv.gz" "$d/rejected.csv.gz"
cmp "$tmp/summary.csv" "$d/summary.csv"
python3 -B "$d/plot.py" "$d/runs.csv.gz" "$d/rejected.csv.gz" "$tmp/damping.png"
```

Floating-point libraries can affect the last printed digit. Gzip
byte comparisons also depend on zlib. Use `--prefix` with each of the
four 16³ startup CSV files for the short reproduction check.
