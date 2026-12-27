# Nonlinear P1–P4 radiation and material exchange

The [follow-up study](../thermal_layer/README.md) diagnoses the
intermediate-stiffness plateau and compares a corrected startup with IMEX.
The results below preserve the original single-interval predictor.

**The starting state changes the result.** With an initial radiation and
material imbalance, endpoint ADER completes all 144 trajectories. Production
IMEX RK rejects 32 on its first step. At fourth order IMEX is more accurate
near one optical depth per step. ADER becomes more accurate during rapid
relaxation. With a locally equilibrated start both methods finish every
smooth wave and have nearly identical fourth-order final errors at large
optical depth. A separate repeated-slope test exposes one IMEX instability.

The experiment leaves the production integrator and its input checks unchanged.
The [relaxation data](relaxation/accuracy.csv) and
[equilibrium data](equilibrium/accuracy.csv) give every angular degree,
DG/time order, opacity and field, including refinement and stability checks.
Values marked `nan` are unavailable because of rejected steps.

## Accuracy

These are medians across angular degrees of **IMEX final error divided
by ADER final error**. A value above 1 favors ADER. Columns are coarse
optical depth per step z. Dashes denote rejection of the IMEX step.
The unstable P4, p=2, z=1000 pair is omitted from these summaries.

**Initial thermal and velocity imbalance**

| DG/time order | 0 | 0.01 | 0.1 | 1 | 3 | 10 | 30 | 100 | 1000 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1.000 | 1.001 | 1.000 | 1.118 | 1.097 | 1.091 | 1.091 | 1.091 | 1.091 |
| 2 | 1.080 | 1.065 | 0.911 | 1.053 | 1.031 | 1.012 | — | — | — |
| 3 | 1.064 | 1.044 | 0.950 | 0.804 | 0.951 | 1.291 | — | — | — |
| 4 | 1.037 | 1.021 | 0.896 | 0.130 | 1.045 | 7.694 | 26.222 | — | — |

**Initially in local thermal equilibrium**

| DG/time order | 0 | 0.01 | 0.1 | 1 | 3 | 10 | 30 | 100 | 1000 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1.000 | 1.001 | 1.004 | 1.005 | 1.004 | 1.002 | 1.001 | 1.000 | 1.000 |
| 2 | 1.139 | 1.136 | 1.252 | 1.483 | 1.102 | 1.016 | 1.004 | 1.001 | 1.000 |
| 3 | 1.117 | 1.116 | 1.384 | 1.802 | 1.188 | 1.044 | 1.016 | 1.008 | 1.005 |
| 4 | 1.083 | 1.090 | 1.356 | 2.036 | 1.282 | 1.048 | 1.011 | 1.001 | 0.997 |

### Fourth-order P4 with initial imbalance

| z | ADER first | IMEX first | ADER final | IMEX final | ADER refined final | IMEX refined final |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 3.011e-7 | 3.061e-7 | 3.216e-7 | 3.294e-7 | 1.968e-8 | 2.082e-8 |
| 0.01 | 2.997e-7 | 3.045e-7 | 2.876e-7 | 2.915e-7 | 1.775e-8 | 1.834e-8 |
| 0.1 | 1.692e-6 | 3.213e-7 | 3.446e-7 | 3.084e-7 | 2.195e-8 | 1.936e-8 |
| 1 | 4.094e-3 | 2.461e-3 | 1.274e-5 | 1.657e-6 | 2.231e-6 | 1.267e-7 |
| 3 | 5.382e-3 | 4.019e-2 | 1.285e-5 | 1.342e-5 | 8.017e-6 | 2.055e-6 |
| 10 | 5.502e-4 | 1.043e-1 | 4.321e-6 | 3.321e-5 | 4.193e-6 | 1.141e-5 |
| 30 | 9.471e-6 | 8.285e-2 | 1.550e-6 | 4.065e-5 | 1.431e-6 | 1.842e-5 |
| 100 | 5.324e-7 | rejected | 7.465e-7 | rejected | 4.325e-7 | rejected |
| 1000 | 3.109e-7 | rejected | 6.184e-7 | rejected | 6.923e-8 | rejected |

At z=1 the final IMEX error is about 7.7 times smaller. By z=10
ADER has about 190 times smaller first-step error and 7.7 times smaller
final error. At z=30 the final advantage reaches 26 times. The
refinement ratios at intermediate stiffness are well below the
nonstiff fourth-order factor of 16. At z=10, for example, the ADER
error only decreases from 4.32e-6 to 4.19e-6. Robust relaxation
does not establish uniform fourth-order convergence.

### Fourth-order P4 initially in equilibrium

| z | ADER first | IMEX first | ADER final | IMEX final | ADER refined final | IMEX refined final |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 3.561e-7 | 3.682e-7 | 4.095e-7 | 4.288e-7 | 2.453e-8 | 2.732e-8 |
| 0.01 | 3.561e-7 | 3.680e-7 | 4.028e-7 | 4.274e-7 | 2.450e-8 | 2.722e-8 |
| 0.1 | 3.570e-7 | 3.663e-7 | 5.178e-7 | 6.990e-7 | 3.420e-8 | 4.657e-8 |
| 1 | 1.342e-5 | 3.379e-6 | 1.307e-6 | 2.678e-6 | 1.350e-7 | 2.285e-7 |
| 3 | 3.588e-5 | 5.310e-5 | 2.986e-6 | 3.831e-6 | 2.384e-7 | 3.529e-7 |
| 10 | 1.421e-6 | 1.310e-4 | 4.420e-6 | 4.634e-6 | 3.774e-7 | 4.335e-7 |
| 30 | 4.074e-7 | 4.970e-5 | 4.900e-6 | 4.953e-6 | 4.431e-7 | 4.640e-7 |
| 100 | 4.142e-7 | 7.128e-6 | 5.075e-6 | 5.079e-6 | 4.686e-7 | 4.759e-7 |
| 1000 | 4.170e-7 | 4.258e-7 | 5.143e-6 | 5.129e-6 | 4.789e-7 | 4.808e-7 |

With a locally equilibrated start at z=1000 the two final errors differ
by less than 0.3%. At z=10 and 30 the first-step advantage of ADER is
much larger than its final advantage.

## Stability

All 288 coarse waves completed for ADER. IMEX completed 112 of 144
out-of-equilibrium waves and 144 of 144 equilibrium-start waves.
All completed histories retained positive radiation energy and gas
heat, with $|b|<0.0042$. Maximum absolute drift of the domain-integrated
total energy and momentum was below 1.0e-16 and 5.5e-18 respectively.
Reference refinement changed the normalized state by at most 1.2e-9
on the first step and 9.8e-14 at the end.

### Rejected material inputs

The out-of-equilibrium runs fail at the first nontrivial IMEX stage.
In [PnDG](../../../include/pn_dg.hpp), the previous source stages
change the gas energy and momentum **before** the next call to
[pnStage](../../../src/pn_exchange.cpp). The latter requires a positive
input heat. With the [production tableau](../../../include/imex_runge_kutta.hpp)
the second stage has input gas energy
$g^{*}=g^n-a^I_{21}z(B-E+bU_1)/\sqrt{1-b^2}$.
Minima over the 32-cell nodes are already negative at the first
rejected depths, independently of angular degree.

| p | Last tested z completed | First z rejected | Minimum input gas energy at rejection | Rejected coarse runs |
|---:|---:|---:|---:|---:|
| 1 | 1000 | — | — | 0 |
| 2 | 10 | 30 | −0.00321 | 12 |
| 3 | 10 | 30 | −0.02556 | 12 |
| 4 | 30 | 100 | −0.08782 | 8 |

The 64-cell runs at fixed opacity halve z and recover the eight failed
z=30 trajectories. The other 24 remain rejected. These are stage
admissibility failures. They occur even at P1, regardless of whether
the equilibrium linearization admits a growing mode.

### Growth of a short-wavelength perturbation

The only sampled growing mode is P4, p=2, z=1000 in IMEX. The
linearized spectral radius reaches 1.0191599023 at zero intercell
phase. The slope inside each cell repeats identically from cell to
cell. Changing the finite difference amplitude shifts the peak radius
by less than 3.1e-11 across the scan. In a separate one-cell periodic
[nonlinear replay](slopes.csv), a flux perturbation of $10^{-9}$
times the local reference coordinate grows to 9467.63 times its
initial slope in 512 steps under IMEX. ADER reduces the same slope to
2.88e-5 times its original size. Smooth-wave completion alone misses
this instability.

## Runtime on MrCharlie

For **nonzero opacity**, ADER is usually faster at first order. At higher
orders its speed depends strongly on angular degree. P1 generally favors
ADER. P2 through P4 generally favor IMEX when it completes and passes
the stability test. The nonlinear ADER implementation iterates on the
entire time polynomial for both predictor and correction. It cannot
reuse the single linear map from the scattering benchmark.

The tables show **IMEX time divided by ADER time**. Values above 1
favor ADER. Each case uses the median of six paired ratios. The first
table takes a further median over positive depths for each wave.
Only completed, spectrally stable pairs contribute.

| Degree | Relaxation p1 | p2 | p3 | p4 | Equilibrium p1 | p2 | p3 | p4 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| P1 | 1.58 | 1.14 | 1.27 | 1.53 | 1.38 | 1.12 | 1.27 | 1.41 |
| P2 | 1.42 | 0.59 | 0.67 | 0.92 | 1.24 | 0.58 | 0.64 | 0.85 |
| P3 | 1.20 | 0.43 | 0.49 | 0.68 | 1.07 | 0.40 | 0.47 | 0.62 |
| P4 | 1.12 | 0.33 | 0.40 | 0.54 | 1.01 | 0.30 | 0.37 | 0.50 |

**Initial imbalance, median across P1–P4 at each z**

| DG/time order | 0 | 0.01 | 0.1 | 1 | 3 | 10 | 30 | 100 | 1000 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.835 | 1.121 | 1.205 | 1.216 | 1.264 | 1.363 | 1.376 | 1.389 | 1.434 |
| 2 | 1.288 | 0.556 | 0.502 | 0.506 | 0.510 | 0.591 | — | — | — |
| 3 | 0.711 | 0.578 | 0.576 | 0.597 | 0.584 | 0.688 | — | — | — |
| 4 | 0.882 | 0.798 | 0.786 | 0.772 | 0.798 | 0.831 | 0.886 | — | — |

**Initial equilibrium, median across P1–P4 at each z**

| DG/time order | 0 | 0.01 | 0.1 | 1 | 3 | 10 | 30 | 100 | 1000 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 0.832 | 1.295 | 1.339 | 1.141 | 1.124 | 1.126 | 1.139 | 1.165 | 1.201 |
| 2 | 1.272 | 0.550 | 0.464 | 0.426 | 0.449 | 0.481 | 0.498 | 0.501 | 0.598 |
| 3 | 0.733 | 0.600 | 0.528 | 0.531 | 0.522 | 0.547 | 0.557 | 0.566 | 0.569 |
| 4 | 0.883 | 0.814 | 0.725 | 0.592 | 0.658 | 0.712 | 0.747 | 0.766 | 0.772 |

**Fourth-order P4 wall time in milliseconds for 28 steps on 32 cells**

| z | ADER relaxation | IMEX relaxation | ADER equilibrium | IMEX equilibrium |
|---:|---:|---:|---:|---:|
| 0 | 2.602 | 2.134 | 2.597 | 2.136 |
| 0.01 | 26.064 | 14.142 | 25.473 | 14.123 |
| 0.1 | 28.035 | 14.858 | 30.178 | 14.763 |
| 1 | 29.509 | 15.239 | 37.697 | 15.154 |
| 3 | 29.479 | 15.855 | 40.356 | 17.629 |
| 10 | 28.932 | 16.112 | 39.668 | 18.795 |
| 30 | 28.958 | 17.087 | 38.947 | 19.383 |
| 100 | 28.730 | rejected | 38.661 | 19.686 |
| 1000 | 28.715 | rejected | 38.658 | 19.785 |

The method-specific times are separate medians. At z=10 on the initially
imbalanced wave, P4 ADER took about 1.8 times as long as P4 IMEX and
reduced final error by a factor of 7.7. On the equilibrium wave at
z=1000 ADER took about twice as long for essentially the same final
error. These are fixed-step comparisons. They do not measure cost at
a prescribed error tolerance.

### Timing protocol

The run used a single hardware thread on an Intel Xeon Gold 5118,
CPU 17 on MrCharlie, with sibling 41 reserved. The host was exclusive
from preflight through retrieval on December 27, 2026, 03:58:23–03:58:45
CST. Both threads were idle and aggregate idle time was 99.76% in the
two-second preflight. Warm-ups preceded each configuration, depth order
rotated and the first method alternated within each depth. Wall time
counts advancement including ADER setup. Grid allocation, initialization,
diagnostics and output are outside the timer. The ADER adapter uses
compile-time N and production IMEX uses runtime N.

All 3,264 completed timed trajectories matched the untimed final squared
norms to the report's 2e-11 relative tolerance. Every method and depth
was attempted. Rejected trajectories have no timing. The instability
at P4, p=2, z=1000 excludes its pair even on the completed equilibrium
wave. The raw per-run times in nanoseconds are retained for
[relaxation](relaxation/timings.csv) and [equilibrium](equilibrium/timings.csv).

## What is being compared

The [driver](../thermal.cpp) runs the production CPU
`radiation::PnDG<p>::exchange` and a [nonlinear implementation](../thermal.hpp)
of the experimental endpoint ADER algorithm. Angular degree N and DG/time
order p vary **independently** from 1 through 4. Both use the same Gauss
nodes, periodic slab, upwind P_N flux, steps and initial data. Only the
radiation transport and local material update are active. There is no
gas advection, opacity feedback, scattering, reduced speed of light,
limiter, multigroup coupling or GPU work in this test.

[Jiang (2021), equations 2–8](https://arxiv.org/abs/2102.02212) gives the
frame transformation underlying the production material exchange.
[Prior IMEX P_N work](https://arxiv.org/abs/2410.23650) treats nonlinear
gray transfer with a stiff source. [Dumbser, Enaux and Toro](https://www.sciencedirect.com/science/article/abs/pii/S0021999107005578)
use a local space-time DG predictor for stiff balance laws. I found no
directly matching published comparison of our two-endpoint Taylor predictor
with the moving-material slab equations.

### Model and initial data

Measure distance in box lengths, time in light crossings, energy in
$\rho c^2$ and gas momentum in $\rho c$. Write $U_0=E$, $U_1=F/c$,
$g$ for gas total energy, $b=v/c$ and $\theta=g-b^2/2$ for heat.
The temperature is proportional to $\theta$ at constant density.
Take $\kappa=\chi$ and define $M$ by
$(MU)_\ell=[\ell U_{\ell-1}+(\ell+1)U_{\ell+1}]/(2\ell+1)$,
with $U_{N+1}=0$. The same projected source at each degree is

$$
\partial_t U+M\partial_x U=\chi S, \qquad
S=\frac{B Y-U+b M U}{\sqrt{1-b^2}},\qquad
\partial_t(g,b)=-\chi(S_0,S_1),
$$

$$
B=.01(\theta/.04)^4,\qquad
Y_\ell=\frac{1}{2}\int_{-1}^1 P_\ell(\mu)
\frac{(1-b^2)^2}{(1-b\mu)^3}\,d\mu .
$$

With $X=\cos(2\pi x)$ and $W=\sin(2\pi x)$ the initial wave has
$E=.01(1-.24X)$, $U_1=.001W$, $b=.003W$ and
$\theta=.04(1+.06X+.03W)$. Higher moments start at $.0002X$ for even
indices and $.0002W$ for odd ones. Both temperature and velocity evolve.
A second wave starts in local thermal equilibrium with the same heat
profile, $b=0$, $E=B$ and vanishing higher moments. Radiation pressure
gradients subsequently generate flux and gas velocity. The first step
probes the initial relaxation and the final state probes
transport after that layer. The 32-cell grid uses
$c\Delta t/\Delta x=.6/(2p-1)$ through 0.075 light crossings. The
64-cell grid halves $\Delta t$ at **fixed opacity**. At fixed p we
sweep $z=\chi c\Delta t$ on the coarse grid. Equal z at different p
implies different physical opacity. At the homogeneous rest state the
linearized thermal relaxation depth is $2z$, the momentum depth is
$(1+.04/3)z$ and the higher moments have depth $z$.

### Endpoint implementation

The free CK expansion in forward time is the same as the one in
[LinearDecay](../../../include/implicit_ader.hpp). On the local spatial
polynomial $(DM)^p=0$ with $D=c\Delta t\partial_x$. Thus shifting
that free polynomial to $s=1-(t-t_n)/\Delta t$ satisfies the homogeneous
backward recurrence exactly. Adding its source-dependent remainder
gives the following compact system for the total coefficients.

$$
(j+1)V_{j+1}=D M V_j-z[S(V,g,b)]_j,\qquad
\sum_{j=0}^p V_j=U^n,\qquad
\bar U=\sum_{j=0}^{p-1}V_j/(j+1).
$$

The coefficients of total energy $g+E$ and total momentum $b+U_1$
follow directly from transport. The code convolves the full time
polynomials, including mixed transport/source terms, and projects the
small-velocity angular emission by its binomial series through $b^{\ell+12}$.
The benchmark rejects endpoint speeds at or above $.03c$. A fixed-point
iteration uses the diagonal rest-state rates only as a preconditioner.
Eliminating tails of the coefficient sums backwards avoids powers of
large z. The stopping criterion is an absolute Euclidean change below
$10^{-16}$ across the radiation coefficients in one cell, with a 64-pass
cap. The corrected solve shifts the right hand side by both face lifts
at once and holds predictor gradients fixed. All implicit iterations stay
within one cell. Scratch space is independent of the number of cells.
At p=1 the predictor supplies the locally relaxed trace, while first-order
IMEX transports the old state before exchange.

### Accuracy and stability checks

* The driver compares the source with `pnStageRate` at five velocities
  per N, the zero-opacity map with the existing ADER step at every N and p,
  and homogeneous first-order exchange with the production implicit stage.
* The [reference](../thermal_reference.py) uses Fourier collocation in
  space and five-stage Radau IIA in time. It integrates the emission
  directly by Gauss quadrature. The step shrinks to resolve the initial
  layer and then grows. We compare 25 and 37 spatial samples, 10 and 14
  angular nodes, and a halved time-step bound. Reference differences
  measure sensitivity to refinement and are not rigorous error bounds.
* The [analysis](../thermal.py) reconstructs the DG polynomial at eight
  independent Gauss points per cell. The joint error is its L² difference
  from the finer reference divided by the initial perturbation norm about
  uniform equilibrium. Weights are $2\ell+1$ for radiation moments, 1 for
  gas energy and 3 for gas momentum. Radiation energy and heat
  errors each use their own initial perturbation norm. The velocity
  error on both waves uses the initial velocity norm of the first wave.
* Diagnostic histories include every completed step on both grids.
  The independent equilibrium stability test differentiates the entire
  13-cell update at $(E,\theta,b)=(.01,.04,0)$ with centered impulses of
  $2\times10^{-6}$ and $10^{-6}$ in each DG and physical component.
  We sample the spectral radius at 129 angles from zero to $\pi$,
  flagging growth above $1+10^{-5}$. Conservation gives neutral modes.
  This scan and the finite-amplitude runs test particular states. They
  cannot establish unconditional nonlinear stability.

## Revision and verification

The 21 inputs for both numerical sweeps and timings are frozen at
`d013778202f74dab6076435c8b9741750d1bea2a`, based on `29e3b6a`.
The run used GCC 13.3 and NumPy 2.2.6 on MrCharlie. The executable
SHA-256 is `ac02bdc001324b37cd943401f590e48776e4d24e71b78439c1a563b7633a8948`.
The strict build includes the P0 and OPAL changes. Repeating both
initial conditions changed the earlier final normalized errors by at
most 1.83e-15, with the same accepted steps and growth classifications.

A subsequent arithmetic review introduced explicit fused multiply-add
in selected series, predictor and nonlinear solve operations. The
calculation order within sums is unchanged. For background see
[NVIDIA, Floating Point and IEEE 754, section 2](https://docs.nvidia.com/cuda/floating-point/index.html).
In a separate Sagan check with GCC 15.2, `-O1 -march=native -fno-fast-math
-ffp-contract=off`, the largest absolute difference over all finite sample
values was 1.17e-16 or less. Rejections matched, and repeating the revised
sample and slope runs reproduced the output byte for byte. Reported
wall times apply to the frozen build only.

After integrating the updated P_N flux, stage arithmetic and thermal
root, a separate strict Sagan check changed finite samples by at most
3.21e-16 relative to the revised predictor with the original production
arithmetic. All rejected steps were unchanged and the 512-step P4
IMEX flux gain was 9467.63420. Both waves, the slope replays and
the legacy study repeated byte for byte.

## Reproduction

From the repository root on a CPU with C++23 and NumPy, set the shell
variable `core` to a free CPU number for timing. The double stream is native-endian and local.

```bash
set -euo pipefail
dir=benchmark/implicit_ader
out=$(mktemp -d)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
git archive d013778202f74dab6076435c8b9741750d1bea2a -- \
    "$dir" include src/pn_slab.cpp src/pn_exchange.cpp src/constants.cpp | tar -xC "$out"
g++ -std=c++23 -O3 -march=native -fno-fast-math -ffp-contract=off -DNDEBUG \
    -I"$out/include" "$out/$dir/thermal.cpp" "$out"/src/{pn_slab,pn_exchange,constants}.cpp \
    -o "$out/thermal"
"$out/thermal" slope > "$out/slopes.csv"
for state in relaxation equilibrium; do
    mkdir "$out/$state"
    args=()
    if [[ $state == equilibrium ]]; then args=(equilibrium); fi
    "$out/thermal" sample "${args[@]}" | python3 -B "$out/$dir/thermal.py" "${args[@]}" > "$out/$state/accuracy.csv"
    taskset -c "$core" "$out/thermal" time "${args[@]}" > "$out/$state/raw.csv"
    python3 -B "$dir/thermal_report.py" --pack "$out/$state/raw.csv" "$out/$state/timings.csv"
done
python3 -B "$dir/thermal_report.py" "$out" "$out/thermal.html"
```

To regenerate the interactive plots from the checked-in data, use
`python3 -B benchmark/implicit_ader/thermal_report.py benchmark/implicit_ader/thermal thermal.html`.
