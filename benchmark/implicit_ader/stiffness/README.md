# Endpoint ADER and IMEX RK for stiff P_N scattering

[Accuracy and stability](accuracy.csv) · [Growing-mode replay](replay.csv) · [Raw timings](timings.csv)

## Accuracy versus stiffness

The two methods behave differently during the initial relaxation even
when their later energy profiles look almost identical. The table shows
fourth-order results across P1–P4. First-step errors use an initial flux,
while final errors use a separate initially isotropic wave.

| $\chi h$ | ADER first step | IMEX first step | ADER final × 10⁹ | IMEX final × 10⁹ |
| ---: | ---: | ---: | ---: | ---: |
| 0 | 1.78–1.82e−9 | 1.90–1.91e−9 | 1.33–1.52 | 1.51–1.74 |
| 0.01 | 1.77–1.81e−9 | 1.89–1.90e−9 | 1.35–1.45 | 1.42–1.64 |
| 0.1 | 6.76e−8 | 7.70–7.74e−9 | 1.53–1.56 | 1.44–1.61 |
| 1 | 1.35e−3 | 3.33e−4 | 1.94–2.01 | 1.48–1.56 |
| 3 | 1.13e−2 | 1.61e−2 | 2.00–2.03 | 1.66–1.72 |
| 10 | 1.51e−3 | 1.37e−1 | 1.90–1.91 | 1.78–1.81 |
| 30 | 2.58e−5 | 1.58e−1 | 1.55 | 1.52–1.53 |
| 100 | 2.31e−7 | 7.57e−2 | 1.23 | 1.23 |
| 1000 | 1.15e−9 | 9.14e−3 | 1.15 | 1.15 |

For orders two through four the first step favored IMEX at $z=1$
and ADER at every sampled $z\ge 3$. At fourth order and $z=10$ the
uniform flux factors were 0.001552 for ADER and 0.1366 for IMEX,
compared with $e^{-10}=0.0000454$. This accounts for most of the
first-step difference. At $z=1000$ the fourth-order ADER first-step
error has reached the spatial interpolation error.

At $z=1000$, both first-order methods dissipated **1070–1435 times**
the physical loss of the energy mode. A small change in energy alone
can hide this error. Both fourth-order calculations reproduced that loss
within a fractional error of $10^{-8}$ over this sweep. The observed
128-to-256-cell order varied with stiffness. In particular both
fourth-order methods fell to about 3.6 at $z=100$.

## Stability

At the nominal step, the scan found no spectral growth in 144 ADER cases
and found one growing IMEX case among 144. ADER did permit transient growth.
The largest one-step norm gain was 1.151 at P4, fourth order, zero opacity.
The largest 128-step ADER gain was 1.000024 or less. The IMEX result
in the unstable case was 14.71 after 128 steps.

The table gives the largest **sampled** contiguous timestep multiplier
that passed for every one of the nine opacities, starting at 0.5×. A
larger value means more timestep margin in this test. For example, P4
at fourth order was unstable for ADER at 1.5× with zero opacity, while
IMEX passed at 2× for every tested opacity. The second-order P4 IMEX
entry of 0.5× reflects the coarse scan. The replay below resolves the
problem near 1×.

| Degree | ADER 1 | IMEX 1 | ADER 2 | IMEX 2 | ADER 3 | IMEX 3 | ADER 4 | IMEX 4 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| P1 | 2 | 2 | 2 | 1.5 | 2 | 3 | 2 | 3 |
| P2 | 2 | 2 | 2 | 1 | 1.5 | 3 | 1.5 | 3 |
| P3 | 1.5 | 1.5 | 1.5 | 1 | 1.5 | 2 | 1.25 | 2 |
| P4 | 1.5 | 1.5 | 1.5 | 0.5 | 1.5 | 2 | 1.25 | 2 |

### Why second-order IMEX grows for P4

At zero cell-to-cell phase, a linear slope repeated in every cell is
a separate DG mode. The [replay](../replay.cpp) uses opposite values
of $u_1$ at the two Gauss points and zero in all other moments. The
periodic one-cell problem is exactly this mode. At $z=1000$, IMEX
amplified its initial norm by 35,783 in 512 steps. ADER damped it to
roundoff. At fixed opacity, a step of 0.97 times nominal damped the
mode, and 0.98 times nominal still gave growth.

Here is a scalar check derived from the [actual coefficients](../../../include/imex_runge_kutta.hpp).
The DG trace jump is twice the slope, and the inverse modal mass gives
a factor of three. The slope sees the transport increment $-6\nu |A|$
with $\nu=h/\Delta x$. Since $|A|$ preserves parity, the odd angular
subspace sees uniform drag $-z$. For a speed $\mu>0$, put $b=\sqrt{2}/4$,
$\gamma=1-1/\sqrt{2}$, $a=(3+2\sqrt{2})/6$ and $D=6\nu\mu$. The two
nontrivial stages and final amplification are

$$
Y_1=\frac{1-2\gamma D-\gamma z}{1+\gamma z},\qquad
Y_2=\frac{1-D(1-a+aY_1)-bz(1+Y_1)}{1+\gamma z},
$$

$$
R=Y_2-D[(b-1+a)+(b-a)Y_1+\gamma Y_2].
$$

Thus $R\to-4\sqrt{2}\nu\mu$ as $z\to\infty$. At $\nu=0.2$ the
largest speed of P4, $\mu=0.90617984594$, gives $R\to-1.02522546$.
The crossing $R=-1$ is at $z=155.98169$. At $z=1000$ the predicted
$|R|=1.021226895$ agrees with the last-step ratio of the direct replay.
The largest P3 speed gives $|R|\to0.974265$, below one. The P4
stiff-limit bound for this mode alone is $\nu\le0.195079$. This is
a necessary condition for stability in that limit. Other modes may
impose tighter limits. The benchmark leaves production timesteps unchanged.

## Measurement protocol

The [C++ driver](../compare.cpp) calls `Step<p, Moments<N>>::advance` and
`PnDG<p>::scatter` directly, even at P1. This avoids a change of flux or
moment convention at the lowest angular degree. Both paths use the same
periodic slab, Legendre characteristic upwinding, Gauss nodes, speed 1
and no limiter. The source is $S_0=0$, $S_l=-\chi u_l$ for $l>0$.
Each of the 16 combinations of angular degree $N=1,\ldots,4$ and spatial
and temporal order $p=1,\ldots,4$ is run for nine values of $z=\chi h$.

### Accuracy

On 128 cells over $[0,1]$, $h/\Delta x=0.6/(2p-1)$ and $T=0.15$.
At each $p$ we increase $\chi$ holding $h$ fixed. Different orders have
different $\chi$ at the same $z$. The refinement check halves $h$ and
$\Delta x$ at fixed $\chi$ and $T$. We use an energy perturbation
$u_0=\cos(2\pi x)$ with zero higher moments. A separate first-step test
adds $u_1=\sin(2\pi x)/\sqrt{3}$ to excite the fast relaxation mode.

The [reference](../compare.py) is the continuum P_N Fourier solution for
the same angular degree. It exponentiates $-2\pi i A t-\chi t\,\mathrm{diag}(0,1,\ldots,1)$
by scaling and squaring in extended precision. The entries of $A$ come
directly from the Legendre recurrence. The P1 mode is checked separately
against the damped telegraph equation. This measures space and time
discretization error, excluding the angular truncation error relative to
the full transfer equation.

Eight-point Gauss quadrature in each cell integrates the reconstructed
error. We report

$$
e = \frac{\left(\sum_{\ell=0}^N (2\ell+1)
\|u_{\ell,h} - u_{\ell,\mathrm{exact}}\|_{L^2}^2\right)^{1/2}}
{\|u_0(0)\|_{L^2}} .
$$

The energy and flux columns use the same denominator without angular
weights. The decay ratio is the fractional loss of the numerical
cosine amplitude divided by the fractional loss of the exact amplitude.
Each amplitude is normalized by its own initial projection. A value of
one is exact, zero is a frozen wave and values above one indicate excess
damping. This metric is especially informative when the true change in
energy is small.

### Stability

Following the Fourier approach used for stiff transport by
[Peng and Li](https://arxiv.org/abs/2006.07497), we compute the complete
amplification matrix for every angular and spatial component. The schemes
in that paper differ from these. We found no published comparison of this
endpoint correction and the AstroTiger IMEX tables.

Each column of the real stencil is measured by stepping a unit impulse
on 13 cells, enough for the six-stage RK stencil. The 13 blocks reconstruct
the first step on the 128-cell mixed wave as a cross-check. For each
$\theta$ we form $G(\theta)=\sum_{j=-6}^6 K_j e^{-ij\theta}$.
The scan includes 257 angles from zero to $\pi$. The conserved mean
has eigenvalue 1. We flag spectral growth if the largest eigenvalue
modulus exceeds $1+10^{-10}$. The one-step and 128-step gains are
the largest singular values of $G$ and $G^{128}$ across the scan, in the
DG quadrature norm with the same angular weights as the error. These
can exceed one even when eigenvalues alone predict no growth.

The additional step-size probes at 0.5, 1.25, 1.5, 2, 3 and 4 times
the nominal step use 65 angles. Both $z$ and $h/\Delta x$ are multiplied
by the same factor to preserve the physical medium. These samples can
miss narrow unstable bands. They do not locate a continuous CFL boundary.

### Runtime

Each run advances the same 128-cell state to $T=0.15$. The benchmark
uses one untimed warm-up per method and configuration $(N,p)$ and rotates
the order of the depths over eight paired repeats. At each depth the
method that runs first alternates. Grid and stage allocations, initial
conditions, diagnostics and I/O are outside the timer. One ADER map setup
per run is included and reused for a constant timestep and opacity.
Time per cell-step is the wall time divided by 128 and the step count.
Speedup is the median of the eight paired IMEX/ADER time ratios. The
interactive report verifies the timed checksums against the accuracy runs.

These are costs for the existing implementations. The ADER adapter fixes
angular degree at compile time while the production IMEX path takes it
at runtime. Neither uses gas coupling, variable opacity, MPI calls or GPUs.

## Reproduction

Run from the repository root. A C++23 compiler and NumPy are sufficient.
Use a single idle core for timing. Set the core number for the test host.

```sh
set -euo pipefail
dir=benchmark/implicit_ader
out=$(mktemp -d)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
flags=(-std=c++23 -O3 -march=native -DNDEBUG -Iinclude)
g++ "${flags[@]}" "$dir/compare.cpp" src/pn_slab.cpp -o "$out/compare"
g++ "${flags[@]}" "$dir/replay.cpp" src/pn_slab.cpp -o "$out/replay"
"$out/compare" sample | python3 "$dir/compare.py" > "$out/accuracy.csv"
"$out/replay" > "$out/replay.csv"
taskset -c 18 "$out/compare" time > "$out/raw.csv"
python3 "$dir/report.py" --pack "$out/raw.csv" "$out/timings.csv"
python3 "$dir/report.py" "$out" "$out/comparison.html"
```

To review the recorded data without rerunning the solver, use
`python3 benchmark/implicit_ader/report.py benchmark/implicit_ader/stiffness comparison.html`.
The sample stream uses native-endian doubles for a local pipe between
the driver and analyzer. No external reference simulation is needed.
