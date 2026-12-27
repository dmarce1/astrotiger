# Two-endpoint Taylor ADER

[Step](../../include/implicit_ader.hpp) is a standalone experiment in 1D
Gauss–Legendre nodal DG. It uses the project's [P1 state and upwind
flux](../../include/radiation_problems.hpp) and [DG operators](../../include/dg/dg_nodal.hpp).
The production ADER and IMEX drivers are unchanged.

## What is implicit?

Write $u_t=T(u)+S(u)$, $T=-\partial_x f$, and $h=\Delta t$.
The transport integral uses a Taylor expansion at the start of the step.
The source integral uses one at the end. To second order the local equation is

$$
U=u^n+hT_n+\tfrac12h^2 T'_n(T_n+S_n)
  +h S(U)-\tfrac12h^2 S'(U)[T_n+S(U)].
$$

The exact derivative of the source would use $T(U)$ inside the brackets.
We supply transport from the old endpoint to keep the solve pointwise.
This is the split in [Theodosiou, Schütz and Seal, Eqs. 9–10](https://www.uhasselt.be/media/0tsjcs4d/up2301.pdf#page=5).
[Schütz and Seal, Eq. 48](https://arxiv.org/pdf/2001.08268#page=13) give the
two-endpoint predictor with the full derivative. [Montecinos and Balsara,
Sect. 3](https://arxiv.org/pdf/1907.08872#page=5) study implicit Taylor
predictors with Cauchy–Kovalevskaya (CK) derivatives for balance laws.
I found no direct precedent for this particular higher-order shift in the
one-step DG update. The higher-order formulas below are experimental.

## Order N

Use $N$ Gauss points per cell and degree $N-1$ in space. In forward time
$r=(t-t_n)/h$, write $q=\sum_{k=0}^{N-1}q_k r^k$. The coefficients include
the factorials. With $[\,]_k$ denoting coefficient extraction and $D$
the strong derivative on $[-1,1]$, CK gives

$$
q_0=u^n,\qquad A_k=-\frac{2h}{\Delta x}D[f(q)]_k,\qquad
q_{k+1}=\frac{A_k+h[S(q)]_k}{k+1}.
$$

Retaining $S$ here accounts for the effect of relaxation on the transport
derivatives. Only the transport contributions $A_k/(k+1)$ enter the
explicit update $b$. The uniform periodic driver adds the two DG face
corrections to $b$ before solving the source. It uses one shared flux per
face. Both test problems have linear physical and numerical fluxes, so
evaluating them on $\sum_k q_k/(k+1)$ integrates the forward polynomial
exactly. Nonlinear fluxes would need their own Taylor coefficients and
time-integrated Riemann fluxes. The driver streams cells in place with
constant scratch as the mesh grows.

For backward time $s=1-r$ shift the **known** transport polynomial. At a
source node with $v_0=U$ unknown, compute

$$
\widehat A_j=(-1)^j\sum_{k=j}^{N-2}\binom{k}{j}A_k,\qquad
v_{j+1}=-\frac{\widehat A_j+h[S(v)]_j}{j+1},\qquad
U=b+h\sum_{j=0}^{N-1}\frac{[S(v)]_j}{j+1}.
$$

Here $j=0,\dots,N-2$ in the first two expressions. The last transport
coefficient $A_{N-1}$ enters $b$. At fixed rates and bounded smooth
derivatives its contribution through a source derivative is $O(h^{N+1})$
and is dropped. This estimate is not uniform in stiffness.

For $S=-\chi u$ the code eliminates $v_1,\ldots,v_{N-1}$ into weights
computed once for $z=\chi h$. With zero transport the damping is
$1/\sum_{j=0}^N z^j/j!$. At order three the full scalar solve is

$$
U=\frac{b+(z/2+z^2/6) A_0+(z/3+z^2/6) A_1}
        {1+z+z^2/2+z^3/6}.
$$

For [quadratic loss](quadratic.hpp) the source coefficient is
$-\chi\sum_{i=0}^j v_i v_{j-i}$. Newton's method differentiates the
backward recurrence with respect to $U$ and starts at the positive
backward Euler root. No neighbor or spatial derivative of an unknown
appears in either solve.

## Reproduction

Run from the repository root on a test host. The [study](study.cpp) has
no HPX or device dependency.

~~~sh
g++ -std=c++23 -O2 -Wall -Wextra -Wpedantic -Iinclude \
    benchmark/implicit_ader/study.cpp src/gaussian_pulse.cpp -o /tmp/implicit_ader_study
/tmp/implicit_ader_study
~~~

The first table reports absolute $L^2$ errors on $[0,1]$ at $t=0.2$ with
eight independent quadrature points per cell, $\Delta t/\Delta x=0.6/(2N-1)$,
and no limiter. A zero rate on the first grid means no coarser comparison.

* For $E_t=-F_x,\ F_t=-E_x/3-5F$ the [Gaussian pulse](../../src/gaussian_pulse.cpp)
  has a Fourier solution. The code stores $(F,E)$ and the reference returns
  $(E,F)$. Energy drift compares the integral of $E$ with its initial discrete value.
* For $u_t+u_x=-3u^2$ the initial profile is $a(x)=1+0.2\sin(2\pi x)$.
  The exact solution is $a(x-t)/(1+3t\,a(x-t))$.

Local tests also check translation of a polynomial characteristic,
uniform damping, the single-cell periodic seam, a stationary linear profile
and a time-dependent third-order forcing coefficient.

## Stiff limits

The two local response tables include the project's [IMEX RK
coefficients](../../include/imex_runge_kutta.hpp) applied to the same
invariant polynomial subspaces. These are time integration controls.

* With initially constant $E$ and $F=x$, the exact energy change divided
  by $-h$ is $(1-e^{-z})/z$. The explicit CK result is
  $\sum_{k=0}^{N-1}(-z)^k/(k+1)!$. At order two it reverses sign for $z>2$.
* With $F=0$ and $E=1+x^2/2$, the exact change divided by $h^2/3$ is
  $(z-1+e^{-z})/z^2$. The third-order response is $1/2-z/6$, which
  reverses sign for $z>3$. Fourth order adds $z^2/24$.

The final table exercises the full face-coupled periodic update, starting
with a cosine perturbation in $E$, zero $F$ and 32 cells. It reports the
peak and final ratios of $\sqrt{\int(E^2+3F^2)\,dx}$ to the initial norm,
stopping after 128 steps or at a ratio of at least $10^6$. The continuum
squared norm has derivative $-6\chi\int F^2\,dx$. This finite test can
expose growth but cannot establish a stability region.
