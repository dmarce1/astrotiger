# Two-endpoint Taylor ADER

[Step](../../include/implicit_ader.hpp) is an experimental 1D Gauss–Legendre DG
predictor and periodic conservative update. It uses the same angular fluxes as
the [linear P1 pulse](../../include/radiation_problems.hpp) and the
[arbitrary-degree slab scheme](../../include/pn_slab.hpp). The production
radiation driver uses IMEX Runge–Kutta. This study assumes a linear physical
and numerical flux so that the flux of the time average equals the average
flux.

See the [matched ADER versus IMEX RK stiffness study](stiffness/README.md)
for P1 through P4 accuracy, fully discrete stability, the growing
second-order P4 slope and paired single-core timings.

## MrCharlie comparison

GCC 13.3, Release, revision `5ceb41b`. The [endpoint measurements](mrcharlie_endpoint.txt)
give these observed orders from 192 to 384 cells. The largest relative
energy drift in the 20 smooth runs was $4.25\times10^{-16}$.

| Order | P1 energy | P1 flux | Quadratic loss |
| ---: | ---: | ---: | ---: |
| 1 | 0.9413 | 0.9344 | 0.9937 |
| 2 | 2.0004 | 1.9977 | 1.9981 |
| 3 | 3.0012 | 3.0028 | 2.9989 |
| 4 | 3.9994 | 3.9994 | 3.9997 |

Normalized energy transfer at $\chi h=10$ for a linear flux gradient
improved at every order. The exact value is 0.09999546.

| Order | Forward mixed terms | Endpoint mixed terms | IMEX RK |
| ---: | ---: | ---: | ---: |
| 2 | −4 | 0.09836066 | 0.12035522 |
| 3 | 12.66667 | 0.09956076 | 0.11279610 |
| 4 | −29 | 0.09984480 | 0.08634300 |

All 28 original periodic P1 cases and the 21 additional fourth-order P2–P4
cases ran the full 128 steps. The largest sampled norm ratio was 1.0000001033,
for second order with zero scattering. At $\chi h=100$ the P1 order-three
and order-four ratios ended at 0.999763 and 0.999879. The original split
hit the growth cutoff in 18 and 7 steps. No unconditional stability or
diffusion-limit accuracy follows from this check. In particular, the
first-order upwind method still dissipates the wave strongly at large depth.

The [separate production refinement](../results/pn_fourier_mrcharlie.txt) uses a Fourier mode
of the continuum Legendre system, 32 and 64 cells, and the IMEX solver.
It covers all combinations of angular degrees 1, 2, 3, 4, 7 and DG orders
1 through 4. The fourth-order rates ranged from 3.930 to 4.070.

## Which terms are implicit?

Write $h=\Delta t$, $t=(t_{\rm physical}-t_n)/h$, $D=h\partial_x$,
$A=-F D$ for constant flux matrix $F$, and $B=hS$ for a local source.
There are $p$ spatial nodes and the polynomial degree is $p-1$.
The source-free Cauchy–Kovalevskaya (CK) polynomial is built from the old state.

$$
W(t)=\sum_{m=0}^{p-1}\frac{t^m}{m!}A^m u^n.
$$

Write the full solution in backward time $s=1-t$ as
$V(s)=W(1-s)+R(s)$, with $R(s)=\sum_{j=0}^p R_j s^j$.
All terms containing a source, including spatial derivatives of the source,
enter the endpoint correction. Its equations are

$$
(j+1)R_{j+1}=-A R_j-[B(V)]_j,\qquad
\sum_{j=0}^{p} R_j=0 .
$$

Here $[\,]_j$ extracts the coefficient of $s^j$. The second equation enforces
the initial state. The unknown is $R_0$, giving the local endpoint $U=W(1)+R_0$.
For example, with a linear source the second derivative contains $A B V$ and
$B A V$ in addition to $A^2V$ and $B^2V$. Both mixed products are generated
at the new endpoint. The calculation avoids reversing signs on selected
terms of an old-endpoint Taylor series.

The local derivative lowers polynomial degree, so $A^p=0$. Consequently
$W$ is exact for this cell's source-free transport and the split is algebraically
equivalent to an unsplit backward Taylor equation for $V$. This identity
requires the linear, constant-coefficient **cell** operator. It does not apply
to a global DG residual containing numerical face fluxes.

[Montecinos, Eqs. 10–11](https://arxiv.org/pdf/2010.10659#page=6) uses
implicit CK derivatives and discusses how to evolve spatial derivatives.
[Jackson, Eqs. 31–34](https://arxiv.org/pdf/1611.09153#page=5) proves
nilpotence of the ADER polynomial derivative. We found no direct precedent
for this particular split and face correction.

### Linear scattering

For $B(V)=-ZV$, $Z$ is diagonal, zero on energy and $z=\chi h$ on the other
moments. The solver constructs small coefficient matrices for the endpoint
and average once per step. It expands each in powers of $D$, whose coefficients
are triangular in derivative order. If $W_m=(-F)^m/m!$ then

$$
(j+1)R_{m,j+1} =
 F R_{m-1,j} + Z \left[R_{m,j}+(-1)^j {m\choose j} W_m\right].
$$

The missing $m=-1$ term vanishes. For each component, the homogeneous
solution of this recurrence is proportional to $z^j/j!$. Add a multiple
of this sequence to the particular solution so its sum over $j$ vanishes.
For $z>p$ the implementation works downward in $j$ to avoid large powers
and cancellation. The matrices are reused for every cell. No global
iteration or intercell derivative is needed.

### Quadratic loss

For $u_t+u_x=-\chi u^2$ the [nonlinear predictor](quadratic.hpp) uses
$-[B(V)]_j=z\sum_{k=0}^j V_k V_{j-k}$ at each Gauss node. Newton's method
differentiates the correction recurrence with respect to the $p$ nodal
values of $R_0$ and solves a $p\times p$ system per cell. This experiment
uses smooth positive data.

### Faces and conservative update

Both predictors return the endpoint and a time average through degree $p-1$.

$$
\overline V=\int_0^1 W(t)\,dt+\sum_{j=0}^{p-1}\frac{R_j}{j+1}.
$$

Only the two predicted traces enter each shared Riemann problem. The
corrector freezes the mixed contribution from the predictor and changes
the pure reaction equation by the face lift. For scattering it scales
the lift by $1/P_p(z)$, with $P_p(z)=\sum_{k=0}^p z^k/k!$ here denoting the
Taylor denominator. The energy lift is unscaled. For quadratic loss it
solves $g(U_{\rm corrected})-g(U)=\mathrm{lift}$ with
$g(x)=\sum_{j=0}^p z^j x^{j+1}$. Each solve remains local.

## Checks

* The [study](study.cpp) compares endpoint values and traces to an independently
  assembled backward CK recurrence, including nonuniform data in every moment
  and the nonlinear scalar case. It checks translation, uniform damping, a
  periodic seam, stationary linear balance and a quadratic flux profile.
* Smooth refinements use $[0,1]$, $t_{\rm end}=0.2$,
  $h/\Delta x=0.6/(2p-1)$, eight independent quadrature points per cell
  and no limiter. The [Gaussian pulse](../../src/gaussian_pulse.cpp) solves
  $E_t=-F_x,\ F_t=-E_x/3-5F$. For quadratic loss with $\chi=3$ the exact
  solution is $a(x-t)/(1+3t\,a(x-t))$ with $a(x)=1+0.2\sin(2\pi x)$.
* For constant initial $E$ and $F=x$, the energy change divided by $-h$
  is $(1-e^{-z})/z$. The predicted value is $L=(1-1/P_p(z))/z$.
  For $E=1+x^2/2$ and $F=0$ the change divided by $h^2/3$ is
  $(z-1+e^{-z})/z^2$ and the predicted value is $(1-L)/z$.
  The IMEX columns use the [project RK coefficients](../../include/imex_runge_kutta.hpp).
* The repeated-step test starts from a cosine energy perturbation with
  zero higher moments on 32 periodic cells. The norm is the square root
  of the integral of $\sum_l(2l+1)u_l^2$. The original P1 test uses
  $(F,E)$ storage. The additional P2–P4 runs use Legendre moments.
  A finite sweep can expose growing modes but cannot prove stability.

## Earlier split

The [original measurements](mrcharlie.txt) were made with code at
`3d31e82`. That scheme expanded the complete transport integral at
the old endpoint, including $T'S$, and supplied lagged transport to the
implicit source derivative. See [Theodosiou, Schütz and Seal, Eqs. 9–10](https://www.uhasselt.be/media/0tsjcs4d/up2301.pdf#page=5).
It converged on smooth tests, but the normalized affine transfer at $z=10$
was $-4,12.6667,-29$ for orders 2–4. At $z=30$ orders 3 and 4 reached
a norm ratio of $10^6$ at steps 119 and 19. At $z=100$ they reached
the cutoff at steps 18 and 7.

## Reproduction

From the project root on the test host, build the CMake target
`implicit_ader_study` and run `ctest --test-dir build -R Ader.ImplicitEndpoint`.
The standalone equivalent is

~~~sh
g++ -std=c++23 -O2 -Wall -Wextra -Wpedantic -Iinclude \
    benchmark/implicit_ader/study.cpp src/gaussian_pulse.cpp src/pn_slab.cpp -o /tmp/implicit_ader_study
/tmp/implicit_ader_study
~~~
