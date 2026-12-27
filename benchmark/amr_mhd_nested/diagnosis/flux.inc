// Diagnostic only. Exchange the induction part of two approximate Riemann
// fluxes evaluated at exactly the same traces. The driver selects the fluid.
auto fluxForTest = solveRiemannProblem(left, right, i, ch_);
auto const other = getOptions().hydro.mhdSolver == RiemannSolver::hlld
    ? RiemannSolver::hll : RiemannSolver::hlld;
auto const induction = solveRiemannProblem(left, right, i, ch_, other);
for (int d = 0; d < 3; ++d)
    fluxForTest[5 + d] = induction[5 + d];
return fluxForTest;
