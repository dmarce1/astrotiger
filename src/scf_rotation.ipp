// Rotation-law update and independent mass-flux checks in Iteration.
void rotation(int s) {
    auto& a = model.star[s];
    auto const& law = a.eos.mesa->spin();
    auto flow = std::make_shared<Flow>(p.binary ? center[s] : 0, h);
    double const jUnit = std::sqrt(G * target[s] * seedRadius(s));
    a.referenceSpin = gasTarget()[s] * jUnit * law.mean;
    a.unresolvedSpin = target[s] * jUnit * law.excised;
    auto const columns = [&](auto visit) {
        for (int i = 0; i < end; ++i) {
            if (side(i) != s)
                continue;
            for (int j = m; j < n; ++j) {
                double slice = 0;
                for (int k = m; k < n; ++k)
                    slice += model.density[cell(i, j, k)];
                visit(x(i) - flow->origin, x(j), slice);
            }
        }
    };
    if (!p.binary)
        flow->update(law, jUnit, n, columns);
    else {
        auto const cellsOfStar = [&](auto visit) {
            for (int i = 0; i < n; ++i) {
                if (side(i) != s)
                    continue;
                for (int j = m; j < n; ++j) {
                    if (!model.density[cell(i, j, m)])
                        break;
                    for (int k = m; k < n; ++k) {
                        double const d = model.density[cell(i, j, k)];
                        if (!d)
                            break;
                        visit(x(i) - flow->origin, x(j), x(k), d);
                    }
                }
            }
        };
        flow->detached(
            law, jUnit, n, columns, cellsOfStar, model.omega, seedRadius(s), a.flow.get());
        a.forceError = flow->forceError * square(seedRadius(s)) / (G * target[s]);
    }
    a.flow = std::move(flow);
}

void checkFlow(int s) {
    auto& a = model.star[s];
    if (!a.flow || !p.binary)
        return;
    // Integrated L1 divergence on the returned gas, including vacuum.
    // Include the whole half-width around L1 for each lobe independently.
    auto const flux = [&](int i, int j, int k, int d) {
        if (i < 0 || i >= n || j == n || k == n || side(i) != s)
            return 0.;
        double const rho = model.density[cell(i, j, k)];
        if (!rho)
            return 0.;
        return rho * a.flow->relative(x(i), x(j), x(k), model.omega)[d];
    };
    double sum = 0;
    for (int i = 0; i < n; ++i) {
        if (side(i) == s && model.density[cell(i, m, m)] && std::abs(x(i) - model.l1.x) < h)
            throw std::runtime_error("Rotating MESA model requires a resolved detached gap at L1");
        for (int j = m; j < n; ++j)
            for (int k = m; k < n; ++k) {
                double const d = flux(i + 1, j, k, 0) - flux(i - 1, j, k, 0) +
                    flux(i, j + 1, k, 1) - flux(i, j - 1, k, 1) + flux(i, j, k + 1, 2) -
                    flux(i, j, k - 1, 2);
                sum += std::abs(d);
            }
    }
    double const r = seedRadius(s);
    a.fluxError = sum * volume / (2 * h * gasTarget()[s]) * std::sqrt(r * r * r / (G * target[s]));
    if (!(a.fluxError <= p.flowTolerance && a.forceError <= p.flowTolerance)) {
        std::ostringstream msg;
        msg << "Insufficient detached SCF flow resolution for star " << s + 1
            << ", force = " << a.forceError << ", divergence = " << a.fluxError;
        throw std::runtime_error(msg.str());
    }
}
