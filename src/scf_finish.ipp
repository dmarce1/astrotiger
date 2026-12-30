// Final gas sampling and orbital diagnostics for Iteration in scf.cpp.
void finish(Pair scale, std::span<double const> trial, Vec const& u) {
    for (int s = 0; s < count; ++s) {
        auto& e = model.star[s].eos;
        e.amplitude = scale[s];
        e.envelopeDensity *= scale[s];
        e.coreDensity *= scale[s];
    }
    Measure totals, cores;
    double correction = 0;
    Pair force{};
    for (int i = 0; i < end; ++i) {
        int const s = side(i);
        auto const& e = model.star[s].eos;
        double const a = factor(i, scale);
        if (p.contact && x(i) >= center[0] && x(i) <= center[1] && !trial[cell(i, m, m)])
            throw std::runtime_error("SCF neck unresolved, increase grid width or contact");
        double slice = 0, core = 0;
        for (int j = m; j < n; ++j) {
            auto const row = gravity.potentialRow(i, j);
            double const v2 = square(model.omega) * (square(x(i) - model.axis) + square(x(j)));
            for (int k = m; k < n; ++k) {
                auto const l = cell(i, j, k);
                double const rho = trial[l] * a;
                model.density[l] = rho;
                if (!rho)
                    continue;
                double const dm = rho * volume;
                slice += dm;
                model.binding += .5 * dm * row[k];
                if (particles) {
                    for (int t = 0; t < 2; ++t) {
                        auto const& pt = model.star[t].particle;
                        if (!pt.mass)
                            continue;
                        double const dx = x(i) - pt.x;
                        double const r2 = dx * dx + square(x(j)) + square(x(k));
                        double const r = std::sqrt(r2);
                        double const energy = dm * pt.potential(r, G);
                        double const w = -G * dm * pt.enclosedMass(r) / r;
                        model.binding += energy;
                        correction += w - energy;
                        if (p.binary)
                            force[t] -= w * dx / r2;
                    }
                }
                auto& component = model.star[s];
                if (auto const& flow = component.flow) {
                    auto const u = flow->relative(x(i), x(j), x(k), model.omega);
                    double const vx = u[0] - model.omega * x(j),
                                 vy = u[1] + model.omega * (x(i) - model.axis);
                    model.kinetic += .5 * dm * (vx * vx + vy * vy + u[2] * u[2]);
                    double const dx = x(i) - flow->origin;
                    component.spin += dm * (dx * (u[1] + model.omega * dx) - x(j) * vx);
                } else
                    model.kinetic += .5 * dm * v2;
                auto const pr = profile(u, i, j, k, e);
                double const H = u[index(i, j, k)] * unit();
                bool const isCore = e.coreIndex && H > e.interfaceH;
                if (isCore)
                    core += dm;
                double const pressure = pr.averaged ?
                    (e.mesa ? pr.mesaMean(e, true) : a * pr.moment(e.index + 1) / (e.index + 1)) :
                    e.pressure(rho);
                model.pressureIntegral += volume * pressure;
                if (pr.averaged)
                    model.averages.push_back({l, H, pressure});
            }
        }
        totals.add(slice, split(i));
        cores.add(core, split(i));
    }
    for (int s = 0; s < count; ++s) {
        auto& a = model.star[s];
        a.mass = totals.sum[s] + a.particle.mass;
        a.center = totals.moment[s] + a.particle.mass * a.particle.x;
        a.coreMass = cores.sum[s] + a.particle.mass;
    }
    if (p.freeMassRatio) {
        int peaks = 0;
        for (int i = 1; i < n - 1; ++i) {
            auto const idx = cell(i, m, m);
            auto const step = std::size_t(n) * n;
            if (model.density[idx] > model.density[idx - step] &&
                model.density[idx] >= model.density[idx + step])
                ++peaks;
        }
        if (peaks != 2)
            throw std::runtime_error("SCF contact needs two resolved density maxima");
    }
    model.reflectedX = mirror;
    reflect(model.density);
    if (!p.binary) {
        model.star[0].center = 0;
        // A surface root beyond the corotation barrier would cut
        // off an unbound equatorial layer.
        double const slope = (singlePotential(size + .5 * h) - singlePotential(size - .5 * h)) / h;
        if (!(slope > square(model.velocity(size, 0)[1]) / size))
            throw std::runtime_error("SCF star exceeds the mass-shedding limit");
    } else if (mirror) {
        model.star[1] = model.star[0];
        model.star[1].center *= -1;
        model.star[1].particle.x *= -1;
        force = {force[0] - force[1], force[1] - force[0]};
        correction *= 2;
        model.binding *= 2;
        model.kinetic *= 2;
        model.pressureIntegral *= 2;
    }
    for (int s = 0; s < (p.binary ? 2 : 1); ++s) {
        auto& a = model.star[s];
        if (!positive(a.mass))
            throw std::runtime_error("Invalid SCF component mass");
        a.center /= a.mass;
        checkFlow(s);
        if (a.eos.coreIndex && !(a.coreMass > 0 && a.coreMass < a.mass))
            throw std::runtime_error("SCF core or envelope is unresolved");
    }
    if (particles && p.binary) {
        // The support radii are smaller than the separation.
        auto const &left = model.star[0].particle, &right = model.star[1].particle;
        model.binding -= G * left.mass * right.mass / size;
        for (int s = 0; s < 2; ++s) {
            auto& pt = model.star[s].particle;
            if (!pt.mass)
                continue;
            double const arm = pt.x - model.axis;
            model.kinetic += .5 * pt.mass * square(model.omega * arm);
            pt.acceleration = force[s] / pt.mass + square(model.omega) * arm +
                (s ? -left.mass : right.mass) * G / square(size);
        }
    }
    model.virial = model.binding + correction;
    if (!positive(-model.virial) || !positive(-model.binding) || !positive(model.pressureIntegral))
        throw std::runtime_error("Invalid SCF binding energy or integrated pressure");
    model.virialError =
        std::abs((2 * model.kinetic + 3 * model.pressureIntegral + model.virial) / model.virial);
}
