// Compare the reversed caller's channels in their original order with
// the opposite input slots in the forward run. All reductions are local
// except the four error maxima and the existing collective error check.
double difference(Links const &links, Run const &run, Run const &forward, Order order,
    char const *phase, bool exact) {
    std::array<double, 4> error{};
    Links::checked([&] {
        auto const compare = [&](int field, double a, double b) {
            if (exact) same(a, b);
            require(std::isfinite(a - b), "Nonfinite bin permutation");
            error[field] = std::max(error[field], std::abs(a - b));
        };
        same(run.time(), forward.time());
        require(run.steps() == forward.steps() && run.pending() == forward.pending() &&
            run.changes() == forward.changes() && run.gasChanges() == forward.gasChanges(),
            "Different permutation schedule");
        auto const &cfg = run.parameters();
        auto const &ref = forward.parameters();
        auto const grain = [](dust::DustParameters const &params, std::size_t i) -> dust::Grain const & {
            return i ? params.additionalGrains.front() : params.grain;
        };
        for (std::size_t i : {0, 1}) {
            auto const &u = grain(cfg, order.slot(i));
            auto const &v = grain(ref, i ^ 1);
            same(u.radius, v.radius);
            same(u.materialDensity, v.materialDensity);
        }
        auto const &gas = run.gas();
        auto const &dust = run.leaves();
        dispersion::projection::match(gas.layout(), forward.gas().layout());
        dispersion::projection::match(dust.layout(), forward.leaves().layout());
        for (std::size_t p = 0; p < gas.size(); ++p) {
            require(gas.owner(p) == forward.gas().owner(p), "Gas placement changed");
            if (!gas.owns(p)) continue;
            auto const &u = gas.state(p);
            auto const &v = forward.gas().state(p);
            for (int f = 0; f < 6; ++f)
                for (std::size_t j = 0; j < u[f].size(); ++j)
                    for (std::size_t i = 0; i < u[f][j].size(); ++i)
                        compare(j != 0, u[f][j][i], v[f][j][i]);
        }
        for (std::size_t p = 0; p < dust.size(); ++p) {
            require(dust.owner(p) == forward.leaves().owner(p), "Dust placement changed");
            auto const u = dust.state(p), v = forward.leaves().state(p);
            for (std::size_t i = 0; i < u.size(); ++i) {
                compare(2, u[order.slot(i)].rho, v[i ^ 1].rho);
                for (int j = 0; j < 3; ++j)
                    compare(3, u[order.slot(i)].momentum[j], v[i ^ 1].momentum[j]);
            }
        }
    });
    error = d::maximum(error);
    if (!links.me)
        std::printf("bins permutation=%s canonical=%d gas_mean=%g gas_modes=%g dust_mass=%g dust_momentum=%g\n",
            phase, int(order.swap), error[0], error[1], error[2], error[3]);
    return *std::max_element(error.begin(), error.end());
}

double permutation(Links const &links, Run const &run, Mode const &mode, Order order,
    std::string const &path) {
    std::unique_ptr<Run> forward;
    IO::restore(links, forward, path, parameters(mode, false));
    return difference(links, run, *forward, order, path.c_str(), order.swap);
}

// The observer cannot communicate. Buffer only the first transported
// owner state until the second observer has compared every coefficient.
// Visit the two input channels in physical order even in the raw case.
void transported(Run const &run, bool reversed, auto const &visit) {
    auto const &gas = run.gas();
    for (std::size_t p = 0; p < gas.size(); ++p)
        if (gas.owns(p))
            for (auto const &field : gas.state(p))
                for (auto const &mode : field)
                    for (double value : mode) visit(value);
    auto const &dust = run.leaves();
    for (std::size_t p = 0; p < dust.size(); ++p) {
        auto const bins = dust.state(p);
        for (std::size_t i = 0; i < bins.size(); ++i) {
            auto const &bin = bins[i ^ reversed];
            visit(bin.rho);
            for (double m : bin.momentum) visit(m);
        }
    }
}

// Keep the trace independent of the 24-step checkpoint fixture. Leaf
// and per-bin paths start with the same native update on step one.
// The final trial changes only the summation order of the energy
// debits. It tests the mean correction apart from native roundoff.
void trace(Links const &links, Mode const &mode, bool canonical, bool debitsOnly = false) {
    auto a = parameters(mode, false), b = parameters(mode, true);
    Order const forward(a, canonical), reversed(b, canonical);
    require(!forward.swap && reversed.swap == canonical, "Wrong wave bin mapping");
    auto control = start(mode, a, false, forward);
    auto trial = start(mode, b, true, reversed);
    difference(links, *trial, *control, reversed, "initial", true);
    Mean left(*control), right(*trial, debitsOnly);
    double const next = duration / count;
    {
        std::vector<double> values;
        auto const &gas = control->gas();
        auto const &dust = control->leaves();
        std::size_t size = 0;
        for (std::size_t p = 0; p < gas.size(); ++p)
            if (gas.owns(p))
                for (auto const &field : gas.state(p))
                    for (auto const &m : field) size += m.size();
        for (std::size_t p = 0; p < dust.size(); ++p) size += 4 * dust.state(p).size();
        values.reserve(size);
        control->advance(links, next, [&](auto const &) {
            transported(*control, false, [&](double x) { values.push_back(x); });
            left.capture(links, *control);
        });
        trial->advance(links, next, [&](auto const &) {
            std::size_t i = 0;
            transported(*trial, !reversed.swap, [&](double x) { same(values.at(i++), x); });
            require(i == size, "Incomplete transport comparison");
            right.capture(links, *trial);
        });
        auto const peak = d::maximum({double(size * sizeof(double)), 0., 0., 0.});
        if (!links.me)
            std::printf("bins canonical=%d step=1 transport=exact peak_snapshot_bytes=%.0f\n",
                int(canonical), peak[0]);
    }
    difference(links, *trial, *control, reversed, "native", canonical);
    dust::Traffic ignored;
    left.apply(links, *control, ignored);
    right.apply(links, *trial, ignored);
    difference(links, *trial, *control, reversed, debitsOnly ? "debits_only" : "mean",
        canonical && !debitsOnly);
}
