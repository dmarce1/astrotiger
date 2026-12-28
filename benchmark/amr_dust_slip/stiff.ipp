// Homogeneous DUSTYBOX (Laibe & Price 2011, section 2), with heating
// feeding back on the Epstein coefficient. See README for the solution.
namespace stiff {

using Vector = std::array<double, 3>;
constexpr Vector center{.125, -.0625, .03125}, slip0{.09375, 0., -.1875};
constexpr double gasMass = 1., dustMass = .5, mass = gasMass + dustMass;
constexpr double thermal = .375, pressure = Gas::State::kGammaMinusOne * thermal;

constexpr double square(Vector const &v) {
    return v[0] * v[0] + v[1] * v[1] + v[2] * v[2];
}

constexpr double available = .5 * (gasMass * dustMass / mass) * square(slip0);
constexpr double energy = thermal + available + .5 * mass * square(center);

Vector velocity(double weight) {
    Vector v = center;
    for (int i = 0; i < 3; ++i) v[i] = std::fma(weight, slip0[i], v[i]);
    return v;
}

// Fraction of the initial slip. Use only decaying exponentials even
// thousands of stopping times after the initial velocity jump.
double exact(double elapsed) {
    double const a = std::sqrt(1 + available / thermal);
    double const e = std::exp(-a * elapsed);
    return 2 * a * e / ((a + 1) + (a - 1) * e * e);
}

double heat(double f) {
    return available * (1 - f) * (1 + f);
}

// Independent scalar backward Euler elimination with the thermal
// speed frozen at the beginning of the accepted step.
double update(double f, double ratio) {
    return f / (1 + ratio * std::sqrt(1 + heat(f) / thermal));
}

dust::DustParameters parameters(double t0) {
    double const column = t0 * mass * std::sqrt(8 * pressure / (std::numbers::pi * gasMass));
    dust::Octree const grid{n, 1, 2};
    return {grid, grid, {column, 1.}, .75, 2, .01, 3};
}

auto initialRun(double t0) {
    auto const layout = [](std::vector<Point> tags) {
        return amr::makeLayout<3>(n, {std::move(tags)}, amr::LayoutMode::octree, 2);
    };
    // Two adjacent late Morton blocks move the dust partition far
    // enough to migrate unchanged coarse cells on both 2 and 3 sites.
    auto run = Run::start(parameters(t0), layout({{2, 2, 4}, {4, 2, 4}, {2, 4, 4}, {2, 2, 0}}),
        layout({{0, 0, 4}, {0, 2, 0}, {2, 4, 4}, {4, 4, 4}}));
    auto const vg = velocity(-dustMass / mass);
    Gas::State u{};
    u.setDensity(gasMass);
    for (int i = 0; i < 3; ++i) u.setMomentum(i, gasMass * vg[i]);
    u.setEnergy(thermal + .5 * gasMass * square(vg));
    u.setTau(u.entropyTracer(thermal));
    run->gas().initialize([&](auto const &) { return u; });
    dust::State grain{dustMass, velocity(gasMass / mass)};
    for (double &x : grain.momentum) x *= dustMass;
    auto &mesh = run->leaves();
    for (std::size_t p = 0; p < mesh.size(); ++p)
        if (mesh.owns(p)) std::ranges::fill(mesh.state(p), grain);
    return run;
}

// Test all resident means, including the transverse velocity with zero slip.
// Accumulate local errors until the final diagnostic exchange.
double checkCells(Run const &run, double f) {
    double error = 0;
    auto const check = [&](double delta) {
        require(std::abs(delta) < 1.e-13, "Nonuniform or incorrect DUSTYBOX state");
        error = std::max(error, std::abs(delta));
    };
    auto const vg = velocity(-dustMass / mass * f);
    auto const vd = velocity(gasMass / mass * f);
    double const total = thermal + heat(f) + .5 * gasMass * square(vg);
    auto const &gas = run.gas();
    for (std::size_t p = 0; p < gas.size(); ++p) {
        if (!gas.owns(p)) continue;
        auto const &u = gas.state(p);
        for (auto x : u[3][0]) check(x - gasMass);
        for (auto x : u[4][0]) check(x - total);
        for (int i = 0; i < 3; ++i)
            for (auto x : u[i][0]) check(x - gasMass * vg[i]);
    }
    auto const &mesh = run.leaves();
    for (std::size_t p = 0; p < mesh.size(); ++p)
        for (auto const &u : mesh.state(p)) {
            check(u.rho - dustMass);
            for (int i = 0; i < 3; ++i) check(u.momentum[i] - dustMass * vd[i]);
        }
    return error;
}

struct Sample {
    double slip, heat;
};

Sample sample(Budget const &u) {
    long double projection = 0;
    for (int i = 0; i < 3; ++i)
        projection += (u.pd[i] / dustMass - u.pg[i] / gasMass) * slip0[i];
    return {double(projection / square(slip0)), double(u.energy - u.gasKinetic)};
}

struct Error {
    double slip = 0, heat = 0;
};

Error report(Links const &links, Run const &run, Ledger const &l, double ratio,
    std::size_t start, Sample first, double initial, double final, double worst) {
    enum Column {
        Mg, Md, Px, Py, Pz, Etot, Fv, Remap, Residual, DragHeat, FirstSlip, FirstInternal,
        LastSlip, LastInternal, GasMoved, DustMoved, GasFine, DustFine, GasBytes, GasPackets,
        DustBytes, DustPackets, SourceBytes, SourcePackets, GridBytes, GridPackets,
        FileBytes, FilePackets, Metadata, Worst, Count
    };
    auto const &u = l.current;
    auto const last = sample(u);
    std::vector<std::vector<double>> rows(links.sites);
    rows[0] = {double(u.gas), double(u.dust), double(u.pg[0] + u.pd[0]),
        double(u.pg[1] + u.pd[1]), double(u.pg[2] + u.pd[2]), double(u.energy + u.kinetic),
        double(l.transport), double(l.remap), double(l.drag), double(l.heat),
        first.slip, first.heat, last.slip, last.heat, double(l.gasMoved), double(l.dustMoved),
        double(l.gasFiner), double(l.dustFiner), double(l.gas.bytes), double(l.gas.packets),
        double(l.dust.bytes), double(l.dust.packets), double(l.source.bytes), double(l.source.packets),
        double(l.grid.bytes), double(l.grid.packets), double(l.file.bytes), double(l.file.packets),
        double(l.metadata), worst};
    auto const values = d::exchange(std::move(rows));
    Error error;
    Links::checked([&] {
        if (links.me) return;
        std::array<double, Count> x{};
        for (auto const &row : values) {
            require(row.size() == Count && row[Mg] > 0 && row[Md] > 0, "Inactive DUSTYBOX owner");
            for (int i = 0; i < Worst; ++i) x[i] += row[i];
            x[Worst] = std::max(x[Worst], row[Worst]);
        }
        double const dv = std::hypot(x[Px] / mass - center[0], x[Py] / mass - center[1],
            x[Pz] / mass - center[2]);
        double const dE = x[Etot] + x[Fv] + x[Remap] - energy;
        double const firstRef = exact((start + 1) * ratio);
        double const lastRef = exact(run.steps() * ratio);
        double const firstHeat = x[FirstInternal] - thermal, lastHeat = x[LastInternal] - thermal;
        error = {std::abs(x[LastSlip] - lastRef), std::abs(lastHeat - heat(lastRef)) / available};
        std::printf("stiff sites=%zu r=%g start=%zu steps=%zu time=%g regrids=%zu/%zu "
                    "first=%.12g ref=%.12g first_err=%g first_heat_err=%g last=%.12g ref=%.12g "
                    "err=%g heat_err=%g mean_err=%g dv=%g heat=%.12g fv=%g remap=%g drag_err=%g dE=%g "
                    "moved=%.0f/%.0f finer=%.0f/%.0f gas=%.0f/%.0f dust=%.0f/%.0f "
                    "drag=%.0f/%.0f grid=%.0f/%.0f io=%.0f/%.0f metadata=%.0f\n",
            links.sites, ratio, start, run.steps(), run.time(), run.gasChanges(), run.changes(),
            x[FirstSlip], firstRef, std::abs(x[FirstSlip] - firstRef),
            std::abs(firstHeat - heat(firstRef)) / available, x[LastSlip], lastRef,
            error.slip, error.heat, x[Worst], dv, x[DragHeat], x[Fv], x[Remap], x[Residual], dE,
            x[GasMoved], x[DustMoved], x[GasFine], x[DustFine], x[GasBytes], x[GasPackets],
            x[DustBytes], x[DustPackets], x[SourceBytes], x[SourcePackets], x[GridBytes],
            x[GridPackets], x[FileBytes], x[FilePackets], x[Metadata]);
        require(std::abs(x[Mg] - gasMass) < 1.e-13 && std::abs(x[Md] - dustMass) < 1.e-13 &&
            dv < 1.e-13 && std::abs(dE) < 1.e-13 && std::abs(x[Residual]) < 1.e-13 &&
            std::abs(x[Fv]) < 1.e-13 && std::abs(x[Remap]) < 1.e-13, "DUSTYBOX budget failure");
        double const predicted = update(initial, ratio);
        require(std::abs(x[FirstSlip] - predicted) < 1.e-13 &&
            std::abs(x[LastSlip] - final) < 1.e-13 &&
            std::abs(firstHeat - heat(predicted)) < 1.e-13 &&
            std::abs(lastHeat - heat(final)) < 1.e-13 &&
            std::abs(x[DragHeat] - (heat(final) - heat(initial))) < 1.e-13,
            "DUSTYBOX slip or heating disagrees with implicit update");
        if (links.sites > 1) {
            require(x[GasMoved] > 0 && x[DustMoved] > 0, "Missing DUSTYBOX migration");
            if (!start) require(x[GasFine] > 0 && x[DustFine] > 0, "Missing DUSTYBOX overlap");
            for (int i = GasBytes; i <= Metadata; ++i)
                require(x[i] > 0, "Missing DUSTYBOX traffic");
        }
    });
    return error;
}

Error evolve(Links const &links, int index, double ratio, bool restart) {
    bool const write = links.sites == 2;
    std::size_t const count = ratio < 1 ? std::size_t(1 / ratio) : 4;
    double const dt = ratio < 1 ? ratio / 64 : 1. / 256;
    double const t0 = dt / ratio;
    auto const prefix = "stiff_" + std::to_string(index);
    auto const pending = prefix + "_pending.h5", last = prefix + "_end.h5";
    Ledger ledger;
    std::unique_ptr<Run> run;
    if (restart) {
        ledger.record(IO::restore(links, run, pending, parameters(t0)));
        require(run->steps() == 2 && run->time() == 2 * dt && run->pending() &&
            !run->changes() && !run->gasChanges(), "Wrong DUSTYBOX restart phase");
        checkPlacement(*run);
    } else run = initialRun(t0);

    auto const start = run->steps();
    double const initial = restart ? update(update(1., ratio), ratio) : 1.;
    double f = initial, worst = 0;
    Sample first{};
    ledger.start = ledger.current = totals<true>(*run);
    auto const inspect = [&] {
        Links::checked([&] { worst = std::max(worst, checkCells(*run, f)); });
    };
    inspect();
    while (run->steps() < count) {
        if (run->pending()) {
            if (run->steps() == 2) {
                if (write) ledger.record(IO::save(links, *run, pending));
                else if (!restart) compare(links, *run, pending.c_str());
            }
            ledger.record(*run, run->regrid(links));
            require(run->changes() == 1 && run->gasChanges() == std::size_t(run->steps() >= 3),
                "Incorrect staggered DUSTYBOX coarsening");
            inspect();
        }
        double const accepted = ledger.advance<true>(links, *run, (run->steps() + 1) * dt);
        same(accepted, dt);
        same(run->time(), run->steps() * dt);
        f = update(f, ratio);
        inspect();
        if (run->steps() == start + 1) first = sample(ledger.current);
    }
    if (write) ledger.record(IO::save(links, *run, last));
    else compare(links, *run, last.c_str());
    return report(links, *run, ledger, ratio, start, first, initial, f, worst);
}

// A deliberately distant target exposes the transport bound rather
// than the requested output interval. Drag itself has no explicit cap.
void limit(Links const &links) {
    double const t0 = 1. / 262144;
    auto run = initialRun(t0);
    double const dt = run->advance(links, 1.).dt;
    double const c = std::sqrt(Gas::State::kGamma * pressure / gasMass);
    auto const speed = [](Vector v) { return std::abs(v[0]) + std::abs(v[1]) + std::abs(v[2]); };
    double const gas = 1 / ((2 * Gas::order - 1) * (2 * n) *
        (3 * c + speed(velocity(-dustMass / mass))));
    double const dust = .5 / (2 * n) / speed(velocity(gasMass / mass));
    if (!links.me)
        std::printf("stiff CFL accepted=%.12g gas=%.12g dust=%.12g ratio=%g\n", dt, gas, dust, dt / t0);
    Links::checked([&] {
        require(std::abs(dt - std::min(gas, dust)) < 1.e-14 && dt > 1024 * t0,
            "Wrong DUSTYBOX transport bound");
        checkCells(*run, update(1., dt / t0));
    });
}

void exercise(Links const &links, std::string const &mode) {
    require((mode == "StiffWrite" && links.sites == 2) ||
        (mode == "StiffOne" && links.sites == 1) ||
        (mode == "StiffThree" && links.sites == 3), "Invalid DUSTYBOX case");
    if (links.sites != 3) limit(links);
    for (bool restart : {false, true}) {
        if ((restart && links.sites == 2) || (!restart && links.sites == 3)) continue;
        int index = 0;
        Error previous;
        for (double ratio : {.25, .125, .0625, .03125, 1., 8., 1024.}) {
            auto const error = evolve(links, index++, ratio, restart);
            Links::checked([&] {
                if (links.me || ratio >= 1) return;
                require(error.heat < .14 * ratio, "Excessive DUSTYBOX heat error");
                // The scalar implicit recurrence itself misses 0.18/16 at
                // sixteen steps. Preserve this negative accuracy control
                // and test the one percent target with twice as many steps.
                if (ratio == .0625)
                    require(error.slip > .18 / 16, "Expected unresolved one percent slip target");
                else if (ratio == .03125)
                    require(error.slip < .01, "DUSTYBOX slip misses one percent target");
                else
                    require(error.slip < .18 * ratio, "Excessive DUSTYBOX slip error");
                if (ratio < .25)
                    require(error.slip < .55 * previous.slip && error.heat < .55 * previous.heat,
                        "DUSTYBOX slip or heat did not converge at one stopping time");
            });
            previous = error;
        }
    }
}

}    // namespace stiff
