// Private adaptive DUSTYWAVE check, included by slip.cpp.
namespace wave {

#include "wave_mode.ipp"

constexpr double endTime = .125;

dust::DustParameters parameters(int width) {
    // The Epstein coefficient is linearized about P = 1/gamma and
    // unit densities. Temperature and density corrections enter at O(A²).
    dust::Grain const grain{std::sqrt(8. / (std::numbers::pi * gamma)), 1.};
    dust::Octree const grid{width, 1, width / 3};
    return {grid, grid, grain, 1. + .85 * amplitude / k, 2 * width,
        .84 * k * gamma * amplitude / width, 2 * width};
}

auto initialRun(Mode const &mode, dust::DustParameters cfg) {
    // The initial cuts occupy identical physical volumes on both grids
    // as resolution doubles. Each mesh has its own natural partition.
    int const b = cfg.gas.block, width = cfg.gas.width;
    auto const layout = [&](std::vector<Point> tags) {
        return amr::makeLayout<3>(width, {std::move(tags)}, amr::LayoutMode::octree, b);
    };
    auto const gas = layout({{b, b, 2 * b}, {2 * b, b, 2 * b}, {b, 2 * b, 2 * b}, {b, b, 0}});
    std::vector<Point> dust{{0, 0, 2 * b}, {0, b, 0}};
    // The tightly coupled mode peaks in both end blocks. Include a
    // trough block to exercise conservative restriction there as well.
    if (mode.K > 1.) dust.push_back({0, 0, b});
    auto run = Run::start(cfg, gas, layout(std::move(dust)));
    run->gas().initialize([&](auto const &x) {
        Complex const basis = std::polar(amplitude, k * x[2]);
        double const rho = 1. + basis.real();
        double const m = (mode.field[1] * basis).real();
        double const thermal = (1. / gamma + basis.real()) / (gamma - 1.);
        Gas::State u{};
        u.setDensity(rho);
        u.setMomentum(2, m);
        u.setEnergy(std::fma(.5 * m, m / rho, thermal));
        u.setTau(u.entropyTracer(thermal));
        return u;
    });
    auto &mesh = run->leaves();
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        if (!mesh.owns(p)) continue;
        auto const &[level, box] = mesh.region(p);
        int const w = width * amr::refinementPower(level);
        for (int z = box.lowerBound(2); z < box.upperBound(2); ++z) {
            Complex const basis = amplitude * cell(w, z);
            dust::State const state{1. + (mode.field[2] * basis).real(),
                {0., 0., (mode.field[3] * basis).real()}};
            forEach(box.slice(2, z), [&](Point const &x) { mesh.state(p)[box.flatten(x)] = state; });
        }
    }
    return run;
}

double budgets(Links const &links, Run const &run, Ledger const &l, Mode const &mode,
    double first, bool frozen = false, double gain = 0, std::vector<double> *history = nullptr) {
    auto const &v = l.start;
    auto const &u = l.current;
    enum Column {
        GasMass, DustMass, Px, Py, Pz, Energy, Fv, Remap, Residual, Heat, GasWork, DustWork,
        GasMoved, DustMoved, GasFine, DustFine, Subfaces, GasBytes, GasPackets, DustBytes,
        DustPackets, SourceBytes, SourcePackets, GridBytes, GridPackets, FileBytes, FilePackets,
        Metadata, Count
    };
    std::vector<std::vector<double>> rows(links.sites);
    rows[0] = {double(u.gas - v.gas), double(u.dust - v.dust),
        double((u.pg[0] - v.pg[0]) + (u.pd[0] - v.pd[0])),
        double((u.pg[1] - v.pg[1]) + (u.pd[1] - v.pd[1])),
        double((u.pg[2] - v.pg[2]) + (u.pd[2] - v.pd[2])),
        double((u.energy - v.energy) + (u.kinetic - v.kinetic) - gain),
        double(l.transport), double(l.remap), double(l.drag), double(l.heat),
        double(l.gasUpdates), double(l.dustUpdates), double(l.gasMoved), double(l.dustMoved),
        double(l.gasFiner), double(l.dustFiner), double(l.subfaces),
        double(l.gas.bytes), double(l.gas.packets), double(l.dust.bytes), double(l.dust.packets),
        double(l.source.bytes), double(l.source.packets), double(l.grid.bytes), double(l.grid.packets),
        double(l.file.bytes), double(l.file.packets), double(l.metadata)};
    // Piggyback per-interval drag kinetic changes and cumulative heat
    // on the existing owner row for the matched source comparison.
    if (history) rows[0].insert(rows[0].end(), history->begin(), history->end());
    auto const values = d::exchange(std::move(rows));
    double heatError = 0;
    Links::checked([&] {
        if (links.me) return;
        std::array<double, Count> x{};
        std::size_t const extra = history ? history->size() : 0;
        if (history) std::fill(history->begin(), history->end(), 0.);
        for (auto const &row : values) {
            require(row.size() == Count + extra && row[DustWork] > 0, "Idle DUSTYWAVE owner");
            for (int i = 0; i < Count; ++i) x[i] += row[i];
            for (std::size_t i = 0; i < extra; ++i) (*history)[i] += row[Count + i];
        }
        double const dp = std::hypot(x[Px], x[Py], x[Pz]);
        double const balance = x[Energy] + x[Fv] + x[Remap];
        double const expected = mode.heat(first, run.time());
        if (history)
            require(extra && history->back() == x[Heat] && gain == 0,
                "Unexpected heat history or projection credit");
        heatError = std::abs(x[Heat] / expected - 1.);
        std::printf("wave sites=%zu n=%d start=%g steps=%zu regrids=%zu/%zu work=%.0f/%.0f "
                    "moved=%.0f/%.0f finer=%.0f/%.0f subfaces=%.0f gas=%.0f/%.0f dust=%.0f/%.0f "
                    "source=%.0f/%.0f grid=%.0f/%.0f io=%.0f/%.0f metadata=%.0f "
                    "dm=%g/%g dp=%g fv=%g remap=%g dE=%g drag_err=%g heat=%g ref=%g err=%g\n",
            links.sites, run.gas().baseWidth(), first, run.steps(), run.gasChanges(), run.changes(),
            x[GasWork], x[DustWork], x[GasMoved], x[DustMoved], x[GasFine], x[DustFine], x[Subfaces],
            x[GasBytes], x[GasPackets], x[DustBytes], x[DustPackets], x[SourceBytes], x[SourcePackets],
            x[GridBytes], x[GridPackets], x[FileBytes], x[FilePackets], x[Metadata],
            x[GasMass], x[DustMass], dp, x[Fv], x[Remap], balance, x[Residual], x[Heat], expected,
            heatError);
        require(std::abs(x[GasMass]) < 1.e-12 && std::abs(x[DustMass]) < 1.e-12 &&
            dp < 1.e-12 && std::abs(balance) < 1.e-13 && std::abs(x[Residual]) < 1.e-13 &&
            x[Fv] > 0 && (frozen ? x[Remap] == 0 : x[Remap] > 0) && x[Heat] > 0,
            "Unbalanced DUSTYWAVE trajectory");
        require(run.gasChanges() == std::size_t(!frozen) && run.changes() == std::size_t(!frozen),
            "Incorrect wave adaptation counts");
        if (links.sites == 1) {
            for (int i = GasMoved; i < Count; ++i)
                require(x[i] == 0, "Unexpected serial wave traffic");
        } else {
            require(x[GasFine] + x[DustFine] > 0 && x[Subfaces] > 0 &&
                (frozen ? x[GasMoved] + x[DustMoved] == 0 : x[GasMoved] + x[DustMoved] > 0),
                "Incorrect remote wave work");
            if (first == 0)
                require(x[GasFine] > 0 && x[DustFine] > 0, "Missing overlap direction");
            for (int i = GasBytes; i < Count; ++i) {
                bool const idle = frozen && (i == GridBytes || i == GridPackets);
                require(idle ? x[i] == 0 : x[i] > 0, "Incorrect wave payload");
            }
        }
    });
    return heatError;
}

struct Result {
    Error mid, final;
    double heat = 0;
};

Result evolve(Links const &links, Mode const &mode, int width, bool write, bool restart) {
    auto const cfg = parameters(width);
    int const count = 4 * width;
    auto const prefix = "wave_" + std::to_string(width);
    auto const pending = prefix + "_pending.h5", last = prefix + "_end.h5";
    std::unique_ptr<Run> run;
    Ledger ledger;
    if (restart) {
        ledger.record(IO::restore(links, run, pending, cfg));
        require(run->pending() && run->steps() == std::size_t(count / 2) &&
            run->time() == endTime / 2, "Incorrect wave checkpoint clock");
        checkPlacement(*run);
    } else run = initialRun(mode, cfg);

    double const first = run->time();
    Result result;
    ledger.start = ledger.current = totals(*run);
    if (!restart) {
        auto const error = measure(links, *run, mode);
        Links::checked([&] { require(error.relative < 2.e-6, "Incorrect wave projection"); });
    }
    while (run->time() < endTime) {
        if (run->pending()) {
            if (write) ledger.record(IO::save(links, *run, pending));
            else if (!restart) compare(links, *run, pending.c_str());
            result.mid = measure(links, *run, mode);
            ledger.record(*run, run->regrid(links));
        }
        double const next = endTime * (run->steps() + 1) / count;
        ledger.advance<true>(links, *run, next);
        same(run->time(), next);
    }
    require(run->steps() == std::size_t(count) && run->pending(), "Incomplete wave schedule");
    result.final = measure(links, *run, mode);
    if (write) ledger.record(IO::save(links, *run, last));
    else compare(links, *run, last.c_str());
    result.heat = budgets(links, *run, ledger, mode, first);
    return result;
}

void exercise(Links const &links, std::string const &mode) {
    require((mode == "WaveWrite" && links.sites == 2) ||
        (mode == "WaveOne" && links.sites == 1) ||
        (mode == "WaveThree" && links.sites == 3), "Invalid wave case");
    Mode const solution;
    for (bool restart : {false, true}) {
        if ((restart && links.sites == 2) || (!restart && links.sites == 3)) continue;
        auto const a = evolve(links, solution, 6, links.sites == 2, restart);
        auto const b = evolve(links, solution, 12, links.sites == 2, restart);
        Links::checked([&] {
            if (links.me) return;
            std::printf("wave errors restart=%d mid=%g/%g final=%g/%g heat=%g/%g\n", int(restart),
                a.mid.relative, b.mid.relative, a.final.relative, b.final.relative, a.heat, b.heat);
            auto const converges = [](Error const &coarse, Error const &fine) {
                return coarse.magnitude < .04 && fine.magnitude < .02 &&
                    coarse.phase < .15 && fine.phase < .05 &&
                    fine.magnitude < coarse.magnitude && fine.phase < coarse.phase &&
                    fine.relative < .6 * coarse.relative;
            };
            require(converges(a.mid, b.mid) && converges(a.final, b.final),
                "Wave amplitude or phase failed to converge");
            require(a.heat < .14 && b.heat < .05 && b.heat < a.heat,
                "Wave drag heating failed to converge");
        });
    }
}

}    // namespace wave
