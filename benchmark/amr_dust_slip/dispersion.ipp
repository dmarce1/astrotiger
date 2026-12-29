// DUSTYWAVE at intermediate and strong drag. The exact right-going mode
// and the volume-weighted leaf fit are shared with the K=1 test.
namespace dispersion {

#include "split.ipp"
#include "projection.ipp"

constexpr double duration = 1. / 16.;

struct Sample {
    double speed = 0, damping = 0, relative = 0;
};

Sample measureWave(Links const &links, Run const &run, wave::Mode const &mode,
    wave::Fields *endpoint = nullptr) {
    wave::Fields fit{};
    auto const error = wave::measure(links, run, mode, &fit);
    if (endpoint) *endpoint = fit;
    Sample value;
    Links::checked([&] {
        if (links.me) return;
        // The linear barycentric velocity is the sum of the two momentum
        // modes divided by the total equilibrium density. Use the original
        // eigenmode and clock even for a replay starting at the midpoint.
        auto const q = (fit[1] + fit[3]) /
            (wave::amplitude * (mode.field[1] + mode.field[3]));
        double const t = run.time();
        require(t > 0 && wave::k * t < std::numbers::pi, "Ambiguous acoustic phase");
        value.speed = -std::arg(q) / (wave::k * t);
        value.damping = -std::log(std::abs(q)) / t;
        value.relative = error.relative;
        double const speed = -mode.s.imag() / wave::k;
        double const damping = -mode.s.real();
        std::printf("dispersion sites=%zu K=%g n=%d steps=%zu t=%g dt_ts=%g "
                    "speed=%.10g ref=%.10g dc=%g damping=%.10g ref=%.10g da=%g "
                    "damping_ratio=%g worst=%g\n",
            links.sites, mode.K, run.gas().baseWidth(), run.steps(), t, 2 * mode.K * t / run.steps(),
            value.speed, speed, value.speed - speed, value.damping, damping, value.damping - damping,
            value.damping / damping, value.relative);
        require(value.damping > 0 && std::isfinite(value.damping) &&
            std::abs(value.speed - speed) < .15 && value.relative < .12,
            "Unresolved or growing DUSTYWAVE mode");
    });
    return value;
}

struct Result {
    Sample mid, end;
    double heat = 0;
    std::vector<double> history;
    dust::Traffic traffic;
};

enum class Control { native, fixed, linear, leaf, mean };

Result evolve(Links const &links, wave::Mode const &mode, int width, int count, bool restart,
    split::Audit *audit = nullptr, Control control = Control::native,
    projection::Geometry *geometry = nullptr) {
    bool const frozen = control == Control::fixed, linear = control == Control::linear;
    bool const mean = control == Control::mean;
    auto const sampling = mean ? dust::DragSampling::gasVolume : dust::DragSampling::leaf;
    bool const write = links.sites == 2;
    auto cfg = wave::parameters(width);
    cfg.grain.radius /= mode.K;
    // Use a jump below the sampled maximum on the coarse, damped wave.
    cfg.gasThreshold = .72 * wave::k * wave::gamma * wave::amplitude / width;
    cfg.threshold = 1. + .85 * wave::amplitude * std::abs(mode.field[2]);
    // The same physical adaptation times for all space and time controls.
    cfg.interval = count / 2;
    cfg.gasInterval = 2 * count / 3;
    if (frozen) cfg.interval = cfg.gasInterval = count + 1;
    auto const id = std::to_string(int(mode.K)) + "_" + std::to_string(width) + "_" + std::to_string(count);
    auto const prefix = mean ? "mean_" : control == Control::leaf ? "leaf_" :
        geometry ? "native_" : frozen ? "fixed_" : audit ? "split_" : "dispersion_";
    // Both remaps start from the very same pending native checkpoint.
    auto const pending = prefix + id + "_pending.h5";
    auto const last = (linear ? "linear_" : prefix) + id + "_end.h5";
    std::unique_ptr<Run> run;
    Ledger ledger;
    if (restart) {
        ledger.record(IO::restore(links, run, pending, cfg));
        require(run->pending() && run->steps() == std::size_t(cfg.interval) &&
            run->time() == duration / 2 && !run->changes() && !run->gasChanges(),
            "Incorrect dispersion restart phase");
        checkPlacement(*run);
    } else {
        run = wave::initialRun(mode, cfg);
        auto const error = wave::measure(links, *run, mode);
        Links::checked([&] { require(error.relative < 2.e-6, "Incorrect wave projection"); });
    }
    double const start = run->time();
    ledger.start = ledger.current = totals(*run);
    if (audit) audit->begin(*run, mode);
    Result result;
    auto *history = mean || control == Control::leaf ? &result.history : nullptr;
    if (history) history->reserve(2 * (count - run->steps()));
    double gain = 0;
    while (run->steps() < std::size_t(count)) {
        if (run->pending()) {
            bool const dustDue = run->steps() == std::size_t(cfg.interval);
            if (dustDue) {
                if (write && !linear) ledger.record(IO::save(links, *run, pending));
                else if (!write && !restart) compare(links, *run, pending.c_str());
                result.mid = measureWave(links, *run, mode);
            }
            if (linear && dustDue) {
                gain = projection::apply(links, *run, ledger, pending.c_str(), write || restart);
                audit->regrid(*run);
                continue;
            }
            auto const change = run->regrid(links);
            ledger.record(*run, change);
            if (audit) audit->regrid(*run);
            if (!links.me)
                std::printf("dispersion adapt K=%g n=%d step=%zu gas=%d dust=%d patches=%zu/%zu\n",
                    mode.K, width, run->steps(), int(change.gas.changed), int(change.dust.changed),
                    run->gas().size(), run->leaves().size());
            require(change.dust.changed == dustDue && change.gas.changed != dustDue,
                "Expected independent dust and gas regrids");
        }
        double const next = duration * (run->steps() + 1) / count;
        double const dt = ledger.advance<true>(links, *run, next, [&] {
            if (audit) audit->advected = split::project(*run);
        }, sampling, history);
        if (audit) audit->advance(*run, dt);
        same(run->time(), next);
    }
    require(run->time() == duration && run->pending() != frozen, "Incomplete dispersion trajectory");
    if (geometry) Links::checked([&] { geometry->check(*run, !linear && !mean); });
    wave::Fields endpoint{};
    result.end = measureWave(links, *run, mode, &endpoint);
    if (audit) audit->finish(links, *run, mode, endpoint, start, frozen);
    if (write) ledger.record(IO::save(links, *run, last));
    else compare(links, *run, last.c_str());
    result.heat = wave::budgets(links, *run, ledger, mode, start, frozen, gain, history);
    result.traffic = ledger.source;
    return result;
}

#include "common_drag.ipp"

void remapCases(Links const &links, std::string const &name) {
    bool const restart = name == "RemapResume";
    require((links.sites == 2 && name == "RemapWrite") ||
        (links.sites == 1 && (restart || name == "RemapOne")), "Invalid remap control");
    wave::Mode const mode(128.);
    projection::Geometry geometry;
    auto const test = [&](Control control) {
        split::Audit audit;
        return evolve(links, mode, 12, 24, restart, &audit, control,
            control == Control::fixed ? nullptr : &geometry);
    };
    if (!restart) test(Control::fixed);
    auto const native = test(Control::native);
    auto const linear = test(Control::linear);
    Links::checked([&] {
        if (links.me) return;
        double const exact = -mode.s.real();
        std::printf("remap exact=%g damping=%g/%g worst=%g/%g heat_error=%g/%g\n",
            exact, native.end.damping, linear.end.damping, native.end.relative,
            linear.end.relative, native.heat, linear.heat);
        require(std::abs(linear.end.damping - exact) < std::abs(native.end.damping - exact) &&
            linear.end.relative < native.end.relative, "Reconstruction did not improve the wave");
    });
}

void splitCases(Links const &links, std::string const &name) {
    bool const fine = name.starts_with("SplitFine");
    bool const restart = name.ends_with("Resume");
    require((links.sites == 2 && name.ends_with("Write")) ||
        (links.sites == 1 && (restart || name.ends_with("One"))), "Invalid split control");
    wave::Mode const mode(128.);
    auto const test = [&](int width, int count, bool frozen = false) {
        split::Audit audit;
        return evolve(links, mode, width, count, restart, &audit, frozen ? Control::fixed : Control::native);
    };
    if (fine) {
        test(18, 36);
    } else {
        test(12, 24);
        test(12, 36);
        if (!restart) test(12, 36, true);
    }
}

void exercise(Links const &links, std::string const &name) {
    require((name == "DispersionWrite" && links.sites == 2) ||
        (name == "DispersionOne" && links.sites == 1) ||
        (name == "DispersionThree" && links.sites == 3), "Invalid dispersion case");
    for (double K : {4., 128.}) {
        wave::Mode const mode(K);
        double const speed = -mode.s.imag() / wave::k;
        double const damping = -mode.s.real();
        double const locked = 1 / std::sqrt(2.);
        require(speed > locked && speed < 1., "Invalid acoustic speed");
        if (K == 128.) {
            // Laibe & Price (2014), eq. 101, and first correction from
            // the dispersion polynomial. These checks concern the root.
            require(std::abs(speed - locked) < .001 &&
                std::abs(damping * 8 * K / (wave::k * wave::k) - 1.) < .001,
                "Incorrect stiff acoustic asymptote");
        }
        for (bool restart : {false, true}) {
            if ((restart && links.sites == 2) || (!restart && links.sites == 3)) continue;
            auto const coarse = evolve(links, mode, 6, 12, restart);
            auto const time = evolve(links, mode, 6, 24, restart);
            auto const fine = evolve(links, mode, 12, 24, restart);
            Links::checked([&] {
                if (links.me) return;
                std::printf("dispersion controls K=%g restart=%d locked=%.10g "
                            "dc=%g/%g/%g da=%g/%g/%g relative=%g/%g/%g heat_err=%g/%g/%g\n",
                    K, int(restart), locked, coarse.end.speed - speed, time.end.speed - speed,
                    fine.end.speed - speed, coarse.end.damping - damping, time.end.damping - damping,
                    fine.end.damping - damping, coarse.end.relative, time.end.relative,
                    fine.end.relative, coarse.heat, time.heat, fine.heat);
                // Compare the worst rate error over both physical times.
                // Report the endpoint separately. Its damping error can
                // increase across a regrid even as the maximum decreases.
                auto const decayError = [=](Result const &r) {
                    return std::max(std::abs(r.mid.damping - damping),
                        std::abs(r.end.damping - damping));
                };
                std::printf("dispersion spatial K=%g restart=%d max_da=%g/%g "
                            "end_damping_improved=%d\n",
                    K, int(restart), decayError(time), decayError(fine),
                    int(std::abs(fine.end.damping - damping) < std::abs(time.end.damping - damping)));
                require(fine.mid.relative < time.mid.relative && fine.end.relative < time.end.relative &&
                    std::abs(fine.end.speed - speed) < std::abs(time.end.speed - speed) &&
                    decayError(fine) < decayError(time),
                    "Wave or maximum rate errors did not decrease on the finer grid");
            });
        }
    }
}

}    // namespace dispersion
