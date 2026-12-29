// Analytic checks for single-bin, common-volume drag. Included by
// dispersion.ipp. Both shear patterns have a known coarse mean.
namespace common {

using Sampling = dust::DragSampling;

auto streamRun(dust::DustParameters const &cfg, bool fineGas) {
    std::vector<Point> tags;
    forEach(amr::Region<3>(3), [&](Point const &i) {
        tags.push_back({2 * i[0], 2 * i[1], 2 * i[2]});
    });
    auto const coarse = amr::makeLayout<3>(6, {}, amr::LayoutMode::octree, 2);
    auto const fine = amr::makeLayout<3>(6, {tags}, amr::LayoutMode::octree, 2);
    return Run::start(cfg, fineGas ? fine : coarse, fineGas ? coarse : fine);
}

// Uniform stationary gas and a uniform dust stream through the actual
// transport and source vote. The backward Euler result depends only on
// z = dt * gas density * Epstein rate and the density ratio.
void rangeCase(Links const &links, char const *name, double gas, double rho,
    double speed, double pressure, double z, double dt) {
    auto cfg = wave::parameters(6);
    cfg.grain.radius = dt * gas * std::sqrt(pressure / gas) * std::sqrt(8. / std::numbers::pi) / z;
    auto run = streamRun(cfg, false);
    auto &mesh = run->gas();
    auto &leaves = run->leaves();
    initialize(mesh);
    double const thermal = pressure / (wave::gamma - 1.);
    for (std::size_t p = 0; p < mesh.size(); ++p) {
        if (!mesh.owns(p)) continue;
        auto &u = mesh.state(p);
        std::array<double, 6> const mean{0., 0., 0., gas, thermal, Gas::State::entropyTracer(thermal)};
        for (int f = 0; f < 6; ++f)
            for (std::size_t j = 0; j < u[f].size(); ++j)
                for (double &x : u[f][j]) x = j ? 0. : mean[f];
    }
    for (std::size_t p = 0; p < leaves.size(); ++p)
        if (leaves.owns(p))
            for (auto &u : leaves.state(p)) u = {rho, {rho * speed, 0., 0.}};

    auto const report = run->advance(links, dt, [](auto const &) {}, Sampling::gasVolume);
    Links::checked([&] {
        same(report.dt, dt);
        long double const ratio = static_cast<long double>(rho) / gas;
        long double const remaining = 1 / (1 + z * (1 + ratio));
        long double const transferred = static_cast<long double>(rho) * speed * z * remaining;
        long double const heat = .5L * transferred * speed * (1 + remaining);
        long double const energy = thermal + heat + .5L * transferred * transferred / gas;
        auto const check = [&](double value, long double expected) {
            require(std::abs(value - expected) <= 2.e-13L * std::abs(expected), name);
        };
        for (std::size_t p = 0; p < mesh.size(); ++p) {
            if (!mesh.owns(p)) continue;
            auto const &u = mesh.state(p);
            for (double x : u[0][0]) check(x, transferred);
            for (double x : u[4][0]) check(x, energy);
        }
        for (std::size_t p = 0; p < leaves.size(); ++p)
            if (leaves.owns(p))
                for (auto const &u : leaves.state(p))
                    check(u.momentum[0], static_cast<long double>(rho) * speed - transferred);
        if (!links.me) std::printf("range %s impulse=%.9Lg heat=%.9Lg\n", name, transferred, heat);
    });
}

void extremes(Links const &links) {
    rangeCase(links, "square", 1., 0x1p-560, 0x1p512, 1., 1., 0x1p-540);
    rangeCase(links, "volume", 1., 0x1p-1074, 0x1p500, 0x1p-80, 1., 0x1p-540);
    rangeCase(links, "weight", 1., 0x1p-1000, 0x1p500, 0x1p-120, 0x1p-100, 0x1p-540);
    rangeCase(links, "total", 0x1p1020, 0x1.fp1023, .125, 0x1p1014, 256., 0x1p-16);
}

// Tangential streams at two axial heights. Make the transport interval
// tiny while keeping dt times the Epstein coefficient equal to one.
void streams(Links const &links, bool fineGas, double drift, bool multigrain = false) {
    constexpr double dt = 0x1p-50;
    auto cfg = wave::parameters(6);
    cfg.grain.radius *= dt;
    if (multigrain) cfg.additionalGrains.push_back(cfg.grain);
    auto run = streamRun(cfg, fineGas);
    auto &gas = run->gas();
    initialize(gas);
    auto &dust = run->leaves();
    double const thermal = 1. / (wave::gamma * (wave::gamma - 1.));
    auto const gasVelocity = [&](int z) { return fineGas ? (z % 2 ? .125 : -.125) : 0.; };
    auto const grain = [&](int z, double v) {
        // Unequal fine dust densities distinguish mass and volume means.
        double const rho = fineGas ? .5 : (z % 2 ? .25 : .75);
        double const delta = fineGas ? 0. : (z % 2 ? .1875 : -.0625);
        return dust::State{rho, {rho * (v + delta), 0., 0.}};
    };
    auto const initial = [&](bool check) {
        for (std::size_t p = 0; p < gas.size(); ++p) {
            if (!gas.owns(p)) continue;
            auto &u = gas.state(p);
            auto const &box = gas.region(p).box;
            forEach(box, [&](Point const &x) {
                auto const i = box.flatten(x);
                double const v = gasVelocity(x[2]);
                std::array<double, 6> const mean{v, 0., 0., 1., thermal + .5 * v * v,
                    Gas::State::entropyTracer(thermal)};
                for (int f = 0; f < 6; ++f)
                    for (std::size_t j = 0; j < u[f].size(); ++j) {
                        double const value = j ? 0. : mean[f];
                        if (check) same(u[f][j][i], value);
                        else u[f][j][i] = value;
                    }
            });
        }
        for (std::size_t p = 0; p < dust.size(); ++p) {
            if (!dust.owns(p)) continue;
            auto const &box = dust.region(p).box;
            forEach(box, [&](Point const &x) {
                for (auto &u : dust.cell(p, box.flatten(x))) {
                    if (check) compareDust(u, grain(x[2], drift));
                    else u = grain(x[2], drift);
                }
            });
        }
    };
    initial(false);
    auto const reject = [&](Sampling sampling, bool late) {
        bool visited = false, rejected = false;
        try {
            run->advance(links, dt, [&](auto const &) {
                visited = true;
                if (late && links.me + 1 == links.sites)
                    throw std::domain_error("Common drag veto");
            }, sampling);
        } catch (std::exception const &) { rejected = true; }
        Links::checked([&] {
            require(rejected && visited == late && run->time() == 0 && !run->steps() &&
                !run->pending(), "Wrong drag rejection phase");
            initial(true);
        });
    };
    if (multigrain) {
        reject(Sampling::gasVolume, false);
        return;
    }
    if (!fineGas && drift) {
        if (links.sites > 1)
            reject(links.me ? Sampling::leaf : Sampling::gasVolume, false);
        reject(Sampling::gasVolume, true);
    }

    auto const report = run->advance(links, dt, [](auto const &) {}, Sampling::gasVolume);
    Links::checked([&] {
        same(report.dt, dt);
        // M_g=1, M_d=1/2. Relative speed decays by 1/(1+1.5),
        // the mixture velocity is fixed. Fine dust shear survives.
        // Fine gas shear still decays by 1/(1+0.5) with the leaf solve.
        double const dv = drift / 5;
        double const heat = .14 * drift * drift;
        for (std::size_t p = 0; p < gas.size(); ++p) {
            if (!gas.owns(p)) continue;
            auto const &u = gas.state(p);
            auto const &box = gas.region(p).box;
            forEach(box, [&](Point const &x) {
                auto const i = box.flatten(x);
                double const shear = gasVelocity(x[2]);
                double const v = shear * (2. / 3.) + dv;
                double const q = heat + shear * (5. * shear / 18. - drift / 3.);
                require(std::abs(u[0][0][i] - v) < 2.e-13 &&
                    std::abs(u[4][0][i] - .5 * v * v - thermal - q) < 2.e-13,
                    "Incorrect gas shear or heat");
            });
        }
        for (std::size_t p = 0; p < dust.size(); ++p) {
            if (!dust.owns(p)) continue;
            auto const &box = dust.region(p).box;
            forEach(box, [&](Point const &x) {
                auto const &u = dust.state(p)[box.flatten(x)];
                auto const expected = grain(x[2], drift - 2 * dv);
                require(std::abs(u.rho - expected.rho) < 2.e-13 &&
                    std::abs(u.momentum[0] - expected.momentum[0]) < 2.e-13,
                    "Incorrect dust shear");
            });
        }
    });
}

void check(Links const &links, std::string const &name) {
    bool const restart = name == "MeanResume";
    require((links.sites == 2 && name == "MeanWrite") ||
        (links.sites == 1 && (restart || name == "MeanOne")), "Invalid common drag control");
    if (!restart) {
        extremes(links);
        for (bool fineGas : {false, true})
            for (double drift : {0., .25}) streams(links, fineGas, drift);
        streams(links, false, .25, true);
        if (!links.me) std::printf("common streams=4 multigrain=rejected veto=exact\n");
    }

    wave::Mode const mode(128.);
    for (auto [width, count] : {std::pair{6, 12}, std::pair{12, 24}}) {
        projection::Geometry geometry;
        auto const test = [&](Control control) {
            split::Audit audit;
            return evolve(links, mode, width, count, restart, &audit, control, &geometry);
        };
        auto const leaf = test(Control::leaf);
        auto const mean = test(Control::mean);
        Links::checked([&] {
            require(mean.traffic.bytes == leaf.traffic.bytes &&
                mean.traffic.packets == leaf.traffic.packets, "Changed drag traffic");
            if (links.me) return;
            auto const &a = leaf.history;
            auto const &b = mean.history;
            require(a.size() == b.size() && b.size() == std::size_t(restart ? count : 2 * count),
                "Incomplete common-volume energy history");
            double maxStep = b[1] - a[1];
            double sum = 0, maxResidual = 0, maxDelta = b[0], maxExtra = b[1] - a[1];
            for (std::size_t i = 0; i < b.size(); i += 2) {
                require(std::isfinite(b[i]) && b[i] <= 0, "Drag injected kinetic energy");
                double const heat = b[i + 1] - (i ? b[i - 1] : 0.);
                require(heat >= 0, "Drag removed gas heat");
                maxResidual = std::max(maxResidual, std::abs(heat + b[i]));
                maxStep = std::max(maxStep, heat - (a[i + 1] - (i ? a[i - 1] : 0.)));
                sum += b[i];
                maxDelta = std::max(maxDelta, b[i]);
                maxExtra = std::max(maxExtra, b[i + 1] - a[i + 1]);
            }
            double const exact = -mode.s.real();
            std::printf("common sites=%zu n=%d restart=%d exact=%.9g damping=%.9g/%.9g "
                        "worst=%.9g/%.9g heat=%.9g/%.9g max_dK=%.9g max_extra_heat=%.9g max_residual=%.9g max_step=%.9g\n",
                links.sites, width, int(restart), exact, leaf.end.damping, mean.end.damping,
                leaf.end.relative, mean.end.relative, a.back(), b.back(), maxDelta, maxExtra,
                maxResidual, maxStep);
            require(std::abs(mean.end.damping - exact) < std::abs(leaf.end.damping - exact) &&
                mean.end.relative < leaf.end.relative && maxStep <= 0 && maxExtra <= 0 &&
                maxResidual < 1.e-14 && std::abs(sum + b.back()) < 1.e-13,
                "Common drag failed the damping or energy check");
        });
    }
}

}    // namespace common
