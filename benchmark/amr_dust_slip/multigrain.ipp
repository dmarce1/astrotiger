// Private two-bin DUSTYWAVE experiment. The production step always uses
// leaf drag. This file is included only by the distributed slip benchmark.
namespace bins {

using wave::Complex;
using wave::amplitude;
using wave::k;

constexpr int width = 12, count = 2 * width;
constexpr double duration = 1. / 16;
constexpr std::array<double, 2> fraction{.375, .625}, rate{64., 256.};

// Benitez-Llambay, Krapp & Pessah (2019), dusty sound waves,
// https://arxiv.org/abs/1811.07925. With unit gas density and sound
// speed, exp(s t + i k z) gives s²(1 + sum f_j K_j/(s + K_j)) + k² = 0.
struct Mode {
    Complex s{0., -k / std::sqrt(2.)}, gas, mixture;
    std::array<Complex, 2> ratio;
    double power = 0;

    Mode() {
        for (int i = 0; i < 8; ++i) {
            Complex mass = 1., slope = 0.;
            for (int j : {0, 1}) {
                Complex const part = fraction[j] * rate[j] / (s + rate[j]);
                mass += part;
                slope -= part / (s + rate[j]);
            }
            s -= (s * s * mass + k * k) / (2. * s * mass + s * s * slope);
        }
        mixture = gas = Complex{0., 1.} * s / k;
        for (int j : {0, 1}) {
            ratio[j] = rate[j] / (s + rate[j]);
            mixture += fraction[j] * ratio[j] * gas;
            power += fraction[j] * rate[j] * std::norm(gas * (1. - ratio[j]));
        }
        require(s.real() < 0 && s.imag() < 0 && std::abs(s * mixture + Complex{0., k}) < 1.e-13,
            "Wrong two-bin acoustic root");
    }

    double heat(double first) const {
        double const r = 2 * s.real();
        return .5 * amplitude * amplitude * power * std::exp(r * first) *
            std::expm1(r * (duration - first)) / r;
    }
};

dust::DustParameters parameters(Mode const &mode, bool reverse) {
    auto cfg = wave::parameters(width);
    cfg.additionalGrains.push_back(cfg.grain);
    cfg.grain.radius /= rate[reverse];
    cfg.additionalGrains[0].radius /= rate[!reverse];
    cfg.threshold = 1. + .85 * amplitude *
        std::abs(fraction[0] * mode.ratio[0] + fraction[1] * mode.ratio[1]);
    cfg.gasThreshold = .72 * k * wave::gamma * amplitude / width;
    cfg.interval = count / 2;
    cfg.gasInterval = 2 * count / 3;
    return cfg;
}

// The input order is part of the caller's data. Use a stable physical
// traversal for reductions, as in Springel et al. (2021), pp. 41-42
// (https://arxiv.org/pdf/2010.03567#page=41). The distinct radii are
// immutable IDs in this test. One swap is its own inverse.
struct Order {
    bool swap;

    Order(dust::DustParameters &cfg, bool canonical) {
        require(cfg.bins() == 2, "Expected two grains");
        auto &a = cfg.grain;
        auto &b = cfg.additionalGrains.front();
        require(a.radius != b.radius, "Need distinct radii for the wave");
        swap = canonical && a.radius < b.radius;
        if (swap) std::swap(a, b);
    }

    std::size_t slot(std::size_t input) const { return input ^ std::size_t(swap); }
};

auto start(Mode const &mode, dust::DustParameters const &cfg, bool reverse, Order order) {
    int const b = cfg.gas.block;
    auto const layout = [&](std::vector<Point> tags) {
        return amr::makeLayout<3>(width, {std::move(tags)}, amr::LayoutMode::octree, b);
    };
    auto run = Run::start(cfg,
        layout({{b, b, 2 * b}, {2 * b, b, 2 * b}, {b, 2 * b, 2 * b}, {b, b, 0}}),
        layout({{0, 0, 2 * b}, {0, b, 0}, {0, 0, b}}));
    run->gas().initialize([&](auto const &x) {
        Complex const basis = std::polar(amplitude, k * x[2]);
        double const rho = 1. + basis.real();
        double const m = (mode.gas * basis).real();
        double const thermal = (1. / wave::gamma + basis.real()) / (wave::gamma - 1.);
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
        forEach(box, [&](Point const &x) {
            auto u = mesh.cell(p, box.flatten(x));
            auto const basis = amplitude * wave::cell(w, x[2]);
            for (int j : {0, 1}) {
                Complex const perturbation = mode.ratio[j] * basis;
                u[j ^ reverse] = {fraction[j] * (1. + perturbation.real()),
                    {0., 0., fraction[j] * (mode.gas * perturbation).real()}};
            }
            // Move the caller's complete state along with the radius.
            if (order.swap) std::swap(u[0], u[1]);
        });
    }
    return run;
}

// On one coarse gas cell the native bin's fine leaves share the same
// Epstein fraction b_j. Their velocity deviations shrink by (1-b_j).
// Retain the measured mean impulse and the original deviations instead.
// Only the lost variance is returned from gas heat, never from a remap.
class Mean {
    d::CouplingPlan plan_;
    std::vector<dust::Vector> saved_;
    std::vector<double> thermal_;
    bool reverseDebits_;    // First-step diagnostic on identical native inputs only.

    void groups(Run const &run, auto const &fn) const {
        plan_.visit(run.gas(), run.gasStamp(), run.leaves(), run.dustStamp(),
            [&](auto const &tile, auto gas, auto dust) {
                if (!tile.gasCoarse) return;
                require(!tile.depth && tile.levels == 1, "Expected whole 2:1 dust group");
                fn(tile, gas, dust);
            });
    }

    static void cells(auto &mesh, d::CouplingTile const &tile, auto const &fn) {
        auto const &box = mesh.region(tile.finePatch).box;
        forEach(tile.leaves(), [&](Point const &x) {
            fn(mesh.cell(tile.finePatch, box.flatten(x)));
        });
    }

    static double internal(auto const &u, int i) {
        double value = u[4][0][i];
        for (int j = 0; j < 3; ++j)
            value -= .5 * u[j][0][i] * u[j][0][i] / u[3][0][i];
        return value;
    }

    double project(dust::LeafMesh const &mesh, d::CouplingTile const &tile, std::size_t &at) {
        std::array<long double, 2> mass{};
        std::array<std::array<long double, 3>, 2> impulse{};
        auto cursor = at;
        cells(mesh, tile, [&](auto u) {
            for (int j : {0, 1}) {
                auto const &old = saved_[cursor++];
                mass[j] += u[j].rho;
                for (int t = 0; t < 3; ++t)
                    impulse[j][t] += static_cast<long double>(u[j].momentum[t]) - old[t];
            }
        });
        long double loss = 0;
        cells(mesh, tile, [&](auto u) {
            // Each bin's impulse is independent. Only the energy debit
            // adds contributions from both bins into a single sum.
            for (int k : {0, 1}) {
                int const j = k ^ reverseDebits_;
                auto &next = saved_[at + j];
                double const rho = u[j].rho;
                for (int t = 0; t < 3; ++t) {
                    next[t] = double(next[t] + rho * impulse[j][t] / mass[j]);
                    long double const m = u[j].momentum[t];
                    loss += (next[t] - m) * (next[t] + m) / rho;
                }
            }
            at += 2;
        });
        require(std::isfinite(loss) && loss >= -1.e-20L, "Negative bin variance loss");
        return double(loss / 16);    // one half times the 1/8 fine volume fraction
    }

public:
    explicit Mean(Run const &run, bool reverseDebits = false)
      : plan_(run.gas(), run.gasStamp(), run.leaves(), run.dustStamp()), reverseDebits_(reverseDebits) {}

    // Native pre-publication observer: read only, no communication.
    void capture(Links const &links, Run const &run) {
        saved_.clear();
        thermal_.clear();
        groups(run, [&](auto const &tile, auto g, auto f) {
            if (links.me == g)
                thermal_.push_back(internal(run.gas().state(tile.coarse.patch), tile.coarse.index));
            if (links.me == f)
                cells(run.leaves(), tile, [&](auto u) {
                    for (auto const &bin : u) {
                        require(bin.rho > 0, "Empty acoustic bin");
                        saved_.push_back(bin.momentum);
                    }
                });
        });
    }

    // This is a benchmark correction after the native transaction. A failed
    // study discards its run. There is no extra production rollback claim.
    std::size_t apply(Links const &links, Run &run, dust::Traffic &traffic) {
        std::vector<std::vector<double>> rows(links.sites);
        Links::checked([&] {
            std::size_t at = 0;
            groups(run, [&](auto const &tile, auto g, auto f) {
                if (links.me == f) rows[g].push_back(project(run.leaves(), tile, at));
            });
            require(at == saved_.size(), "Missing mixed bin");
        });
        for (std::size_t p = 0; p < rows.size(); ++p)
            if (p != links.me && !rows[p].empty()) {
                traffic.bytes += rows[p].size() * sizeof(double);
                ++traffic.packets;
            }
        auto heat = d::exchange(std::move(rows));
        Links::checked([&] {
            std::vector<std::size_t> cursor(links.sites);
            std::size_t at = 0, index = 0;
            groups(run, [&](auto const &tile, auto g, auto f) {
                if (links.me == f)
                    cells(run.leaves(), tile, [&](auto u) {
                        for (auto &bin : u) bin.momentum = saved_[at++];
                    });
                if (links.me != g) return;
                auto &u = run.gas().state(tile.coarse.patch);
                int const i = tile.coarse.index;
                double const before = internal(u, i);
                u[4][0][i] -= heat[f].at(cursor[f]++);
                double const after = internal(u, i);
                require(after > 0 && after >= thermal_.at(index++) - 2.e-15,
                    "Variance correction exceeds available heat");
                u[5][0][i] += Gas::State::entropyTracer(after) - Gas::State::entropyTracer(before);
            });
            for (std::size_t p = 0; p < cursor.size(); ++p)
                require(cursor[p] == heat[p].size(), "Unconsumed heat correction");
        });
        return saved_.size() * sizeof(dust::Vector) + thermal_.size() * sizeof(double);
    }
};

struct Result {
    double heat = 0, damping = 0, speed = 0, worst = 0, orderError = 0;
};

struct Study {
    Ledger l;
    dust::Traffic correction;
    std::size_t peak = 0;
    std::vector<double> history;

    Result measure(Links const &links, Run const &run, Mode const &mode,
        bool mean, bool reverse, double first) const {
        auto const &v = l.start;
        auto const &u = l.current;
        enum Column { Mg, Md, Px, Py, Pz, Energy, Transport, Mixing, Heat, Gas, Dust,
            Gmove, Dmove, Source, Messages, Extra, Packets, Storage, Grid, Transfers, Count };
        std::vector<std::vector<double>> rows(links.sites);
        auto &row = rows[0];
        row = {double(u.gas - v.gas), double(u.dust - v.dust),
            double(u.pg[0] - v.pg[0] + u.pd[0] - v.pd[0]),
            double(u.pg[1] - v.pg[1] + u.pd[1] - v.pd[1]),
            double(u.pg[2] - v.pg[2] + u.pd[2] - v.pd[2]),
            double(u.energy - v.energy + (u.kinetic - v.kinetic)), double(l.transport),
            double(l.remap), double(l.heat), double(l.gasFiner), double(l.dustFiner),
            double(l.gasMoved), double(l.dustMoved), double(l.source.bytes), double(l.source.packets),
            double(correction.bytes), double(correction.packets), double(peak),
            double(l.grid.bytes), double(l.grid.packets)};
        auto const fit = [&](auto const &mesh, auto const &read) {
            wave::Fit sums;
            long double mass = 0;
            for (std::size_t p = 0; p < mesh.size(); ++p) {
                if (!mesh.owns(p)) continue;
                auto const &[level, box] = mesh.region(p);
                int const w = width * amr::refinementPower(level);
                long double const dv = 1.L / (w * w * w);
                forEach(box, [&](auto const &x) {
                    auto const [rho, m] = read(p, box.flatten(x));
                    sums.add(wave::cell(w, x[2]), dv, rho, m);
                    mass += dv * rho;
                });
            }
            sums.append(row);
            row.push_back(double(mass));
        };
        fit(run.gas(), [&](auto p, auto i) {
            auto const &state = run.gas().state(p);
            return std::pair{state[3][0][i], state[2][0][i]};
        });
        for (int j : {0, 1})
            fit(run.leaves(), [&](auto p, auto i) {
                auto const &bin = run.leaves().cell(p, i)[j ^ reverse];
                return std::pair{bin.rho / fraction[j], bin.momentum[2] / fraction[j]};
            });
        row.insert(row.end(), history.begin(), history.end());
        auto incoming = d::exchange(std::move(rows));
        Result result;
        Links::checked([&] {
            if (links.me) return;
            constexpr std::size_t base = Count + 24;
            std::vector<double> a(base + history.size());
            for (auto const &values : incoming) {
                require(values.size() == a.size(), "Missing two-bin budget");
                for (std::size_t i = 0; i < a.size(); ++i)
                    if (i == Storage) a[i] = std::max(a[i], values[i]);
                    else a[i] += values[i];
            }
            auto const phase = amplitude * std::exp(mode.s * duration);
            Complex momentum{};
            for (int j : {0, 1, 2}) {
                auto const *p = a.data() + Count + 8 * j;
                require(std::abs(p[7] - 1.) < 1.e-12, "Changed component mass");
                double const det = std::fma(p[0], p[2], -p[1] * p[1]);
                require(det > .1, "Degenerate two-bin fit");
                auto const target = j ? phase * mode.ratio[j - 1] : phase;
                for (int f : {0, 1}) {
                    auto const *q = p + 3 + 2 * f;
                    Complex const actual{std::fma(p[2], q[0], -p[1] * q[1]) / det,
                        std::fma(p[0], q[1], -p[1] * q[0]) / det};
                    double const error = std::abs(actual / (f ? target * mode.gas : target) - 1.);
                    require(std::isfinite(error), "Invalid two-bin mode");
                    result.worst = std::max(result.worst, error);
                    if (f) momentum += (j ? fraction[j - 1] : 1.) * actual;
                }
            }
            auto const ratio = momentum / (amplitude * mode.mixture);
            result.damping = -std::log(std::abs(ratio)) / duration;
            result.speed = -std::arg(ratio) / (k * duration);
            result.heat = a[Heat];
            double const dp = std::hypot(a[Px], a[Py], a[Pz]);
            double const balance = a[Energy] + a[Transport] + a[Mixing];
            double residual = 0;
            for (std::size_t i = base; i < a.size(); i += 2) {
                require(a[i] < 0 && a[i + 1] > 0, "Non-dissipative two-bin step");
                residual = std::max(residual, std::abs(a[i] + a[i + 1]));
            }
            std::printf("bins sites=%zu mean=%d reverse=%d first=%g damping=%.10g exact=%.10g "
                        "speed=%.10g ref=%.10g worst=%.10g heat=%.10g analytic=%.10g "
                        "dm=%g/%g dp=%g dE=%g residual=%g fv=%g collapse=%g finer=%.0f/%.0f "
                        "moved=%.0f/%.0f source=%.0f/%.0f grid=%.0f/%.0f extra=%.0f/%.0f saved=%.0f\n",
                links.sites, int(mean), int(reverse), first, result.damping, -mode.s.real(),
                result.speed, -mode.s.imag() / k, result.worst, a[Heat], mode.heat(first),
                a[Mg], a[Md], dp, balance, residual, a[Transport], a[Mixing], a[Gas], a[Dust],
                a[Gmove], a[Dmove], a[Source], a[Messages], a[Grid], a[Transfers],
                a[Extra], a[Packets], a[Storage]);
            require(dp < 1.e-12 && std::abs(balance) < 1.e-13 && residual < 1.e-14 &&
                a[Transport] > 0 && a[Mixing] > 0 && result.damping > 0 && result.worst < .05,
                "Invalid two-bin budget or fit");
            if (links.sites > 1)
                require(a[Gas] && a[Dust] && a[Gmove] && a[Dmove] && a[Source] && a[Messages] &&
                    a[Grid] && a[Transfers] && (mean ? a[Extra] && a[Packets] : !a[Extra]),
                    "Missing two-bin remote work");
        });
        return result;
    }
};

#include "grain_order.ipp"

Result evolve(Links const &links, Mode const &mode, bool mean, bool reverse, bool restart,
    bool canonical, dispersion::projection::Geometry &geometry) {
    bool const write = links.sites == 2;
    // BinsResume passes the reversed table directly to the reader.
    auto cfg = parameters(mode, reverse);
    Order const order(cfg, canonical);
    require(order.swap == (reverse && canonical), "Unexpected bin ordering");
    std::string const prefix = mean ? "bins_mean" : "bins_leaf";
    auto const pending = prefix + "_pending.h5", finish = prefix + "_end.h5";
    Study study;
    auto &l = study.l;
    std::unique_ptr<Run> run;
    if (restart) {
        l.record(IO::restore(links, run, pending, cfg));
        require(run->pending() && run->steps() == count / 2, "Missing two-bin regrid");
        if (mean) {
            bool rejected = false;
            auto const *previous = run.get();
            auto incompatible = cfg;
            incompatible.grain.radius *= 2.;
            try { IO::restore(links, run, pending, incompatible); }
            catch (std::exception const &) { rejected = true; }
            Links::checked([&] {
                require(rejected && run.get() == previous, "Accepted a changed grain radius");
            });
        }
    } else run = start(mode, cfg, reverse, order);
    double const first = run->time();
    l.start = l.current = totals<true>(*run);
    std::unique_ptr<Mean> control;
    while (run->steps() < count) {
        if (run->pending()) {
            control.reset();
            bool const dustDue = run->steps() == count / 2;
            if (dustDue && reverse) permutation(links, *run, mode, order, pending);
            if (dustDue && (!reverse || restart)) {
                if (write) l.record(IO::save(links, *run, pending));
                else if (!restart) compare(links, *run, pending.c_str());
                if (mean && (write || restart)) {
                    bool rejected = false, visited = false;
                    auto const stamp = run->dustStamp();
                    try {
                        run->regrid(links, [&](auto const &, auto const &, auto const &report) {
                            visited = report.dust.changed && !report.gas.changed;
                            if (links.me + 1 == links.sites)
                                throw std::domain_error("Two-bin migration veto");
                        });
                    } catch (std::exception const &) { rejected = true; }
                    Links::checked([&] {
                        require(rejected && visited && run->dustStamp() == stamp,
                            "Two-bin veto missed remap");
                    });
                    if (restart) permutation(links, *run, mode, order, pending);
                    else compare(links, *run, pending.c_str());
                }
            }
            auto const change = run->regrid(links);
            require(change.dust.changed == dustDue && change.gas.changed != dustDue,
                "Expected independent two-bin regrids");
            l.record(*run, change);
        }
        if (mean && !control) control = std::make_unique<Mean>(*run);
        double const next = duration * (run->steps() + 1) / count;
        Budget before;
        l.advance<true>(links, *run, next, [&] {
            if (control) control->capture(links, *run);
        }, dust::DragSampling::leaf, nullptr, &before);
        same(run->time(), next);
        if (control) {
            study.peak = std::max(study.peak, control->apply(links, *run, study.correction));
            auto const after = totals<true>(*run);
            l.heat += after.energy - l.current.energy;
            l.current = after;
        }
        auto const gasChange = l.current.gasKinetic - before.gasKinetic;
        study.history.push_back(double(gasChange + (l.current.kinetic - before.kinetic)));
        study.history.push_back(double((l.current.energy - before.energy) - gasChange));
    }
    require(run->changes() == 1 && run->gasChanges() == 1 && run->pending(),
        "Wrong two-bin terminal schedule");
    Links::checked([&] { geometry.check(*run, !mean); });
    auto result = study.measure(links, *run, mode, mean, reverse && !order.swap, first);
    if (reverse) result.orderError = permutation(links, *run, mode, order, finish);
    else if (write) l.record(IO::save(links, *run, finish));
    else compare(links, *run, finish.c_str());
    return result;
}

void check(Links const &links, std::string const &name) {
    bool const restart = name == "BinsResume";
    bool const raw = name == "BinsRaw";
    bool const order = raw || name == "BinsOrder";
    require((links.sites == 2 && (order || name == "BinsWrite")) ||
        (links.sites == 1 && (restart || name == "BinsOne")), "Invalid two-bin control");
    Mode const mode;
    if (order && !raw) {
        trace(links, mode, false);
        trace(links, mode, true);
        trace(links, mode, true, true);
    }
    dispersion::projection::Geometry geometry;
    bool const reverse = order || restart, canonical = !raw && !restart;
    auto const leaf = evolve(links, mode, false, reverse, restart, canonical, geometry);
    auto const mean = evolve(links, mode, true, reverse, restart, canonical, geometry);
    require(leaf.orderError < 1.e-12, "Order-sensitive native grain update");
    require(mean.orderError < 1.e-12, "Order-sensitive mean grain update");
    if (!links.me)
        std::printf("bins delta_damping_error=%g delta_heat=%g delta_worst=%g\n",
            std::abs(mean.damping + mode.s.real()) - std::abs(leaf.damping + mode.s.real()),
            mean.heat - leaf.heat, mean.worst - leaf.worst);
}

}    // namespace bins
