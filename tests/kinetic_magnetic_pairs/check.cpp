#include <algorithm>
#include <array>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include <stdexcept>
#include <utility>
#include <vector>

#include "physical_constants.hpp"
#include "kinetic_magnetic_pairs_slab.hpp"

namespace {

using namespace radiation::magnetic;
constexpr auto par = Mode::parallel, perp = Mode::perpendicular;
constexpr double bohr = PhysicalConstants::bohrRadius<double>();

void check(bool condition, char const *message) {
    if (!condition) {
        throw std::runtime_error(message);
    }
}

void near(double value, double expected, double tolerance = 2.e-12) {
    if (!(std::abs(value - expected) <= tolerance * std::max(1., std::abs(expected)))) {
        std::cerr << std::setprecision(17) << "got " << value << ", expected " << expected << '\n';
        throw std::runtime_error("Comparison failed");
    }
}

void reject(auto call) {
    try {
        call();
    } catch (std::logic_error const &) {
        return;
    }
    throw std::runtime_error("Missing rejection");
}

Segment path(double b, double a, double z, double cm = 1) {
    return {cm / lightSpeed, b * criticalGauss, 0, a, z, 1};
}

void thresholds() {
    near(opticalDepth(4, par, path(0, .8, 1)), 0);
    near(opticalDepth(4, par, path(.1, 0, .5)), 0);
    near(opticalDepth(4, perp, path(.15, .5, .53)), 0);
    check(opticalDepth(4, par, path(.15, .5, .53)) > 0, "Ground onset");
    check(opticalDepth(4, perp, path(.15, .5, .54)) > 0, "Excited onset");
    reject([] { opticalDepth(4, par, path(.15, .5, .5)); });
    reject([] { opticalDepth(8, par, path(.1, 0, 1)); });
    reject([] { opticalDepth(2, par, path(1, 0, 1.01)); });
    reject([] { opticalDepth(2, par, {1, 1.e12, 1.e-12, 0, 1, 1}); });

    // Daugherty & Harding (1983), Eqs. 6-8. w=13/4, p01=3/4,
    // E'0=5/4, E'1=2. Both assignments included exactly once.
    auto const p = path(39. / 32, 1, 1);
    double const a = std::exp(-13. / 3) / bohr;
    near(opticalDepth(3.25, par, p) / a, 24 / (13 * std::sqrt(105.)) + 47. / 12, 2.e-10);
    near(opticalDepth(3.25, perp, p) / a, 1.25, 2.e-10);
    double const fraction00 = 24 / (13 * std::sqrt(105.)) / (24 / (13 * std::sqrt(105.)) + 47. / 12);
    int ground = 0;
    for (int i = 0; i < 1024; ++i) {
        Ray ray(3.25, par, 1, 1);
        auto const uniform = [=] { return (i + .5) / 1024; };
        check(ray.advance(p, uniform, [&](Pair const &pair) {
            ground += pair.electron.level == 0 && pair.positron.level == 0;
            near(pair.electron.gamma() + pair.positron.gamma(), 3.25);
            near(pair.electron.parallel + pair.positron.parallel, 0);
        }), "No channel selected");
    }
    near(ground / 1024., fraction00, .5 / 1024);
    // Both nonzero, equal levels: no exchange multiplicity.
    double const w = std::sqrt(13.), norm = std::exp(-6.5) / bohr;
    detail::Channel const c{1, 1, 2 * std::sqrt(3.), 0};
    near(detail::point(c, w, 1, w, par) / norm, 206. / 13, 2.e-10);
    near(detail::point(c, w, 1, w, perp) / norm, 5., 2.e-10);
}

// Medin & Lai (2010), B14. Substitute x = sec(t), then an independent
// composite midpoint rule. Compare the full integrated ground resonance.
void flight() {
    constexpr double b = .085, radius = 1.e8, epsilon = 200;
    double const end = (1 + .8 * (std::sqrt(1 + 2 * b) - 1) + 1) / epsilon;
    double const angle = std::acos(2 / (epsilon * end));
    double reference = 0;
    constexpr int n = 32768;
    for (int i = 0; i < n; ++i) {
        double const u = std::cos(angle * ((i + .5) / n));
        reference += std::exp(-2 / (b * u * u));
    }
    reference *= (angle / n) * (2 * radius * b / (bohr * epsilon * epsilon));
    double const depth = opticalDepth(epsilon, par, path(b, 0, end, radius * end));
    near(depth / reference, 1, 1.e-9);
    near(opticalDepth(epsilon, par, path(b, end, 0, radius * end)), depth);
    Ray source(epsilon, par, 10, .4 * depth);
    Ray ray(std::move(source));
    near(source.weight(), 0);
    auto const u = [] { return .1; };
    auto const sink = [](Pair const &) {};
    double const s = 1 / epsilon;
    check(!ray.advance(path(b, 0, s, radius * s), u, sink), "Premature conversion");
    near(ray.elapsedSeconds() * lightSpeed, radius * s);
    check(ray.advance(path(b, s, end, radius * (end - s)), u, sink), "Missed conversion");
    double const d = ray.distanceCm();
    check(d > 2 * radius / epsilon && d < radius * end, "Wrong flight distance");
    near(opticalDepth(epsilon, par, path(b, 0, d / radius, d)) / depth, .4, 1.e-10);
    reject([&] { (void)ray.advance(path(b, 0, end), u, sink); });
    near(ray.weight(), 0);
    std::cout << "B14 depth " << depth << " reference " << reference << " conversion_cm " << d << '\n';

    Ray sharp(4, par, 1, .001);
    check(sharp.advance(path(1, .5, .6), u, sink), "Moving resonance at step start");
    double const coefficient = std::exp(-2.) / (4 * bohr);
    near(sharp.distanceCm() / (.4 * std::pow(.001 / (2 * coefficient), 2)), 1, 1.e-9);
    Ray closing(4, par, 1, opticalDepth(4, par, path(1, .6, .5)));
    check(closing.advance(path(1, .6, .5), u, sink), "Missing endpoint conversion");
    Ray early(12, par, 1, 1);
    check(early.advance(path(.2, 0, 1, 1.e7), u, sink), "Failure before cutoff");
    Ray escape(12, par, 1, 1);
    reject([&] { (void)escape.advance(path(.2, 0, 1, 1.e-15), u, sink); });
    near(escape.distanceCm(), 0);
    near(escape.remainingDepth(), 1);
}

void multilevel() {
    // Interior of every resolved band, in both directions. The rate at a
    // fixed w must scale as sin(theta) even when cos(theta) rounds to 1.
    constexpr double b = .25;
    for (int j = 0; j <= 12; ++j) {
        double const w = 1 + std::sqrt(1 + 2 * b * (j + .37));
        for (Mode mode : {par, perp}) {
            if (j == 0 && mode == perp) {
                continue;
            }
            double const normal = opticalDepth(w, mode, path(b, 1, 1));
            double const angle = 0x1p-36;
            double const epsilon = w / angle;
            auto segment = path(b, angle, angle, 2 / (normal * angle));
            near(opticalDepth(epsilon, mode, segment), 2);
            for (int sign : {-1, 1}) {
                segment.along = sign;
                Ray ray(epsilon, mode, 1, 1);
                auto const sink = [&](Pair const &p) {
                    near((p.electron.gamma() + p.positron.gamma()) / epsilon, 1);
                    near((p.electron.parallel + p.positron.parallel) / epsilon, sign);
                    near(p.recoil1, w);
                    for (auto const &l : {p.electron, p.positron}) {
                        near(l.perpendicular * l.perpendicular, 2 * b * l.level);
                        check(l.level <= j, "Closed channel selected");
                    }
                };
                check(ray.advance(segment, [] { return .731; }, sink), "Multilevel conversion");
            }
        }
    }
}

void convergence() {
    // A curved field, sampled only at segment boundaries. Independently
    // integrate the smooth ground rate over the exact sin(theta) path.
    auto const sine = [](double t) { return std::sin(.57 + .032 * t); };
    auto const depth = [&](int count) {
        double tau = 0;
        for (int i = 0; i < count; ++i) {
            tau += opticalDepth(4, par, path(.4, sine(double(i) / count),
                sine(double(i + 1) / count), 1. / count));
        }
        return tau;
    };
    double reference = 0;
    constexpr int n = 65536;
    for (int i = 0; i < n; ++i) {
        double const s = sine((i + .5) / n), x = 2 * s;
        reference += .2 * s / (x * x * std::sqrt(x * x - 1)) * std::exp(-5 * x * x);
    }
    reference /= n * bohr;
    double last = 1;
    for (int grid : {4, 8, 16, 32, 64}) {
        double const error = std::abs(depth(grid) / reference - 1);
        std::cout << "segments " << grid << " relative_error " << error << '\n';
        check(error < .28 * last, "No angular convergence");
        last = error;
    }
}

void attenuation() {
    auto const p = path(.165, .8, .8);
    double const rate = .8 * (.15375 / .225) * std::exp(-44. / 3) / bohr;
    near(opticalDepth(2.75, perp, p) / rate, 1, 2.e-10);
    constexpr int n = 2048;
    for (double depth : {.125, .5, 1., 3.}) {
        double alive = 0;
        for (int i = 0; i < n; ++i) {
            Ray ray(2.75, perp, 1, -std::log((i + .5) / n));
            bool const converted = ray.advance(path(.165, .8, .8, depth / rate),
                [] { return .3; }, [](Pair const &) {});
            check(converted == (ray.weight() == 0), "Parent count");
            alive += ray.weight();
        }
        near(alive / n, std::exp(-depth), .5 / n);
    }
}

Pair convert(double branch, int along = 1) {
    Ray ray(2.75, perp, 3, 1);
    auto p = path(.165, .8, .8);
    p.along = along;
    Pair event{};
    check(ray.advance(p, [=] { return branch; }, [&](Pair pair) { event = pair; }), "01 conversion");
    near(event.electron.gamma() + event.positron.gamma(), 2.75);
    near(event.electron.parallel + event.positron.parallel, along * 1.65);
    near(event.recoil1, 2.2);
    near(event.weight, 3);
    return event;
}

void spectra() {
    // Medin & Lai B1-B5: both signs of p'=0.225, electron or positron excited.
    std::array<double, 4> const expected{1.6375, 1.1125, 1.3, 1.45};
    for (int i = 0; i < 4; ++i) {
        auto const event = convert((i + .5) / 4);
        near(event.electron.gamma(), expected[i]);
        near(event.positron.gamma(), expected[i ^ 1]);
        near(event.electron.perpendicular, i % 2 == 0 ? std::sqrt(.33) : 0);
        near(convert((i + .5) / 4, -1).electron.parallel,
            -convert(((i ^ 2) + .5) / 4).electron.parallel);
    }

    std::mt19937_64 engine(67);
    auto const u = [&] { return std::generate_canonical<double, 53>(engine); };
    auto ultra = convert(.1);
    ultra.electron.parallel = 1.e9;
    auto const back = decayFundamental(ultra, true, [] { return 0.; });
    near(back.energy * 2.e9 / .165, 1);
    near(back.parallel / back.energy, -1);
    auto const initial = convert(.1);
    double const m = std::sqrt(1.33);
    double mean = 0, second = 0;
    constexpr int n = 32768;
    for (int i = 0; i < n; ++i) {
        auto pair = initial;
        auto const photon = decayFundamental(pair, true, u);
        near(pair.electron.gamma() + pair.positron.gamma() + photon.energy, 2.75);
        near(pair.electron.parallel + pair.positron.parallel + photon.parallel, 1.65);
        near(pair.recoil1 + photon.transverse1, 2.2);
        near(pair.recoil2 + photon.transverse2, 0);
        near(std::hypot(photon.parallel, photon.transverse1, photon.transverse2), photon.energy);
        auto const &l = initial.electron;
        double const energy = (photon.energy * l.gamma() - photon.parallel * l.parallel) / m;
        check(energy >= .165 / m - 1.e-13 && energy <= m - 1 + 1.e-13, "Cyclotron spectral support");
        double const mu = (photon.parallel * l.gamma() - photon.energy * l.parallel) / (m * energy);
        mean += mu;
        second += mu * mu;
        if (i == 0) {
            reject([&] { (void)decayFundamental(pair, true, u); });
        }
    }
    double moment = 0, total = 0;
    for (int i = 0; i < 1024; ++i) {
        double const mu = (i + .5) / 1024;
        double const xi = std::sqrt((1 + .33 * mu * mu) / 1.33);
        double const f = (1.33 - 1 / xi) * std::exp(-(1 - xi) / (1 + xi)) / std::pow(1 + xi, 2);
        total += f;
        moment += f * mu * mu;
    }
    near(mean / n, 0, .015);
    near(second / n, moment / total, .008);
    std::cout << "secondary <mu^2> " << second / n << " reference " << moment / total << '\n';
}

void deposition() {
    auto const pair = convert(.1);
    radiation::PairModel model{{1., pair.positron.gamma(), 1.5, 1.75}};
    model.leptonTransport = true;
    for (int order = 1; order <= 4; ++order) {
        model.leptonOrder = order;
        std::vector<double> minus(model.bins()), plus(model.bins());
        Slab const slab(model, minus, plus, 6);
        Ray input(2.75, perp, 3, 1);
        check(input.advance(path(.165, .8, .8), [] { return .1; }, slab), "Missing shell injection");
        near(input.weight(), 0);
        auto const measure = [&](auto const &bins, Lepton const &l) {
            double number = 0, energy = 0, parallel = 0;
            for (std::size_t k = 0; k < model.gammas.size(); ++k) {
                double const g = model.gammas[k];
                number += bins[k];
                energy += g * bins[k];
                parallel += std::sqrt(g * g - 1) * bins[model.index(k, 1)];
                check(bins[k] >= std::abs(bins[model.index(k, 1)]), "Dipole bound");
                if (order >= 2 && k != 0) {
                    near(bins[model.index(k, 4)] + 2 * bins[model.index(k, 7)], bins[k]);
                }
                if (order >= 3) {
                    near(bins[model.index(k, 9)] + 2 * bins[model.index(k, 12)], bins[model.index(k, 1)]);
                }
                if (order == 4) {
                    near(bins[model.index(k, 16)] + 2 * bins[model.index(k, 19)], bins[model.index(k, 4)]);
                    near(bins[model.index(k, 19)] + 4 * bins[model.index(k, 23)] / 3, bins[model.index(k, 7)]);
                }
            }
            near(number, .5);
            near(energy, .5 * l.gamma());
            near(parallel, .5 * l.parallel);
            return number;
        };
        near(measure(plus, pair.positron) - measure(minus, pair.electron), 0);
        reject([&] { Slab bad(model, minus, minus, 6); });
    }
    model.leptonOrder = 1;
    model.gammas = {1, 1.5, 2};
    std::vector<double> minus(model.bins()), plus(model.bins());
    Slab const coarse(model, minus, plus, 6);
    Ray ray(2.75, perp, 3, 1);
    auto const u = [] { return .1; };
    reject([&] { (void)ray.advance(path(.165, .8, .8), u, coarse); });
    near(ray.weight(), 3);
    near(ray.distanceCm(), 0);
    near(ray.remainingDepth(), 1);
    check(minus == std::vector<double>(model.bins()) && plus == minus, "Partial deposition");
    Lepton const slow{1.e-4, 0, 0};
    radiation::PairModel slowGrid{{1, slow.gamma(), 2}};
    slowGrid.leptonTransport = true;
    Slab const rest(slowGrid, minus, plus, 6);
    rest(Pair{slow, slow, 6, 0, 0, 0});
    near(minus[1], 1);
    near(plus[1], 1);
    radiation::PairModel thermal;
    reject([&] { Slab bad(thermal, minus, plus, 6); });
}

}    // namespace

int main() {
    std::cout << std::setprecision(12);
    thresholds();
    flight();
    multilevel();
    convergence();
    attenuation();
    spectra();
    deposition();
    std::cout << "All kinetic conversion checks passed.\n";
}
