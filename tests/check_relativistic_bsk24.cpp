// BSk24 transfer in a varying volume element, including the stellar exterior.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <limits>
#include <stdexcept>
#include <string_view>
#include <vector>

#include "relativistic_amr.hpp"

namespace {

using namespace amr::relativistic;
namespace fo = fo_ccz4;
constexpr valencia::Eos eos{1.75, true};
constexpr double floorRho = 1.e-10;
constexpr auto fine = [](auto, auto const &, int) { return 1; };
constexpr auto coarse = [](auto, auto const &, int) { return 0; };

void require(bool ok, char const *why) {
    if (!ok) throw std::runtime_error(why);
}

valencia::Parameters parameters() {
    valencia::Parameters p;
    p.hybrid = true;
    p.gamma = eos.gamma;
    p.atmosphere = {floorRho, 1.e-18};
    return p;
}

valencia::State cold(double phi, double rho) {
    auto g = fo::minkowski();
    g[fo::logPhi] = phi;
    double const pressure = std::max(1.e-18, valencia::cold(rho).pressure);
    return {g, valencia::fromPrimitive(g, {rho, {}, pressure}, eos)};
}

auto integrals(auto const &grid) {
    valencia::Conserved sum{};
    grid.visit([&](auto, auto const &u, double dv, int) {
        require(valencia::admissible(u.geometry, u.fluid, eos), "invalid transferred fluid");
        for (std::size_t f = 0; f < sum.size(); ++f) sum[f] += dv * u.fluid[f];
    });
    return sum;
}

// Even static cold states can require extra energy after restriction.
// Arithmetic averaging of exp(-3 logPhi) is larger than evaluating it
// at the mean logPhi. The inferred proper density increases at fixed tau/D.
void coldDeficit() {
    auto u = cold(-0.1, 2.e-6);
    auto const v = cold(0., 2.e-6);
    for (std::size_t f = 0; f < u.size(); ++f) u[f] = (u[f] + v[f]) / 2;
    fo::project(u.geometry);
    require(!valencia::admissible(u.geometry, u.fluid, eos) &&
        valencia::admissible(u.geometry, u.fluid, eos, nullptr, true), "missing cold deficit");
}

template <int N>
void restriction() {
    Grid<2, valencia::Coupled, N> grid({4, 1, 2, 1., true, false}, parameters());
    grid.initialize([](auto x) { return cold(0.5 * std::min(0., x[0] - 0.5), 2.e-6); }, fine);
    auto const before = integrals(grid);
    require(grid.cells() == 64 && grid.regrid(coarse), "valid sibling group must coarsen");
    require(grid.cells() == 40 && grid.rejectedCoarsenings() > 0, "must retain the cold half");
    auto const after = integrals(grid);
    for (std::size_t f = 0; f < before.size(); ++f)
        require(std::abs(after[f] - before[f]) < 1.e-19, "matter changed during restriction");
    require(!grid.floorMass() && !grid.floorEnergy(), "cold transfer injected matter or heat");
    int visits = 0;
    require(grid.regrid([&](auto, auto const &, int) { ++visits; return 1; }), "restore fine mesh");
    if constexpr (N == 1) require(visits == 40, "tagger missed cell-average siblings");
    require(grid.cells() == 64 && grid.changes() == 2, "unexpected split count");
}

// Compare the lower bracket plus inverse cold solve against independently
// constructed cold conserved states, including a nondiagonal metric.
void coldMinimum() {
    auto g = fo::minkowski();
    g[fo::logPhi] = -.15;
    g[fo::metric(1, 0)] = .2;
    for (double rho : {2.e-10, 1.e-6, 7.e-4, 2.e-3}) {
        for (double speed : {0., .001, .2, .5}) {
            auto const p = valencia::cold(rho).pressure;
            auto const v = valencia::fromPrimitive(g, {rho, {speed, -.3 * speed, .4 * speed}, p}, eos);
            double const t = valencia::detail::coldEnergy(g, v, eos, 1.01 * floorRho);
            require(std::abs(t - v[valencia::tau]) < 64 * std::numeric_limits<double>::epsilon()
                * v[valencia::tau], "incorrect moving cold minimum");
        }
    }
}

// A cell near a surface can have enough integrated energy even when the
// common conservative mean violates the momentum bound at just one node.
void coldRedistribution() {
    using Element = std::array<valencia::State, 27>;
    using Limiter = valencia::Coupled::Limiter<3, 3>;
    auto const params = parameters();
    auto const air = params.atmosphere;
    auto same = [](Element const &a, Element const &b) {
        for (int i = 0; i < 27; ++i) {
            if (a[i].geometry != b[i].geometry) return false;
            for (int k = 0; k <= valencia::tau; ++k) {
                double const x = a[i].fluid[k], y = b[i].fluid[k];
                if (x != y && !(std::isnan(x) && std::isnan(y))) return false;
            }
        }
        return true;
    };
    auto refusal = [&](Element u, valencia::Eos closure, valencia::Atmosphere atmosphere) {
        auto const before = u;
        require(!Limiter::redistributeEnergy(u, closure, atmosphere), "unexpected energy transfer");
        require(same(u, before), "partly applied energy transfer");
    };

    Element u;
    u.fill(cold(0, 1.e-5));
    for (auto &s : u) s.fluid = {3.e-6, 0, 0, 1.e-5, 7.e-7};
    u[0].geometry[fo::logPhi] = .35;
    require(!valencia::admissible(u[0].geometry, u[0].fluid, eos, nullptr, true)
        && valencia::admissible(u[1].geometry, u[1].fluid, eos), "need a failed mean in one metric");
    refusal(u, 1.75, air);
    refusal(u, eos, {});
    auto invalid = u;
    for (double d : {-1.e-5, 0., floorRho, 2 * valencia::maxDensity(),
             std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()}) {
        invalid.back().fluid[valencia::mass] = d;
        refusal(invalid, eos, air);
    }
    invalid = u;
    for (double t : {-1.e-6, 0., std::numeric_limits<double>::infinity(),
             std::numeric_limits<double>::quiet_NaN()}) {
        invalid.back().fluid[valencia::tau] = t;
        refusal(invalid, eos, air);
    }

    std::vector<Element> data{u}, scratch(9);
    Limiter limiter;
    limiter.finish(data, scratch, 1, params, false, {1., false});
    require(limiter.limited(0) && limiter.stats.rescaledCells == 1
        && !limiter.stats.atmosphereResets && !limiter.stats.energyChange
        && !limiter.stats.massChange, "unexpected atmosphere or limiter budget");
    long double error = 0;
    for (int p = 0; p < 27; ++p) {
        auto const &s = data.front()[p];
        require(s.geometry == u[p].geometry && valencia::admissible(s.geometry, s.fluid, eos),
            "invalid post-transfer state");
        for (int k = 0; k <= valencia::mass; ++k)
            require(s.fluid[k] == u[p].fluid[k], "mass or momentum changed");
        int const w = (p % 3 == 1 ? 4 : 1) * (p / 3 % 3 == 1 ? 4 : 1) * (p / 9 == 1 ? 4 : 1);
        error += w * (static_cast<long double>(s.fluid[valencia::tau]) - 7.e-7);
    }
    require(std::abs(error) < 216 * 7.e-7 * 16 * std::numeric_limits<double>::epsilon(),
        "nonconservative cold redistribution");

    // Two corners of equal Lobatto weight. A power-of-two increment makes
    // the available energy exactly equal to the deficit at the other corner.
    u.fill(cold(0, 1.e-5));
    double const t = 1.e-5 * valencia::cold(1.e-5).epsilon;
    for (auto &s : u) s.fluid[valencia::tau] = t;
    refusal(u, eos, air);
    double const delta = std::scalbn(1., std::ilogb(t) - 2);
    u.front().fluid[valencia::tau] = t - delta;
    refusal(u, eos, air);
    u.back().fluid[valencia::tau] = t + delta;
    require(Limiter::redistributeEnergy(u, eos, air), "equal surplus and deficit");
    for (auto const &s : u) require(s.fluid[valencia::tau] == t, "incorrect cold minimum");
}

// A mean of densitized conserved states need not fit the EOS table at
// the node with the smallest volume. In the second case the proper-volume
// center also lacks kinetic energy at that corner, with surplus elsewhere.
void tableLimit(bool balance) {
    using Element = std::array<valencia::State, 27>;
    using Limiter = valencia::Coupled::Limiter<3, 3>;
    auto const params = parameters();
    Element u;
    u.fill(cold(0, .001));
    for (auto &s : u) s.fluid = {4.e-5, -3.e-5, 1.e-5, .001, .001};
    u[0].geometry[fo::logPhi] = .4;
    if (balance) {
        for (auto &s : u) s.fluid = {2.8e-4, 0, 0, 7.e-4, 1.4e-4};
        u[0].geometry[fo::logPhi] = .6;
        double const volume = std::exp(-3 * u[0].geometry[fo::logPhi]);
        auto corner = u[0].fluid;
        for (double &x : corner) x *= 216 * volume / (215 + volume);
        require(corner[valencia::mass] < volume * valencia::maxDensity()
            && !valencia::admissible(u[0].geometry, corner, eos, nullptr, true),
            "expected an in-table center with insufficient kinetic energy");
    }
    require(!valencia::admissible(u[0].geometry, u[0].fluid, eos, nullptr, true)
        && valencia::admissible(u[1].geometry, u[1].fluid, eos), "need an out-of-table mean");
    std::vector<Element> data{u}, scratch(9);
    Limiter limiter;
    limiter.finish(data, scratch, 1, params, false, {1., false});
    require(limiter.limited(0) && limiter.stats.rescaledCells == 1
        && !limiter.stats.atmosphereResets && !limiter.stats.energyChange
        && !limiter.stats.massChange, "unexpected atmosphere contribution");
    std::array<long double, 5> error{}, norm{};
    for (int p = 0; p < 27; ++p) {
        auto const &s = data[0][p];
        require(s.geometry == u[p].geometry && valencia::admissible(s.geometry, s.fluid, eos),
            "invalid state after table limiting");
        int const w = (p % 3 == 1 ? 4 : 1) * (p / 3 % 3 == 1 ? 4 : 1) * (p / 9 == 1 ? 4 : 1);
        for (int f = 0; f <= valencia::tau; ++f) {
            error[f] += w * (static_cast<long double>(s.fluid[f]) - u[p].fluid[f]);
            norm[f] += w * std::abs(u[p].fluid[f]);
        }
    }
    for (int f = 0; f <= valencia::tau; ++f) {
        require(std::abs(error[f]) <= 16 * std::numeric_limits<double>::epsilon() * norm[f],
            "nonconservative table limiting");
    }

    // The table is a hard bound. Neither a wholly overdense element
    // nor an element whose only center needs additional heat may pass.
    auto refuse = [&](Element const &v, valencia::Parameters const &options, bool initial) {
        data.front() = v;
        Limiter reject;
        try {
            reject.finish(data, scratch, 1, options, initial, {1., false});
            throw std::runtime_error("table limiter accepted invalid data");
        } catch (std::domain_error const &) {
            require(!reject.stats.rescaledCells && !reject.stats.atmosphereResets,
                "failed table limit changed counters");
            for (int p = 0; p < 27; ++p) {
                require(data[0][p].geometry == v[p].geometry && data[0][p].fluid == v[p].fluid,
                    "failed table limit changed state");
            }
        }
    };
    auto bad = u;
    bad.fill(u[0]);
    refuse(bad, params, false);
    bad = u;
    for (auto &s : bad) s.fluid[valencia::tau] = 1.e-5;
    refuse(bad, params, false);
    refuse(u, params, true);
    auto options = params;
    options.limiter = false;
    refuse(u, options, false);
    options = params;
    options.atmosphere = {};
    refuse(u, options, false);

    // A valid boosted flow can have D above the last density knot.
    // No limiting or energy correction is warranted in this case.
    auto const g = fo::minkowski();
    double const rho = .002;
    auto const boosted = valencia::fromPrimitive(g,
        {rho, {.8, 0, 0}, valencia::cold(rho).pressure + .001}, eos);
    require(boosted[valencia::mass] > valencia::maxDensity(), "expected a large W");
    data.front().fill(valencia::State{g, boosted});
    Limiter valid;
    valid.finish(data, scratch, 1, params, false, {1., false});
    require(!valid.stats.rescaledCells && !valid.stats.atmosphereResets, "modified boosted flow");
    for (auto const &s : data.front()) require(s.fluid == boosted, "changed valid matter");
}

// The completed corrector can leave excessive momentum even when every
// densitized density is within the EOS table. Energy alone cannot repair
// the original distribution, nor can ordinary contraction repair a mean
// that lies outside the cone in one of the nodal metrics.
void momentumLimit() {
    using Element = std::array<valencia::State, 27>;
    using Limiter = valencia::Coupled::Limiter<3, 3>;
    auto const params = parameters();
    Element u;
    u.fill(cold(0., 1.e-5));
    for (auto &s : u) s.fluid = {1.e-6, 2.e-7, -1.e-7, 1.e-5, 1.e-6};
    auto &g = u[0].geometry;
    g[fo::metric(0, 0)] = .01;
    g[fo::metric(1, 1)] = g[fo::metric(2, 2)] = 10.;
    g[fo::logPhi] = .1;
    u[0].fluid[0] = 1.e-4;
    require(!valencia::admissible(g, u[0].fluid, eos, nullptr, true), "need a cone violation");
    auto const weight = [](int p) {
        return (p % 3 == 1 ? 4 : 1) * (p / 3 % 3 == 1 ? 4 : 1) * (p / 9 == 1 ? 4 : 1);
    };
    valencia::Conserved mean{};
    for (int p = 0; p < 27; ++p) {
        auto const &s = u[p];
        valencia::Point const frame(s.geometry, {}, eos);
        require(s.fluid[valencia::mass] < frame.volume * valencia::maxDensity(), "need an in-table state");
        for (int f = 0; f <= valencia::tau; ++f) mean[f] += weight(p) * s.fluid[f] / 216.;
    }
    require(!valencia::admissible(g, mean, eos, nullptr, true), "need an inadmissible coordinate mean");
    auto unchanged = u;
    require(!Limiter::redistributeEnergy(unchanged, eos, params.atmosphere),
        "energy alone must not repair the original momentum distribution");
    for (int p = 0; p < 27; ++p) require(unchanged[p].fluid == u[p].fluid, "failed transfer mutated fluid");

    std::vector<Element> data{u}, scratch(9);
    Limiter limiter;
    limiter.finish(data, scratch, 1, params, false, {1., false});
    require(limiter.limited(0) && limiter.stats.rescaledCells == 1
        && !limiter.stats.atmosphereResets && !limiter.stats.energyChange
        && !limiter.stats.massChange, "unexpected atmosphere or limiter budget");
    std::array<long double, 5> error{}, norm{};
    for (int p = 0; p < 27; ++p) {
        auto const &s = data[0][p];
        require(s.geometry == u[p].geometry && valencia::admissible(s.geometry, s.fluid, eos),
            "invalid balanced volume limit");
        for (int f = 0; f <= valencia::tau; ++f) {
            error[f] += weight(p) * (static_cast<long double>(s.fluid[f]) - u[p].fluid[f]);
            norm[f] += weight(p) * std::abs(u[p].fluid[f]);
        }
    }
    for (int f = 0; f <= valencia::tau; ++f)
        require(std::abs(error[f]) <= 16 * std::numeric_limits<double>::epsilon() * norm[f],
            "nonconservative momentum limiting");

    // The new center still cannot create energy. Reject an in-table state
    // without enough integrated excess energy to supply the cold minimum.
    for (auto &s : u) s.fluid[valencia::tau] = 1.e-9;
    data[0] = u;
    Limiter reject;
    try {
        reject.finish(data, scratch, 1, params, false, {1., false});
        throw std::runtime_error("volume limiter accepted insufficient energy");
    } catch (std::domain_error const &) {
        require(!reject.stats.rescaledCells && !reject.stats.atmosphereResets,
            "failed momentum limit changed counters");
        for (int p = 0; p < 27; ++p)
            require(data[0][p].geometry == u[p].geometry && data[0][p].fluid == u[p].fluid,
                "failed momentum limit changed state");
    }

    // Well within the cone and the table, these same metrics need no
    // correction. The fallback must not change an already valid state.
    for (auto &s : u) s.fluid = valencia::fromPrimitive(s.geometry,
        {1.e-5, {}, valencia::cold(1.e-5).pressure + 1.e-7}, eos);
    data[0] = u;
    Limiter valid;
    valid.finish(data, scratch, 1, params, false, {1., false});
    require(!valid.stats.rescaledCells && !valid.stats.atmosphereResets, "modified valid in-table flow");
    for (int p = 0; p < 27; ++p)
        require(data[0][p].geometry == u[p].geometry && data[0][p].fluid == u[p].fluid,
            "changed valid in-table matter");
}

// The coarse samples [1,1,64] have a negative mass at the first quarter
// point. A fluid donor is needed, but the smooth K trace is continuous.
void independentFace() {
    using Element = std::array<valencia::State, 27>;
    using Face = Faces<3, valencia::Coupled, 3>;
    auto p = parameters();
    auto fixed = p;
    fixed.fixedMetric = true;
    enum class Fault { fluid, metric, lapse, volume };
    for (auto fault : {Fault::fluid, Fault::metric, Fault::lapse, Fault::volume}) {
        Element parent{}, child{};
        for (int j = 0; j < 27; ++j) {
            int const i = j / 9;
            auto g = fo::minkowski();
            g[fo::K] = i / 128.;
            // The quarter point has weights (3/8, 3/4, -1/8). Regular
            // endpoints can therefore give invalid derived frame factors.
            if (fault == Fault::metric && i == 2) g[fo::metric(0, 0)] = 17;
            if (fault == Fault::lapse && i != 2) g[fo::logAlpha] = -680;
            if (fault == Fault::volume && i != 2) g[fo::logPhi] = -216;
            double const d = i == 2 ? 64.e-6 : 1.e-6;
            parent[j] = {g, {0., 0., 0., d, .6 * d}};
            if (fault == Fault::volume) parent[j].fluid = {};
            g = fo::minkowski();
            g[fo::K] = i / 256.;
            child[j] = {g, {0., 0., 0., 2.e-6, 1.e-6}};
        }
        for (bool left : {false, true}) {
            auto solve = [&](auto const &params, Element &a, Element &b) {
                Face(params).apply(0, 0, .01, left ? .5 : 1., left ? 1. : .5,
                    left ? parent : child, left ? child : parent, &a, &b, nullptr, nullptr);
            };
            Element a{}, b{}, x{}, y{};
            solve(p, a, b);
            solve(fixed, x, y);
            double peak = 0;
            for (int j = 0; j < 27; ++j) {
                require(a[j].fluid == x[j].fluid && b[j].fluid == y[j].fluid, "HLL donor changed");
                for (auto const *v : {&a[j], &b[j]})
                    for (double u : v->geometry) {
                        require(std::isfinite(u), "invalid mixed-face update");
                        peak = std::max(peak, std::abs(u));
                    }
            }
            require(fault == Fault::fluid ? peak < 1.e-16 : peak > 1.e-6,
                "incorrect spacetime donor");
        }
    }
}

// In the first x slab, prolongation of the mass polynomial fails. The
// velocity case also invalidates the common fluid mean near logPhi=.8.
void independentSplit() {
    auto const lapse = [](auto const &x) {
        return .125 * x[0] * x[0] + .0625 * x[1] - .03125 * x[2];
    };
    for (bool rollback : {false, true}) {
        Grid<3, valencia::Coupled, 3> grid({4, 1, 2, 1., true, false}, parameters());
        grid.initialize([&](auto x) {
            auto g = fo::minkowski();
            g[fo::logAlpha] = lapse(x);
            if (rollback && x[0] == .125) g[fo::logPhi] = .8;
            double const d = x[0] > .125 ? 64.e-6 : 1.e-6;
            double const s = rollback ? (x[0] > .125 ? .7 : 0.) : .05;
            return valencia::State{g, {s * d, 0., 0., d, .6 * d}};
        }, coarse);
        auto const before = integrals(grid);
        require(grid.regrid(fine), "expected split");
        auto const after = integrals(grid);
        for (int j = 0; j < 5; ++j)
            require(std::abs(before[j] - after[j]) < 1.e-16, "split changed a fluid integral");
        require(!grid.floorMass() && !grid.floorEnergy(), "unexpected floor on split");
        int checks = 0, node = 0;
        grid.visit([&](auto x, auto const &u, double, int) {
            // At x=.25 the two Lobatto traces have different parent cells.
            int const ix = (node++ % 27) / 9;
            if (x[0] < .25 || (x[0] == .25 && ix == 2)) {
                ++checks;
                require(std::abs(u.fluid[valencia::mass] - 11.5e-6) < 1.e-18, "wrong family mean");
                if (rollback) {
                    require(std::abs(u.geometry[fo::logPhi] - .8 * 2 / 3) < 1.e-14, "partial rollback");
                    return;
                }
            }
            require(std::abs(u.geometry[fo::logAlpha] - lapse(x)) < 1.e-14, "lost lapse polynomial");
        });
        require(checks == 2 * 8 * 8 * 27, "missing split samples");
    }
}

// The L2 restriction of a density jump across the right half of the first
// parent gives a negative left trace. Keep a smooth lapse whenever the
// conservative fluid mean can be recovered in every projected metric.
void independentJoin() {
    auto const lapse = [](auto const &x) {
        return .0625 * x[0] * x[0] - .125 * x[1] + .03125 * x[2];
    };
    enum class Case { rescue, rollback, smooth, badMetric, atmosphere, fixed };
    for (auto const test : {Case::fixed, Case::smooth, Case::atmosphere, Case::badMetric, Case::rollback, Case::rescue}) {
        auto p = parameters();
        p.fixedMetric = test == Case::fixed;
        Grid<3, valencia::Coupled, 3> grid({4, 1, 2, 1., true, false}, p);
        grid.initialize([&](auto x) {
            if (test == Case::atmosphere) {
                auto u = cold(-.2 * x[0], floorRho);
                u.geometry[fo::logAlpha] = lapse(x);
                return u;
            }
            auto g = fo::minkowski();
            g[fo::logAlpha] = lapse(x);
            bool const high = x[0] > .125;
            if (test == Case::badMetric && high) {
                g[0] = 64;
                g[3] = 1. / 64;
            }
            if (test == Case::rollback) g[fo::logPhi] = .8 * std::max(0., 1. - 4 * x[0]);
            double const d = test == Case::smooth ? (2. + x[0]) * 1.e-6 : (high ? 64.e-6 : 1.e-6);
            double const s = test == Case::rollback ? (high ? .7 : 0.) : .05;
            return valencia::State{g, {s * d, 0., 0., d, .6 * d}};
        }, fine);
        if (test == Case::badMetric) {
            bool caught = false;
            try {
                grid.regrid(coarse);
            } catch (std::domain_error const &e) {
                caught = std::string_view(e.what()).find("positive definite") != std::string_view::npos;
            }
            require(caught, "masked invalid metric in initial projection");
            continue;
        }
        auto const before = integrals(grid);
        require(grid.regrid(coarse) && grid.cells() == 64, "expected sibling join");
        auto const after = integrals(grid);
        int node = 0, checks = 0;
        double first = 0;
        grid.visit([&](auto x, auto const &u, double, int) {
            if (node % 27 == 0) first = u.geometry[fo::logAlpha];
            int const ix = (node++ % 27) / 9;
            if (x[0] < .25 || (x[0] == .25 && ix == 2)) {
                ++checks;
                if (test == Case::rescue || test == Case::rollback) {
                    // 5/12 of the two-child Lobatto weight lies above .125.
                    require(std::abs(u.fluid[valencia::mass] - 27.25e-6) < 1.e-18, "wrong restricted mean");
                }
                if (test == Case::fixed || test == Case::rollback) {
                    require(u.geometry[fo::logAlpha] == first, "expected constant fallback");
                    if (test == Case::fixed) return;
                    // The mean momentum is admissible at logPhi=.4 but fails at .8.
                    require(std::abs(u.geometry[fo::logPhi] - .4) < 1.e-14, "partial rollback on join");
                    return;
                }
            }
            if (test == Case::smooth)
                require(std::abs(u.fluid[valencia::mass] - (2. + x[0]) * 1.e-6) < 1.e-18, "lost smooth fluid");
            require(std::abs(u.geometry[fo::logAlpha] - lapse(x)) < 1.e-14, "lost restricted lapse");
        });
        require(checks == 16 * 27, "missing join samples");
        for (int f = 0; f < 5; ++f) {
            double const delta = f == valencia::mass ? grid.floorMass() : f == valencia::tau ? grid.floorEnergy() : 0.;
            require(std::abs(after[f] - before[f] - delta) < (test == Case::atmosphere ? 1.e-22 : 1.e-16),
                "join changed a fluid integral");
        }
        if (test == Case::atmosphere) require(grid.floorMass() != 0, "missing atmosphere accounting");
        else require(!grid.floorMass() && !grid.floorEnergy(), "unexpected floor on join");
    }
}

void atmosphere() {
    Grid<2, valencia::Coupled, 3> grid({4, 1, 2, 1., true, false}, parameters());
    grid.initialize([](auto x) { return cold(-0.2 * x[0], floorRho); }, fine);
    auto const before = integrals(grid);
    for (int pass = 0; pass < 2; ++pass) {
        require(pass ? grid.regrid(fine) : grid.regrid(coarse), "atmosphere mesh change");
        auto const after = integrals(grid);
        require(std::abs(after[valencia::mass] - before[valencia::mass] - grid.floorMass()) < 1.e-22,
            "atmosphere baryon budget");
        require(std::abs(after[valencia::tau] - before[valencia::tau] - grid.floorEnergy()) < 1.e-24,
            "atmosphere energy budget");
        if (!pass) require(grid.floorMass() != 0 && grid.floorEnergy() != 0, "missing atmosphere correction");
    }
}

// The quadratic through (16, 1, 1) is negative at the last quarter,
// even though all three nodal metrics are positive and have determinant 1.
void metricNet() {
    using Element = std::array<valencia::State, 27>;
    auto smooth = [](double x) {
        auto u = cold(0, 1.e-5);
        u.geometry[fo::metric(0, 0)] = x;
        u.geometry[fo::metric(1, 1)] = 1 / x;
        return u;
    };
    auto unchanged = [](Element const &a, Element const &b) {
        for (int i = 0; i < 27; ++i)
            require(a[i].geometry == b[i].geometry && a[i].fluid == b[i].fluid, "spurious filter");
    };
    Element e;
    for (int i = 0; i < 27; ++i) e[i] = smooth(1 + .01 * i);
    auto const resolved = e;
    require(resolvedMetric(e) && !limitMetric(e), "smooth net flagged");
    unchanged(e, resolved);
    for (int stride : {1, 3, 9}) {
        for (int i = 0; i < 27; ++i) {
            e[i] = smooth(i / stride % 3 ? 1. : 16.);
            e[i].geometry[fo::theta] = i;
            e[i].geometry[fo::at(1, 1)] = .01 * i;
            e[i].geometry[fo::D(2, 0, 0)] = -.003 * i;
            fo::project(e[i].geometry);
        }
        auto const before = e;
        require(!resolvedMetric(e) && limitMetric(e), "missed an indefinite control");
        require(resolvedMetric(e), "unresolved filtered example");
        double sum = 0;
        for (int i = 0; i < 27; ++i) {
            auto const &g = e[i].geometry;
            auto const h = fo::Metric(g);
            require(std::abs(h.det - 1) < 2.e-14, "metric determinant");
            for (int f : {fo::at(0, 0), fo::D(0, 0, 0), fo::D(1, 0, 0), fo::D(2, 0, 0)})
                require(std::abs(h.trace(g, f)) < 2.e-14, "geometry trace");
            require(e[i].fluid == before[i].fluid && valencia::admissible(g, e[i].fluid, eos),
                "changed or invalid fluid after metric filtering");
            int const w = (i % 3 == 1 ? 4 : 1) * (i / 3 % 3 == 1 ? 4 : 1) * (i / 9 == 1 ? 4 : 1);
            sum += w * (g[fo::theta] - before[i].geometry[fo::theta]);
        }
        require(sum == 0, "lost geometry mean");
    }
    e[13].geometry[fo::metric(0, 0)] = -1;
    auto const invalid = e;
    try {
        limitMetric(e);
        throw std::runtime_error("accepted an invalid nodal metric");
    } catch (std::domain_error const &) {
        unchanged(e, invalid);
    }
}

// A single, short update of a spatially unresolved but nodally valid
// metric. The fixed-metric path must never modify the inputs.
void metricUpdate() {
    auto p = parameters();
    p.gravity.harmonic = false;
    auto make = [](auto const &x) {
        auto s = cold(0, 1.e-5);
        if (x[0] == 0) {
            s.geometry[fo::metric(0, 0)] = 16.;
            s.geometry[fo::metric(1, 1)] = 1. / 16;
        }
        return s;
    };
    for (bool fixed : {false, true}) {
        p.fixedMetric = fixed;
        Grid<3, valencia::Coupled, 3> grid({4, 1, 2, 4., true, false, true}, p);
        grid.initialize(make, [](auto x, auto const &, int) { return int(x[0] < 2); });
        auto const initial = integrals(grid);
        grid.stepLocal(1.e-6, 1);
        require(grid.updates() == grid.cells(), "incomplete geometry sweep");
        auto const after = integrals(grid);
        require(std::abs(after[valencia::mass] - initial[valencia::mass] - grid.floorMass()
            + grid.outwardMass()) < 1.e-15, "geometry filter baryon budget");
        int count = 0;
        grid.visit([&](auto const &x, auto const &u, double, int) {
            if (fixed) require(u.geometry == make(x).geometry, "changed fixed metric");
            if (x[0] == 0) {
                ++count;
                if (!fixed) require(u.geometry[0] < 8., "unresolved metric unchanged");
            }
        });
        require(count > 0, "missing outer nodes");
    }
}

// Congruence by a sheared frame changes the coordinate eigenvalues,
// but leaves the generalized rates of compression unchanged.
void metricFrame() {
    constexpr double c[3][3]{{2, 1, .5}, {0, 1, 1}, {0, 0, .5}};
    for (int k = 0; k < 3; ++k) {
        fo::State g{};
        g[fo::logAlpha] = std::log(.5);
        for (int i = 0; i < 3; ++i) {
            for (int j = i; j < 3; ++j) {
                for (int a = 0; a < 3; ++a) {
                    double const w = c[a][i] * c[a][j];
                    // Eigenvalues (6, -3, -3) plus an isotropic trace.
                    g[fo::metric(i, j)] += w;
                    g[fo::at(i, j)] += w * (a == k ? 8 : -1);
                }
            }
        }
        double const inverse = metricInverseStep(g, .01);
        require(std::abs(inverse * 5 - 6) < 2.e-12, "frame-dependent compression bound");
        require(metricInverseStep(g, 2.) == 2., "unnecessary metric restriction");
        g[fo::B(2, 0)] = 1;
        require(metricInverseStep(g, .01) == .01, "unexpected shift-gradient bound");
        g[fo::B(2, 0)] = 0;
        g[fo::beta + k] = .5;
        require(metricInverseStep(g, .01) == .01, "unexpected shift bound");
    }
}

// A homogeneous shear has no spatial CFL restriction in the continuum.
// At h=24 the DG wave step exceeds the forward Euler collapse time 1/2.
// Its last first-Picard slice already fails, freezing the whole predictor.
void metricTimestep() {
    using Local = Grid<3, valencia::Coupled, 3>;
    auto p = parameters();
    p.gravity.harmonic = false;
    auto initial = [](auto) {
        auto s = cold(0, 1.e-5);
        s.geometry[fo::at(0, 0)] = 1;
        s.geometry[fo::at(1, 1)] = s.geometry[fo::at(2, 2)] = -.5;
        return s;
    };
    auto wave = [&](double h) {
        double speed = 0;
        for (int d = 0; d < 3; ++d) speed += fo::maxSpeed(initial(0).geometry, d, p.gravity);
        return (.55 / 5) / ((1 / h) * speed);
    };
    Local grid({2, 0, 2, 48., true, false}, p);
    grid.initialize(initial, coarse);
    double const dt = grid.timestep(.55);
    require(wave(24) > .5, "need a wave step past metric collapse");
    try {
        grid.stepLocal(wave(24), 1);
        throw std::runtime_error("accepted an oversized metric step");
    } catch (std::domain_error const &e) {
        require(std::string_view(e.what()) == "FO-CCZ4 needs a positive definite spatial metric" &&
            grid.retries() > 0, "expected frozen-predictor metric failure");
    }
    grid.initialize(initial, coarse);
    require(std::abs(grid.timestep(1) - 5. / 12) < 2.e-15, "subcell margin lost");
    grid.stepLocal(dt, 1);
    require(std::abs(dt - .275) < 2.e-15, "metric strain bound");
    grid.visit([](auto, auto const &s, double, int) {
        require(std::abs(fo::Metric(s.geometry).det - 1) < 1.e-13, "metric projection");
        require(valencia::admissible(s.geometry, s.fluid, eos), "invalid gas after shear step");
    });
    for (bool fixed : {false, true}) {
        p.fixedMetric = fixed;
        double const h = fixed ? 24 : 1;
        Local control({2, 0, 2, 2 * h, true, false}, p);
        control.initialize(initial, coarse);
        require(control.timestep(.55) == wave(h), "changed a wave-limited or fixed-metric step");
    }
}

// Every final Picard slice is admissible here. Integrating the metric
// rate over those slices produces a negative xx component at the endpoint.
void metricEndpoint() {
    using Local = Grid<3, valencia::Coupled, 3>;
    auto p = parameters();
    p.gravity.harmonic = false;
    auto s = cold(0, 1.e-5);
    s.geometry[fo::theta] = 6.75;
    s.geometry[fo::at(0, 0)] = 2.5;
    s.geometry[fo::at(1, 1)] = s.geometry[fo::at(2, 2)] = -1.25;
    double const dt = .1;
    using Element = std::array<valencia::State, 27>;
    Element e;
    e.fill(s);
    fo::ElementSolver<3, 3, valencia::Coupled> original(p);
    auto const q = original.advance(e, .125, dt, false, nullptr);
    require(q.front() != q.back() && e[0].geometry[0] < 0, "need a failed time-dependent update");
    for (auto const *slice : q) (void)fo::Metric((*slice)[0].geometry);

    Element incoming;
    for (bool limited : {false, true}) {
        fo::ElementSolver<3, 3, valencia::Coupled> checked(p), reference(p);
        auto run = [&](double step) {
            e.fill(s);
            auto const trial = checked.advance(e, .125, step, limited, nullptr,
                metricTrial<true>(incoming, p, false));
            // The very next incoming face can overwrite the whole backup.
            incoming.fill({});
            for (auto const *slice : trial) require(slice != &incoming, "trace aliases incoming face");
            return trial;
        };
        auto const retry = run(dt);
        require(retry.front() == retry.back() && checked.statistics().predictorFallbacks == 1 &&
            checked.statistics().limitedCells == 1, "missing or double-counted volume retry");
        for (auto const &u : *retry.front())
            require(u.geometry == s.geometry && u.fluid == s.fluid, "retry used a partial trial state");

        double const small = .001;
        auto const normal = run(small);
        Element direct;
        direct.fill(s);
        auto const qr = reference.advance(direct, .125, small, limited, nullptr);
        require(qr.front() != qr.back() && checked.statistics().predictorFallbacks == 1,
            "changed a valid predictor");
        auto same = [](Element const &a, Element const &b) {
            for (int i = 0; i < 27; ++i)
                require(a[i].geometry == b[i].geometry && a[i].fluid == b[i].fluid,
                    "unnecessary volume or trace change");
        };
        same(e, direct);
        for (int t = 0; t < 3; ++t) same(*normal[t], *qr[t]);
    }
    Local grid({2, 0, 2, 16., true, false}, p);
    grid.initialize([&](auto) { return s; }, coarse);
    require(dt <= grid.timestep(.55), "step outside strain bound");
    grid.stepLocal(dt, 1);
    require(grid.retries() == grid.cells() && grid.limited() == grid.cells(), "endpoint retry accounting");
    auto expected = s.geometry;
    auto rate = fo::rhs(s.geometry, {}, p.gravity);
    valencia::addMatter(rate, valencia::Point(s.geometry, s.fluid, eos), p.gravity);
    for (std::size_t f = 0; f < rate.size(); ++f) expected[f] += dt * rate[f];
    fo::project(expected);
    grid.visit([&](auto, auto const &u, double, int) {
        for (std::size_t f = 0; f < rate.size(); ++f)
            require(std::abs(u.geometry[f] - expected[f]) < 1.e-13, "unexpected frozen RHS or face trace");
        require(valencia::admissible(u.geometry, u.fluid, eos), "invalid rescued state");
    });
}

template <int N>
void openBoundary() {
    auto p = parameters();
    p.fixedMetric = true;
    Grid<2, valencia::Coupled, N> grid({4, 1, 2, 1., true, false, true}, p);
    grid.initialize([](auto x) {
        auto const g = fo::minkowski();
        return valencia::State{g, valencia::fromPrimitive(g,
            {1.e-5 * (1 + x[0]), {0.1, 0., 0.}, 1.e-6}, eos)};
    }, [](auto x, auto const &, int) { return int(x[0] > 0.5); });
    double const start = integrals(grid)[valencia::mass];
    grid.step(0.002);
    double const end = integrals(grid)[valencia::mass];
    require(grid.outwardMass() > 1.e-10 && std::abs(end - start + grid.outwardMass()) < 1.e-18,
        "open-boundary predictor flux");
    require(!grid.floorMass() && !grid.floorEnergy(), "unexpected floor on smooth flow");
    if constexpr (N == 3)
        require(grid.updates() == grid.cells() && !grid.limited() && !grid.retries(), "expected ADER-DG");
}

} // namespace

int main() try {
    coldDeficit();
    coldMinimum();
    coldRedistribution();
    tableLimit(false);
    tableLimit(true);
    momentumLimit();
    independentFace();
    independentSplit();
    independentJoin();
    restriction<1>();
    restriction<3>();
    atmosphere();
    metricNet();
    metricUpdate();
    metricTimestep();
    metricFrame();
    metricEndpoint();
    openBoundary<1>();
    openBoundary<3>();
    std::puts("BSk24 cold restriction, atmosphere, ADER-DG and boundary budgets passed");
} catch (std::exception const &e) {
    std::fprintf(stderr, "BSk24 AMR failed: %s\n", e.what());
    return 1;
}
