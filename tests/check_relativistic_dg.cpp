#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <map>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include "fo_ccz4_wave.hpp"
#include "grmhd_wave.hpp"
#include "relativistic_star_amr.hpp"

namespace {

using namespace amr::relativistic;
namespace dist = amr::distributed;
namespace fo = fo_ccz4;

void require(bool ok, char const *why) {
    if (!ok) throw std::runtime_error(why);
}

constexpr auto coarse = [](auto, auto const &, int) { return 0; };
constexpr auto half = [](auto x, auto const &, int) { return int(x[0] > 0.5); };

valencia::State entropy(auto x, double t = 0) {
    double const rho = 1 + 0.05 * std::sin(6.283185307179586 * (x[0] + x[1] - 0.5 * t));
    auto const g = fo::minkowski();
    return {g, valencia::fromPrimitive(g, {rho, {0.375, 0.125, 0}, 0.1}, 5. / 3)};
}

template <class Model, int N>
void uniform(auto const &initial) {
    constexpr bool vacuum = std::is_same_v<Model, Vacuum>;
    using System = std::conditional_t<vacuum, fo::Vacuum, Model>;
    using G = Grid<2, Model, N>;
    typename G::Parameters params;
    params.limiter = false;
    G grid({4, 0, 2, 1, false, false}, params);
    typename System::Parameters options;
    if constexpr (!vacuum) options = params;
    fo::Dg<2, N, System> ref(4, options);
    grid.initialize(initial, coarse);
    ref.initialize([&](auto x) {
        if constexpr (vacuum) return initial(x).geometry;
        else return initial(x);
    });
    for (int i = 0; i < 2; ++i) {
        grid.step(0.001);
        ref.step(0.001);
    }
    // Distinct traces occupy identical Lobatto coordinates.
    std::multimap<typename G::Position, typename System::State> expected;
    ref.forEachNode([&](auto x, auto const &u, double) { expected.emplace(x, u); });
    double error = 0;
    grid.visit([&](auto x, auto const &u, double, int) {
        auto const [first, last] = expected.equal_range(x);
        auto const match = std::find_if(first, last, [&](auto const &entry) {
            for (std::size_t f = 0; f < u.size(); ++f)
                if (!(std::abs(u[f] - entry.second[f]) < 2.e-12)) return false;
            return true;
        });
        require(match != last, "uniform ADER-DG nodal parity");
        for (std::size_t f = 0; f < u.size(); ++f)
            error = std::max(error, std::abs(u[f] - match->second[f]));
        expected.erase(match);
    });
    require(expected.empty(), "missing uniform ADER-DG traces");
    std::printf("uniform order=%d fields=%zu max_error=%.9g\n", N, Model::State::size(), error);
}

template <class Model, int N>
auto integral(Grid<2, Model, N> const &grid) {
    typename Model::Flux total{};
    grid.visit([&](auto, auto const &u, double w, int) {
        for (std::size_t f = 0; f < total.size(); ++f) total[f] += w * u.fluid[f];
    });
    return total;
}

template <class Model, int N = 3>
double crossing(int n, int maxLevel, auto const &initial, bool move = false) {
    constexpr bool vacuum = std::is_same_v<Model, Vacuum>;
    constexpr bool magnetic = std::is_same_v<Model, grmhd::Coupled>;
    Grid<2, Model, N> mixed({n, maxLevel, 2, 1, false, false},
        {.fixedMetric = !vacuum, .limiter = false});
    mixed.initialize(initial, half);
    auto const start = integral(mixed);
    constexpr double end = 1. / 32;
    for (int i = 0; i < n; ++i) {
        if (move && i == n / 2)
            require(mixed.regrid([](auto x, auto const &, int) { return int(x[0] < 0.5); }),
                "swap refined side");
        if (move && i == 3 * n / 4) require(mixed.regrid(half), "restore refined side");
        mixed.step(end / n);
    }
    double err = 0, constraints = 0, drift = 0;
    int levels = 0;
    mixed.inspect([&](auto x, auto const &u, double w, int level, auto const &du, double div) {
        levels |= 1 << level;
        double diff;
        if constexpr (vacuum) {
            diff = u.geometry[fo::logAlpha] - fo::gaugeWave(x, end, 0.01)[fo::logAlpha];
            auto const c = fo::constraints(u.geometry, du);
            constraints += w * (c.hamiltonian * c.hamiltonian + std::pow(u.geometry[fo::theta], 2));
        } else if constexpr (magnetic) {
            diff = u.fluid[grmhd::magnetic + 1] - grmhd::alfvenWave(x[0], end, 5. / 3).magnetic[1];
            constraints += w * div * div;
        } else diff = u.fluid[valencia::mass] - entropy(x, end).fluid[valencia::mass];
        err += w * diff * diff;
    });
    auto const final = integral(mixed);
    for (std::size_t f = 0; f < final.size(); ++f)
        drift = std::max(drift, std::abs(final[f] - start[f]));
    std::printf("DG%d fields=%zu levels=%d changes=%zu width=%d L2=%.9g drift=%.9g constraint=%.9g\n",
        N, Model::State::size(), maxLevel, mixed.changes(), n, std::sqrt(err), drift, std::sqrt(constraints));
    require(levels == (maxLevel ? 3 : 1) && drift < 2.e-12, "mixed DG conservation");
    require(std::sqrt(constraints) < (magnetic ? 1.e-10 : 0.1), "mixed DG constraints");
    return std::sqrt(err);
}

template <class Model>
void convergence(auto const &initial) {
    uniform<Model, 3>(initial);
    double const a = crossing<Model>(4, 1, initial), b = crossing<Model>(8, 1, initial);
    double const c = crossing<Model>(16, 1, initial);
    std::printf("DG3 mixed orders %.5g %.5g\n", std::log2(a / b), std::log2(b / c));
    require(b < a && 3 * c < b, "mixed DG wave convergence");
    if constexpr (std::is_same_v<Model, valencia::Coupled>) {
        double const d = crossing<Model>(32, 1, initial);
        double const e = crossing<Model>(16, 0, initial), f = crossing<Model>(32, 0, initial);
        std::printf("DG3 entropy mixed order=%.6g uniform order=%.6g\n", std::log2(c / d), std::log2(e / f));
        require(4 * d < c && 4 * f < e, "DG3 entropy wave refinement");
        double const g = crossing<Model>(8, 1, initial, true);
        double const h = crossing<Model>(16, 1, initial, true);
        require(3 * h < g, "entropy wave convergence through two regrids");
    }
    if constexpr (std::is_same_v<Model, Vacuum>) {
        double const cubic = crossing<Model, 4>(8, 1, initial);
        require(4 * cubic < b, "mixed wave accuracy with cubic elements");
    }
}

void surfaceTransfer() {
    using Model = valencia::Coupled;
    Grid<2, Model, 3> grid({4, 1, 2, 1., false, false}, {.fixedMetric = true});
    // A sharp drop at the left endpoint makes the unconstrained
    // quadratic negative inside the right child.
    grid.initialize([](auto x) {
        auto const g = fo::minkowski();
        double const rho = x[0] == 0 ? 1. : 1.e-5;
        return valencia::State{g, valencia::fromPrimitive(g, {rho, {}, 0.1 * rho}, 5. / 3)};
    }, coarse);
    auto const initial = integral(grid);
    require(grid.regrid([](auto x, auto const &, int) { return int(x[0] < 0.5); }), "surface refinement");
    grid.visit([](auto x, auto const &u, double, int) {
        if (x[0] < 0.25)
            require(std::abs(u.fluid[valencia::mass] - (1 + 5.e-5) / 6) < 1.e-13,
                "inadmissible prolongation needs family limiter");
    });
    require(grid.regrid(coarse), "surface coarsening");
    auto const final = integral(grid);
    for (std::size_t f = 0; f < initial.size(); ++f)
        require(std::abs(initial[f] - final[f]) < 2.e-13, "surface transfer conservation");
}

void boundaryFlags() {
    // A linear density ramp only jumps across the periodic x seam. The first
    // step detects the two columns of troubled cells for the next predictor.
    auto const initial = [](auto x) {
        auto const g = fo::minkowski();
        return valencia::State{g, valencia::fromPrimitive(g, {0.5 + 0.5 * x[0], {}, 0.1}, 5. / 3)};
    };
    auto const fine = [](auto, auto const &, int) { return 1; };
    auto const middle = [](auto x, auto const &, int) { return int(x[0] > 0.25 && x[0] < 0.75); };
    auto const check = [&](auto start, auto target, bool change, std::size_t inherited, std::size_t next) {
        Grid<2, valencia::Coupled, 3> grid({8, 1, 2, 1., false, false}, {.fixedMetric = true});
        grid.initialize(initial, start);
        constexpr double dt = 1.e-5;
        grid.step(dt);
        require(!grid.limited(), "unexpected initial volume flags");
        require(grid.regrid(target) == change, "unexpected boundary test layout");
        grid.step(dt);
        require(grid.limited() == inherited, "lost or duplicated interface flags on regrid");
        std::vector<double> seam;
        grid.visit([&](auto x, auto const &u, double, int) {
            if (x[0] == 0. || x[0] == 1.) seam.push_back(u.fluid[valencia::mass]);
        });
        grid.step(dt);
        require(grid.limited() == inherited + next, "inherited interface flags must expire after one step");
        return seam;
    };
    auto const expected = check(coarse, coarse, false, 16, 16);
    require(expected.size() == 48 && expected == check(coarse, middle, true, 16, 16),
        "refining distant blocks changed the interface densities");
    check(coarse, fine, true, 64, 32);   // All four children inherit each flag.
    check(fine, coarse, true, 16, 16);   // Either normal child can carry the flag.
}

void polynomial() {
    Grid<2, valencia::Coupled, 3> grid({4, 1, 2, 1, false, false}, {.fixedMetric = true});
    auto const exact = [](auto x) {
        auto const g = fo::minkowski();
        double const rho = 1 + x[0] * x[0] * x[1] * x[1];
        return valencia::State{g, valencia::fromPrimitive(g, {rho, {}, 0.1}, 5. / 3)};
    };
    grid.initialize(exact, coarse);
    for (bool refine : {true, false}) {
        require(grid.regrid([&](auto x, auto const &, int) { return int(refine && x[1] > 0.5); }),
            "polynomial layout change");
        grid.visit([&](auto x, auto const &u, double, int) {
            require(std::abs(u.fluid[valencia::mass] - exact(x).fluid[valencia::mass]) < 2.e-13,
                "highest-mode L2 round trip");
        });
    }
}

template <class Model>
void owners(auto const &initial) {
    using G = Grid<2, Model, 3>;
    G local({4, 2, 2, 1, false, false}), trial({4, 2});
    local.initialize(initial, half);
    trial.initialize(initial, half);
    auto const mass = integral(local)[valencia::mass];
    bool ok = dist::sites() == 1 || trial.remoteMixed();
    auto compare = [&] {
        std::multimap<typename G::Position, typename G::State> expected;
        local.visit([&](auto x, auto const &u, double, int) { expected.emplace(x, u); });
        std::size_t nodes = 0;
        trial.visit([&](auto x, auto const &u, double, int) {
            auto const [a, b] = expected.equal_range(x);
            auto match = std::find_if(a, b, [&](auto const &entry) {
                return entry.second.geometry == u.geometry && entry.second.fluid == u.fluid;
            });
            ok &= match != b;
            if (match != b) expected.erase(match);
            fo::Metric const g(u.geometry);
            ok &= std::abs(g.det - 1) < 2.e-13 && std::abs(g.trace(u.geometry, fo::at(0, 0))) < 2.e-13;
            ++nodes;
        });
        ok &= trial.cells() == local.cells() && nodes + expected.size() == 9 * local.cells();
    };
    for (int k = 0; k < 4; ++k) {
        local.step(0.0002);
        trial.step(0.0002);
        compare();
        auto tag = [k](auto x, auto const &, int) {
            if (k == 0) return x[0] > 0.5 && x[1] < 0.5 ? 2 : 1;
            return k == 1 && x[0] < 0.5 ? 1 : 0;
        };
        auto const before = integral(local);
        bool const changed = local.regrid(tag);
        ok &= changed == trial.regrid(tag);
        auto const after = integral(local);
        for (std::size_t f = 0; f < after.size(); ++f) ok &= std::abs(before[f] - after[f]) < 2.e-12;
        compare();
    }
    ok &= trial.changes() >= 3 && trial.cells() == 16;
    double const drift = integral(local)[valencia::mass] - mass;
    ok &= std::abs(drift) < 2.e-12;
    if (dist::sites() > 1) ok &= trial.bytes() && trial.packets();
    std::printf("DG3 rank=%zu fields=%zu changes=%zu drift=%.8g bytes=%zu packets=%zu exact=%d\n",
        dist::rank(), G::State::size(), trial.changes(), drift, trial.bytes(), trial.packets(), int(ok));
    require(!dist::maximum({double(!ok), 0, 0, 0})[0], "dynamic DG owner parity");
}

// A genuine nonlinear flux with variation along both tangents and
// faces normal to each axis. Compare each densitized component.
void oblique() {
    using Model = valencia::Coupled;
    Grid<3, Model, 2> grid({4, 1, 2, 1., false, false}, {.fixedMetric = true, .limiter = false});
    auto const tag = [](auto x, auto const &, int) {
        return int(x[0] > 0.5 && x[1] > 0.5 && x[2] > 0.5);
    };
    // Conservation alone misses swapped tangential coordinates. A
    // continuous trilinear density with constant pressure must stay
    // stationary across all three hanging faces of this octant.
    Grid<3, Model, 2> contact({4, 1, 2, 1., true, false}, {.fixedMetric = true, .limiter = false});
    auto const density = [](auto x) { return (1 + x[0]) * (2 + x[1]) * (3 + x[2]); };
    contact.initialize([&](auto x) {
        auto const g = fo::minkowski();
        return valencia::State{g, valencia::fromPrimitive(g, {density(x), {}, 0.1}, 5. / 3)};
    }, tag);
    contact.step(0.001);
    contact.visit([&](auto x, auto const &u, double, int) {
        require(std::abs(u.fluid[valencia::mass] - density(x)) < 2.e-13, "3D mortar orientation");
    });
    grid.initialize([](auto x) {
        auto const g = fo::minkowski();
        auto const a = std::sin(6.283185307179586 * (x[0] + x[1] - x[2]));
        auto const b = std::cos(6.283185307179586 * (x[0] - x[1] + x[2]));
        return valencia::State{g, valencia::fromPrimitive(g,
            {1 + 0.2 * a, {0.2 + 0.1 * b, 0.05 * a, -0.1}, 0.12 + 0.04 * b}, 5. / 3)};
    }, tag);
    auto const sum = [&] {
        Model::Flux m{};
        grid.visit([&](auto, auto const &u, double w, int) {
            for (std::size_t f = 0; f < m.size(); ++f) m[f] += w * u.fluid[f];
        });
        return m;
    };
    auto const start = sum();
    grid.step(0.001);
    auto const final = sum();
    double drift = 0;
    for (std::size_t i = 0; i < start.size(); ++i)
        drift = std::max(drift, std::abs(final[i] - start[i]));
    std::printf("DG2 nonlinear cells=%zu drift=%.9g\n", grid.cells(), drift);
    require(grid.cells() == 120 && drift < 2.e-13, "3D nonlinear mortar conservation");
}

// Both sides of the slab cut see different density polynomials.
// A missing, reversed or unprojected stationary trace spoils balance.
void balancedOwners() {
    using G = Grid<2, valencia::Coupled, 3>;
    G grid({4, 1});
    auto const field = [](auto x) { return entropy(x); };
    grid.initialize(field, half, field);
    bool ok = dist::sites() == 1 || grid.remoteMixed();
    grid.step(0.0002);
    grid.visit([&](auto x, auto const &u, double, int) {
        auto const expected = field(x);
        for (std::size_t f = 0; f < u.size(); ++f) ok &= std::abs(u[f] - expected[f]) < 1.e-14;
    });
    ok &= grid.regrid(coarse);
    ok &= grid.regrid(half);
    std::vector<valencia::State> before;
    grid.visit([&](auto, auto const &u, double, int) { before.push_back(u); });
    grid.step(0.0002);
    std::size_t i = 0;
    grid.visit([&](auto, auto const &u, double, int) {
        auto const &expected = before.at(i++);
        for (std::size_t f = 0; f < u.size(); ++f) ok &= std::abs(u[f] - expected[f]) < 1.e-14;
    });
    require(!dist::maximum({double(!ok), 0, 0, 0})[0], "balanced owner traces");
}

void rotating() {
    using Model = valencia::Coupled;
    using G = Grid<3, Model, 2>;
    Star<Model> const star(40., 0.01509);
    auto const eq = [&](auto x) { return star.sample(x, false); };
    auto const tag = [](auto x, auto const &, int) { return int(x[0] > 20.); };
    auto const measure = [](auto &grid) {
        std::array<double, 4> a{};
        grid.inspect([&](auto x, auto const &u, double w, int, auto const &du, double) {
            typename Model::Point const gas(u.geometry, u.fluid, tov::gamma);
            a[0] += w * u.fluid[valencia::mass];
            if (x[0] == 20 && x[1] == 20 && x[2] == 20) {
                a[1] += gas.primitive.rho / 8;
                a[2] += std::exp(u.geometry[fo::logAlpha]) / 8;
            }
            double const h = constraints(u.geometry, du, gas).hamiltonian;
            a[3] += w * h * h / 64000;
        });
        a[3] = std::sqrt(a[3]);
        return a;
    };
    G mixed({4, 1, 2, 40, true, false}, star.parameters());
    G fine({8, 0, 2, 40, true, false}, star.parameters());
    mixed.initialize(eq, tag, eq);
    fine.initialize(eq, coarse, eq);
    auto const start = measure(mixed);
    mixed.step(0.005);
    fine.step(0.005);
    auto const end = measure(mixed), reference = measure(fine);
    require(!mixed.limited() && !fine.limited(), "equilibrium gradient flagged as shock");
    require(mixed.cells() < fine.cells() && start[1] > 0 && end[3] < 0.1, "stellar coverage");
    for (int i = 1; i <= 2; ++i)
        require(std::abs(end[i] - start[i]) < 1.e-14 && std::abs(end[i] - reference[i]) < 1.e-14,
            "rotating star center and lapse");
    require(mixed.regrid(coarse) && mixed.regrid(tag), "stellar regrid");
    auto const moved = measure(mixed);
    mixed.step(0.005);
    auto const evolved = measure(mixed);
    double const drift = evolved[0] - start[0] - mixed.floorMass();
    std::printf("DG2 rotating cells=%zu mass=%.10g drift=%.9g center=%.10g lapse=%.10g H=%.9g fineH=%.9g\n",
        mixed.cells(), start[0], drift, end[1], end[2], end[3], reference[3]);
    require(std::abs(drift) < 1.e-11 && std::abs(evolved[1] - moved[1]) < 1.e-14,
        "remapped stellar equilibrium");
    mixed.initialize([&](auto x) { return star.sample(x, true, 0.001); }, tag, eq);
    auto const perturbed = measure(mixed);
    mixed.step(0.001);
    auto const response = measure(mixed);
    std::printf("DG2 rotating perturbed delta=%.9g limited=%zu/%zu retries=%zu\n",
        response[1] - perturbed[1], mixed.limited(), mixed.updates(), mixed.retries());
    require(std::abs(response[1] - perturbed[1]) > 1.e-16 && mixed.limited() < mixed.updates(),
        "pressure perturbation requires a DG response");
}

} // namespace

void checkRelativisticDg() {
    auto const hydro = [](auto x) { return entropy(x); };
    auto const magnetic = [](auto x) {
        auto const g = fo::minkowski();
        return grmhd::State{g, grmhd::fromPrimitive(g, grmhd::alfvenWave(x[0], 0, 5. / 3), 5. / 3)};
    };
    if (dist::sites() == 1) {
        boundaryFlags();
        polynomial();
        surfaceTransfer();
        convergence<Vacuum>([](auto x) { return Vacuum::State{fo::gaugeWave(x, 0, 0.01), {}}; });
        convergence<valencia::Coupled>(hydro);
        convergence<grmhd::Coupled>(magnetic);
        oblique();
        rotating();
    }
    balancedOwners();
    owners<valencia::Coupled>(hydro);
    owners<grmhd::Coupled>(magnetic);
}
