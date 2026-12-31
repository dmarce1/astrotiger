#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <exception>
#include <map>
#include <stdexcept>
#include <type_traits>
#include <vector>

#include <hpx/hpx_init.hpp>

#include "fo_ccz4_wave.hpp"
#include "grmhd_wave.hpp"
#include "relativistic_star_amr.hpp"

void checkRelativisticDg();

namespace {

using namespace amr::relativistic;
namespace dist = amr::distributed;
namespace po = hpx::program_options;

void require(bool ok, char const *why) {
    if (!ok) throw std::runtime_error(why);
}

constexpr auto half = [](auto x, auto const &, int) { return int(x[0] >= 0.5); };
constexpr auto coarse = [](auto, auto const &, int) { return 0; };

Vacuum::State gauge(auto x) {
    return {fo_ccz4::gaugeWave(x, 0, 0.01), {}};
}

valencia::State pulse(auto x, double t = 0) {
    double const r = std::remainder(x[0] - 0.46 - 0.6 * t, 1.);
    auto const g = fo_ccz4::minkowski();
    return {g, valencia::fromPrimitive(g, {1 + 0.1 * std::exp(-180 * r * r), {0.6, 0, 0}, 0.1}, 5. / 3)};
}

grmhd::State alfven(auto x) {
    auto const g = fo_ccz4::minkowski();
    return {g, grmhd::fromPrimitive(g, grmhd::alfvenWave(x[0], 0, 5. / 3), 5. / 3)};
}

template <class Model>
void parity(auto const &initial) {
    constexpr bool vacuum = std::is_same_v<Model, Vacuum>;
    Grid<2, Model> grid({8, 0, 2, 1, false, false});
    grid.initialize(initial, coarse);
    using System = std::conditional_t<vacuum, fo_ccz4::Vacuum, Model>;
    fo_ccz4::Dg<2, 1, System> ref(8);
    ref.initialize([&](auto x) {
        if constexpr (vacuum) return initial(x).geometry;
        else return initial(x);
    });
    double const dt = 0.001;
    ref.step(dt);
    grid.step(dt);
    std::vector<typename System::State> values;
    ref.forEachNode([&](auto, auto const &u, double) { values.push_back(u); });
    double error = 0;
    grid.visit([&](auto x, auto const &u, double, int) {
        auto const &v = values.at(8 * int(8 * x[0]) + int(8 * x[1]));
        for (std::size_t i = 0; i < u.size(); ++i) error = std::max(error, std::abs(u[i] - v[i]));
    });
    std::printf("uniform fields=%zu max_error=%.9g\n", Model::State::size(), error);
    require(error < 2.e-13, "uniform parity with Dg<2,1>");
}

template <class Model>
auto integral(Grid<2, Model> const &grid) {
    typename Model::Flux sum{};
    grid.visit([&](auto, auto const &u, double w, int) {
        for (std::size_t i = 0; i < sum.size(); ++i) sum[i] += w * u.fluid[i];
    });
    return sum;
}

template <class Model>
double crossing(int n, int level, auto const &initial) {
    constexpr bool magnetic = std::is_same_v<Model, grmhd::Coupled>;
    Grid<2, Model> grid({n, level, 2, 1., false, false}, {.fixedMetric = true});
    grid.initialize(initial, half);
    auto const start = integral(grid);
    double const end = 0.125;
    for (int i = 0; i < n; ++i) grid.step(end / n);
    auto const final = integral(grid);
    double error = 0, delta = 0, divMax = 0;
    for (std::size_t i = 0; i < final.size(); ++i)
        delta = std::max(delta, std::abs(final[i] - start[i]));
    grid.inspect([&](auto x, auto const &u, double w, int, auto const &, double div) {
        if constexpr (magnetic) {
            divMax = std::max(divMax, std::abs(div));
            error += w * std::abs(u.fluid[grmhd::magnetic + 1] -
                grmhd::alfvenWave(x[0], end, 5. / 3).magnetic[1]);
        } else error += w * std::abs(u.fluid[valencia::mass] - pulse(x, end).fluid[valencia::mass]);
    });
    std::printf("crossing magnetic=%d width=%d levels=%d error=%.10g drift=%.5g div=%.5g\n",
        int(magnetic), n, level, error, delta, divMax);
    require(delta < 1.e-12 && divMax < 1.e-12, "matter conservation and magnetic divergence");
    return error;
}

std::array<double, 4> wave(int n, int levels) {
    Grid<2, Vacuum> grid({n, levels, 2, 1, false, false});
    grid.initialize([](auto x) { return gauge(x); }, half);
    constexpr double end = 0.125;
    for (int i = 0; i < n; ++i) grid.step(end / n);
    std::array<double, 4> norms{};
    grid.inspect([&](auto x, auto const &u, double w, int, auto const &du, double) {
        namespace fo = fo_ccz4;
        auto const &g = u.geometry;
        auto const exact = fo::gaugeWave(x, end, 0.01);
        auto const c = fo::constraints(g, du);
        auto square = [w](double x) { return w * x * x; };
        norms[0] += square(g[fo::logAlpha] - exact[fo::logAlpha]);
        norms[1] += square(c.hamiltonian);
        for (double v : c.momentum) norms[2] += square(v);
        norms[3] += square(du[0][fo::logAlpha] - g[fo::A]);
    });
    for (double &v : norms) v = std::sqrt(v);
    std::printf("wave width=%d levels=%d lapse=%.8g H=%.8g M=%.8g reduction=%.8g\n",
        n, levels, norms[0], norms[1], norms[2], norms[3]);
    return norms;
}

void convergence() {
    auto const gas = [](auto x) { return pulse(x); };
    auto const mhd = [](auto x) { return alfven(x); };
    parity<Vacuum>([](auto x) { return gauge(x); });
    parity<valencia::Coupled>(gas);
    parity<grmhd::Coupled>(mhd);
    // The coarsest Hamiltonian residual is pre-asymptotic.
    auto const low = wave(8, 1);
    auto const a = wave(16, 1), b = wave(32, 1), c = wave(64, 1);
    require(a[0] < low[0] && c[1] < low[1], "coarse wave control");
    auto const base = wave(16, 0), fine = wave(32, 0);
    for (int i = 0; i < 4; ++i) require(c[i] < b[i] && b[i] < a[i], "wave convergence");
    require(fine[0] < a[0] && a[0] < base[0], "wave refinement bracket");
    double const advection = crossing<valencia::Coupled>(16, 1, gas);
    require(crossing<valencia::Coupled>(32, 1, gas) < advection, "contact convergence");
    double const magnetic = crossing<grmhd::Coupled>(16, 1, mhd);
    require(crossing<grmhd::Coupled>(32, 1, mhd) < magnetic, "Alfven convergence");
}

template <class Model>
void owners(auto const &initial) {
    using G = Grid<2, Model>;
    G local({8, 2, 2, 1., false, false}), trial({8, 2});
    local.initialize(initial, half);
    trial.initialize(initial, half);
    double const mass = integral(local)[valencia::mass];
    bool ok = dist::sites() == 1 || trial.remoteMixed() > 0;
    auto const compare = [&] {
        std::map<typename G::Position, typename G::State> expected;
        local.visit([&](auto x, auto const &u, double, int) { expected.emplace(x, u); });
        trial.visit([&](auto x, auto const &u, double, int) {
            auto const i = expected.find(x);
            ok &= i != expected.end();
            if (i != expected.end())
                ok &= i->second.geometry == u.geometry && i->second.fluid == u.fluid;
            fo_ccz4::Metric const h(u.geometry);
            ok &= std::abs(h.det - 1) < 1.e-13 && std::abs(h.trace(u.geometry, fo_ccz4::at(0, 0))) < 1.e-13;
        });
        ok &= trial.cells() == expected.size();
    };
    for (int k = 0; k < 4; ++k) {
        local.step(0.0005);
        trial.step(0.0005);
        compare();
        auto const tag = [k](auto x, auto const &, int) {
            if (k == 0) return x[0] >= 0.5 && x[1] < 0.5 ? 2 : 1;
            return k == 1 && x[0] < 0.5 ? 1 : 0;
        };
        auto const before = integral(local);
        bool const changed = local.regrid(tag);
        ok &= changed == trial.regrid(tag);
        auto const after = integral(local);
        for (std::size_t f = 0; f < after.size(); ++f) ok &= std::abs(before[f] - after[f]) < 2.e-12;
        compare();
    }
    ok &= trial.changes() >= 3 && trial.cells() == 64;
    ok &= std::abs(integral(local)[valencia::mass] - mass) < 2.e-12;
    if (dist::sites() > 1) ok &= trial.bytes() && trial.packets();
    std::printf("rank=%zu fields=%zu changes=%zu bytes=%zu packets=%zu exact=%d\n", dist::rank(),
        G::State::size(), trial.changes(), trial.bytes(), trial.packets(), int(ok));
    require(!dist::maximum({double(!ok), 0., 0., 0.})[0], "dynamic owner parity");
}

template <class Model>
std::array<double, 4> starCase(Mesh mesh, Star<Model> const &star, double perturb) {
    Grid<3, Model> grid(mesh, star.parameters());
    auto const tag = [](auto x, auto const &, int) {
        return int(std::all_of(x.begin(), x.end(), [](double z) { return std::abs(z - 20) < 10; }));
    };
    grid.initialize([&](auto x) { return star.sample(x, true, perturb); }, tag,
        [&](auto x) { return star.sample(x, false); });
    auto const measure = [&] {
        std::array<double, 4> result{};
        grid.inspect([&](auto x, auto const &u, double w, int level, auto const &du, double div) {
            typename Model::Point const gas(u.geometry, u.fluid, tov::gamma);
            result[0] += w * u.fluid[valencia::mass];
            double const h = 40. / (mesh.width << level);
            if (std::all_of(x.begin(), x.end(), [&](double z) { return std::abs(z - 20) < 0.75 * h; }))
                result[1] += gas.primitive.rho / 8;
            double const ham = constraints(u.geometry, du, gas).hamiltonian;
            result[2] += w * ham * ham / 64000;
            result[3] += w * div * div / (64000 * gas.volume * gas.volume);
        });
        result[2] = std::sqrt(result[2]);
        result[3] = std::sqrt(result[3]);
        return result;
    };
    auto const start = measure();
    for (int i = 0; i < 3; ++i) grid.step(0.01);
    auto const final = measure();
    std::printf("star cells=%zu perturb=%.3g mass=%.13g drift=%.6g center=%.10g delta=%.7g H=%.9g div=%.9g\n",
        grid.cells(), perturb, final[0], final[0] - start[0], final[1], final[1] - start[1], final[2], final[3]);
    require(start[1] > 0 && final[2] < 0.1 && std::abs(final[0] - start[0] - grid.floorMass()) < 1.e-11,
        "stellar mass and constraints");
    if constexpr (std::is_same_v<Model, valencia::Coupled>) {
        if (perturb == 0) require(std::abs(final[1] - start[1]) < 1.e-15, "rotating equilibrium");
        else require(std::abs(final[1] - start[1]) > 1.e-15, "pressure perturbation evolves");
    } else require(final[3] > 0 && final[3] < 1.e-4, "stellar magnetic divergence");
    if (mesh.levels && perturb == 0) {
        // Force both directions, including cells intersecting the stellar surface.
        require(grid.regrid(coarse), "stellar derefinement");
        auto const restricted = measure();
        grid.step(0.005);
        auto const evolved = measure();
        if constexpr (std::is_same_v<Model, valencia::Coupled>)
            require(std::abs(restricted[1] - evolved[1]) < 1.e-15, "remapped stellar equilibrium");
        require(grid.regrid(tag), "stellar refinement");
        auto const restored = measure();
        std::printf("star transfers mass_delta=%.7g H=%.8g div=%.8g\n",
            restored[0] - final[0], restored[2], restored[3]);
        require(std::abs(restored[0] - final[0] - grid.floorMass()) < 1.e-10 &&
            restored[3] < 1.e-4, "stellar conservative remap");
    }
    return final;
}

void stars() {
    Mesh const amr{8, 1, 2, 40., true, false}, uniform{16, 0, 2, 40., true, false};
    Star<valencia::Coupled> const rotating(40., 0.01509);
    auto const a = starCase(amr, rotating, 0), b = starCase(uniform, rotating, 0);
    require(std::abs(a[1] - b[1]) < 1.e-14 && std::abs(a[0] - b[0]) < 1.e-5, "matched star reference");
    starCase(amr, rotating, 1.e-3);
    Star<grmhd::Coupled> const magnetized(40.);
    auto const m = starCase(amr, magnetized, 0), f = starCase(uniform, magnetized, 0);
    require(std::abs(m[1] - f[1]) < 1.e-12 && std::abs(m[3] - f[3]) < 1.e-7, "matched magnetic star");
}

void rejection() {
    Grid<2, Vacuum> trial({4, 1});
    bool caught = false;
    try {
        trial.initialize([](auto x) {
            auto u = gauge(x);
            if (x[0] < 0.5) u.geometry[0] = -1;
            return u;
        }, half);
    } catch (std::exception const &) { caught = true; }
    require(!dist::maximum({double(!caught), 0, 0, 0})[0], "collective bad metric");
    trial.initialize([](auto x) { return gauge(x); }, half);
    caught = false;
    try {
        trial.step(dist::sites() == 1 ? 0. : (dist::rank() ? 0.001 : 0.002));
    } catch (std::invalid_argument const &) { caught = true; }
    require(caught && !trial.bytes(), "reject inconsistent time step before exchange");
    trial.step(0.001);
    bool badFluid = false;
    try {
        Grid<2, valencia::Coupled> gas({4, 1});
        gas.initialize([](auto x) {
            auto u = pulse(x);
            if (x[0] > 0.5) u.fluid[valencia::mass] = -1;
            return u;
        }, half);
    } catch (std::exception const &) { badFluid = true; }
    require(!dist::maximum({double(!badFluid), 0, 0, 0})[0], "collective bad fluid");
}

int run(po::variables_map &vm) {
    int status = 0;
    try {
        require(int(dist::sites()) == vm["sites"].as<int>(), "wrong locality count");
        if (vm.count("dg")) {
            checkRelativisticDg();
        } else {
            if (dist::sites() == 1) {
                convergence();
                stars();
            }
            rejection();
            owners<valencia::Coupled>([](auto x) { return pulse(x); });
            owners<grmhd::Coupled>([](auto x) { return alfven(x); });
        }
    } catch (std::exception const &e) {
        std::fprintf(stderr, "Relativistic AMR test failed: %s\n", e.what());
        status = 1;
    }
    auto const result = dist::maximum({double(status), 0, 0, 0});
    if (!dist::rank()) hpx::finalize();
    return int(result[0]);
}

} // namespace

int main(int argc, char **argv) {
    po::options_description options("Relativistic AMR checks");
    options.add_options()("dg", "Run ADER-DG checks")("sites", po::value<int>()->default_value(1), "Required locality count");
    hpx::init_params params;
    params.cfg = {"hpx.run_hpx_main!=1", "hpx.stacks.small_size=1048576"};
    params.desc_cmdline = options;
    return hpx::init(run, argc, argv, params);
}
