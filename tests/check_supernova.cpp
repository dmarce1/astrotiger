// Production reacting source, AMR location, isotope permutation and EOS
// with controlled cell means. No driver, Poisson solve or merger required.
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <span>
#include <stdexcept>
#include <string>
#include <valarray>
#include <vector>

#include <helmholtz/eos.hpp>

#include "amr_exchange.hpp"
#include "helmholtz_state.hpp"
#include "nuclear_hydro.hpp"
#include "supernova_hydro.hpp"

namespace {

using namespace supernova;

void require(bool condition) {
    if (!condition) throw std::runtime_error("Supernova tracer regression");
}

void rejects(auto const &call) {
    try {
        call();
    } catch (std::exception const &) {
        return;
    }
    throw std::runtime_error("Invalid tracer input accepted");
}

struct Mesh {
    static constexpr int dimensions = 3;
    static constexpr bool isHelmholtz = true;
    using Plan = amr::ExchangePlanD<3>;
    using Fields = HelmholtzState<std::array<std::valarray<double>, 1>, 3>;
    Plan::Layout layout;
    Plan exchange;
    Fields gas;
    std::vector<double> partial;

    bool partitioned() const { return false; }
    auto const &omega() const { return getOptions().grid.omega; }
    auto const &scale() const { return getOptions().grid.scale; }
    int speciesCount() const { return nuclear::count; }
    int baseWidth() const { return 2; }
    int maxLevel() const { return 1; }
    std::size_t size() const { return layout.size(); }
    std::size_t cells() const { return gas[3][0].size(); }
    auto const &region(std::size_t p) const { return layout.at(p); }
    auto const &state(std::size_t) const { return gas; }
    std::span<double const> species(std::size_t) const { return partial; }
    amr::Cell locateCell(int level, amr::PointD<3> x) const {
        return exchange.locate(layout, level, x);
    }
    double potential(std::size_t, std::size_t i) const {
        return -0.25 - double(i) / 128;
    }
    void fill(int level, double energy, nuclear::Fractions const &native) {
        layout = {{level, amr::Region<3>(2 << level)}};
        exchange = Plan(layout, baseWidth());
        auto const n = std::size_t(region(0).box.volume());
        partial.resize(n * native.size());
        for (std::size_t j = 0; j < native.size(); ++j)
            for (std::size_t i = 0; i < n; ++i)
                partial[getOptions().burn.slot[j] * n + i] = native[j];
        std::array<double, 5> const values{0.25, 0., 0., 0.5, energy + 0.0625};
        for (int f = 0; f < 5; ++f) gas[f][0].resize(n, values[f]);
    }
};

void reactive(std::filesystem::path const &path, bool restart) {
    auto const &o = getOptions();
    auto const u = hydroUnits();
    auto const mix = o.hydro.composition.plasma(o.burn.initial, 0);
    auto const result = helmholtz::Eos{}.evaluate({1.e9, 1.e7, mix.abar, mix.zbar});
    double e = 0.5 * result.total.energy.value / (u.velocity * u.velocity);
    nuclear::Fractions partial;
    for (std::size_t i = 0; i < partial.size(); ++i)
        partial[i] = 0.5 * o.burn.initial[o.burn.slot[i]];
    Mesh mesh;
    mesh.fill(0, e, partial);
    auto const advance = [&](Tracers &tracers, int step) {
        auto const heat = nuclear::burnNode(0.5, e, 0.01, partial);
        require(heat > 0);
        e += heat;
        mesh.fill(step % 2, e, partial);
        captureHydro(tracers, mesh, mesh, step * 0.01);
        require(tracers.size() == 8 && std::abs(tracers.position(0)[0] + 50 - step) < 1.e-12);
    };
    {
        Tracers tracers(path, u);
        require(seedLeaves(tracers, mesh) == 0.);
        captureHydro(tracers, mesh, mesh, 0.);
        rejects([&] { captureHydro(tracers, mesh, mesh, 0.); });
        advance(tracers, 1);
        if (!restart) advance(tracers, 2);
    }
    if (restart) {
        rejects([&] { Tracers bad(path, u); });
        rejects([&] { Tracers bad(path, u, 0.); });
        rejects([&] { Tracers bad(path, {1., u.velocity, u.seconds}, 0.01 * u.seconds); });
        Tracers resumed(path, u, 0.01 * u.seconds);
        advance(resumed, 2);
    }
}

// The manufactured flow dx/dt = x has x(1) = exp(1). A constant
// velocity check alone cannot distinguish Heun from forward Euler.
double advectionError(std::filesystem::path const &path, int n) {
    Tracers tracers(path, hydroUnits());
    nuclear::Fractions x{};
    x[0] = 1.;
    tracers.seed({1., 0., 0.}, 1., x);
    auto const v = [](Vector const &point) { return point; };
    auto const sample = [&](Vector const &point) { return Sample{v(point), 1., 1.e7, 1., -1.}; };
    for (int i = 0; i <= n; ++i) tracers.capture(double(i)/n, v, sample);
    return std::abs(tracers.position(0)[0] - std::exp(1.));
}

void configure() {
    auto &o = globalOptions;
    o.hydro.eos = "helmholtz";
    o.hydro.densityUnit = 2.e7;
    o.hydro.velocityUnit = 2.e8;
    o.burn.hydro = o.gravity.isolated = true;
    o.burn.timeUnit = 1.e-6;
    o.burn.fuel = "{{0.98,He-4},{0.02,C-12}}";
    nuclear::prepareHydro(o);
    std::string fields;
    for (int i = o.hydro.species; i-- > 0;) {
        if (!fields.empty()) fields += ',';
        fields += o.hydro.composition[i][0].particle.symbol();
    }
    o.hydro.composition = chemistry::Composition::parse(fields);
    nuclear::prepareHydro(o);
    require(o.burn.slot.front() == nuclear::count - 1);
}

// A second controlled case starts after burning. Set a spatially varying
// Ni fraction and mass in each octant, independently of burn.initial.
void expansion(std::filesystem::path const &path) {
    globalOptions.burn.timeUnit = 100.;
    auto const u = hydroUnits();
    auto const &o = getOptions();
    auto const nickel = nuclear::fuel(chemistry::Composition::parse("Ni-56"));
    auto const oxygen = nuclear::fuel(chemistry::Composition::parse("O-16"));
    helmholtz::Eos const eos;
    Mesh mesh;
    mesh.fill(0, 0., {});
    Tracers record(path, u);
    for (double t : {0.10, 0.15}) {
        for (int i = 0; i < 8; ++i) {
            double const rho = (i+1)*50.*std::pow(0.1/t, 3);
            double const f = (i+1)*0.1;
            double const d = rho/u.density;
            for (std::size_t k = 0; k < nickel.size(); ++k)
                mesh.partial[8*o.burn.slot[k]+i] = d*(f*nickel[k]+(1.-f)*oxygen[k]);
            auto const mix = o.hydro.composition.plasma(mesh.partial, i);
            auto const gas = eos.evaluate({2.e6/t, rho, mix.abar, mix.zbar});
            for (int axis = 0; axis < 3; ++axis)
                mesh.gas[axis][0][i] = d*((i & (4 >> axis)) ? 2.5 : -2.5);
            mesh.gas[3][0][i] = d;
            mesh.gas[4][0][i] = d*(gas.total.energy.value/(u.velocity*u.velocity) + 9.375);
        }
        if (!record.size()) require(seedLeaves(record, mesh) == 0.);
        captureHydro(record, mesh, mesh, t);
    }
}

}    // namespace

int main(int argc, char **argv) {
    require(argc == 2);
    configure();
    std::filesystem::path const path(argv[1]);
    reactive(path / "resumed.bin", true);
    reactive(path / "direct.bin", false);
    auto const coarse = advectionError(path / "coarse.bin", 16);
    auto const fine = advectionError(path / "fine.bin", 32);
    require(coarse > 3.8 * fine && fine > 0.);
#ifndef NDEBUG
    {
        Tracers bad(path / "diagnostic.bin", hydroUnits());
        nuclear::Fractions x{};
        x[0] = 1.;
        bad.seed({}, 1., x);
        rejects([&] {
            bad.capture(0., [](Vector const &) { return Vector{}; },
                [](Vector const &) { return Sample{{}, 1., -1., 1., -1.}; });
        });
    }
#endif
    auto const partial = path / "partial.bin";
    std::filesystem::copy_file(path / "direct.bin", partial);
    std::ofstream(partial, std::ios::app | std::ios::binary).put('x');
    rejects([&] { Tracers bad(partial, hydroUnits(), 2.e-8); });
    expansion(path / "expansion.bin");
    std::cout << "aprox13 burn, AMR leaf traversal and restart complete\n";
}
