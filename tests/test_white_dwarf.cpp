#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <stdexcept>
#include <string>

#include <gtest/gtest.h>
#include <hpx/hpx_init.hpp>

#include "physical_constants.hpp"
#include "amr_hydro.hpp"
#include "helmholtz_state.hpp"
#include "nuclear_hydro.hpp"
#include "options.hpp"
#include "white_dwarf.hpp"

namespace {
    using Mesh = amr::HydroImpl<amr::Hydro::RK, 3, HelmholtzState>;

    // Synthetic MESA zone tables. The outer mass intervals are
    // helium, with an abrupt transition and two different C/O cores.
    struct Fixture {
        std::string file;
        double mass, helium, carbon, temperature;
        bool linear;

        void write() const {
            std::ofstream out;
            out.exceptions(std::ios::badbit | std::ios::failbit);
            out.open(file);
            out << std::setprecision(17) << "1 2\nmodel_number star_mass\n7 " << mass
                << "\n\nzone radius_cm mass " << (linear ? "rho temperature" : "logRho logT")
                << " he4 c12 o16 omega\n";
            constexpr int n = 48;
            for (int row = 0; row < n; ++row) {
                int const i = linear ? n - 1 - row : row;
                double const u = double(i) / (n - 1);
                double const d = 4.e6 * std::pow(1.e-6, u * u);
                double const r = 8.8e8 * std::sqrt(1 - std::pow(d / 4.e6, .25));
                double const t = temperature * (1 - .85 * u * u);
                double const he = i >= 34;
                double const m = i <= 33 ? (1 - helium) * std::pow((i + 1.) / 34, 2) :
                    1 - helium * (47 - i) / 14;
                out << row + 1 << ' ' << r << ' ' << mass * m << ' '
                    << (linear ? d : std::log10(d)) << ' ' << (linear ? t : std::log10(t))
                    << ' ' << he << ' ' << (1 - he) * carbon << ' ' << (1 - he) * (1 - carbon)
                    << ' ' << .015 * (1 + u) << '\n';
            }
        }
        ~Fixture() {
            std::error_code ignored;
            std::filesystem::remove(file, ignored);
        }
    };

    int slot(int z, int a) {
        auto const& ids = nuclear::isotopes();
        auto const it = std::ranges::find_if(ids, [&](auto id) { return id.Z == z && id.A == a; });
        return getOptions().burn.slot.at(it - ids.begin());
    }

    void configure() {
        globalOptions = {};
        auto& h = globalOptions.hydro;
        h.eos = "helmholtz";
        h.densityUnit = 1.e6;
        h.velocityUnit = 1.e8;
        auto& b = globalOptions.burn;
        b.hydro = true;
        b.fuel = "He-4";
        b.timeUnit = 28.;
        nuclear::prepareHydro(globalOptions);
        std::string reversed;
        for (int i = h.species; i-- > 0;) {
            if (!reversed.empty())
                reversed += ',';
            reversed += h.composition[i][0].particle.symbol();
        }
        h.composition = chemistry::Composition::parse(reversed);
        nuclear::prepareHydro(globalOptions);
    }

    void verify(white_dwarf::Data const& data, std::array<Fixture const*, 2> stars) {
        auto const& model = data.model;
        auto const n = model.width;
        int const he = slot(2, 4), c = slot(6, 12), o = slot(8, 16);
        double const unit = data.densityUnit * std::pow(data.lengthUnit / n, 3) / PhysicalConstants::solarMass<double>();
        std::array<nuclear::Fractions, 2> budgets{};
        std::array<double, 2> peak{}, core{}, hottest{}, mantle{}, maxHe{};
        double floor = 0, kinetic = 0, pressure = 0;
        int cut = 0;
        for (int i = 0; i < n; ++i)
            for (int j = 0; j < n; ++j)
                for (int k = 0; k < n; ++k) {
                    double const d = model.density[(i * n + j) * n + k];
                    auto const cell = data.cell(i, j, k);
                    auto const& q = cell.material;
                    auto const& u = cell.conserved;
                    floor += u[3] - d;
                    if (!d)
                        continue;
                    int const s = model.component(i);
                    auto const& x = q.partial;
                    ASSERT_NEAR(std::accumulate(x.begin(), x.end(), 0.), u[3], 2.e-12 * u[3]);
                    ASSERT_GE(std::ranges::min(x), 0.);
                    for (int a : {he, c, o})
                        budgets[s][a] += unit * (x[a] - (a == he ? u[3] - d : 0));
                    auto const plasma = getOptions().hydro.composition.plasma(x, 0);
                    HelmholtzState<double, 3> const state{u};
                    auto const recovered = stellar_eos::fromEnergy(u[3], state.specificEnergy(), plasma);
                    ASSERT_NEAR(recovered.temperature, q.temperature, 1.e-5 * q.temperature);
                    ASSERT_NEAR(recovered.pressure, q.pressure, 1.e-8 * q.pressure);
                    double const x0 = (i + .5) / n - .5 - model.axis, y = (j + .5) / n - .5;
                    ASSERT_NEAR(u[0], -u[3] * model.omega * y, 1.e-12 * u[3]);
                    ASSERT_NEAR(u[1], u[3] * model.omega * x0, 1.e-12 * u[3]);
                    ASSERT_EQ(u[2], 0.);
                    kinetic += u[4] - q.internal;
                    pressure += recovered.pressure;
                    if (model.state(i, j, k).enthalpy < 0)
                        ++cut;
                    if (d > peak[s]) {
                        peak[s] = d;
                        hottest[s] = q.temperature;
                        core[s] = x[c] / u[3];
                    }
                    if (x[he] / u[3] > maxHe[s]) {
                        maxHe[s] = x[he] / u[3];
                        mantle[s] = q.temperature;
                    }
                }
        double const dv = 1. / (n * n * n);
        EXPECT_NEAR(floor * dv, data.atmosphereMass, 1.e-18);
        EXPECT_NEAR(kinetic * dv, model.kinetic, 1.e-10);
        EXPECT_NEAR(std::abs((2 * kinetic * dv + 3 * pressure * dv + model.virial) /
            model.virial), data.virialError, 1.e-8);
        EXPECT_GT(cut, 0);
        EXPECT_LE(model.defect, 1.e-5);
        EXPECT_NEAR(data.gravitationalConstant, PhysicalConstants::gravitationalConstant<double>() * data.densityUnit *
            std::pow(data.lengthUnit / data.velocityUnit, 2), 1.e-12);
        auto const& bg = data.background;
        EXPECT_DOUBLE_EQ(bg.material.partial[he], bg.conserved[3]);
        EXPECT_DOUBLE_EQ(bg.material.internal, bg.conserved[4]);
        EXPECT_NEAR(bg.conserved[3] * data.densityUnit, 1.e-5, 1.e-18);
        EXPECT_LT(data.virialError, .04);
        EXPECT_LT(data.pressureError, .04);
        std::printf("width=%d defect=%.9g pressure_L1=%.9g mapped_virial=%.9g atmosphere=%.9g\n",
            n, model.defect, data.pressureError, data.virialError, data.atmosphereMass);
        for (int s = 0; s < (stars[1] ? 2 : 1); ++s) {
            auto const& f = *stars[s];
            auto const& a = model.star[s];
            EXPECT_NEAR(a.mass * unit / dv, f.mass, 1.e-11);
            EXPECT_NEAR(a.eos.mesaDensityScale() * data.densityUnit, 1., 1.e-5);
            EXPECT_NEAR(a.eos.mesaEnthalpyScale() * std::pow(data.velocityUnit, 2), 1., 1.e-12);
            EXPECT_NEAR(budgets[s][he], f.mass * f.helium, 1.e-11);
            EXPECT_NEAR(budgets[s][c], f.mass * (1 - f.helium) * f.carbon, 1.e-11);
            EXPECT_NEAR(budgets[s][o], f.mass * (1 - f.helium) * (1 - f.carbon), 1.e-11);
            EXPECT_NEAR(core[s], f.carbon, 1.e-10);
            EXPECT_GT(maxHe[s], .9);
            std::printf("star=%d mass=%.10g he4=%.10g c12=%.10g o16=%.10g core_T=%.9g max_he=%.8g\n",
                s, a.mass * unit / dv, budgets[s][he], budgets[s][c], budgets[s][o], hottest[s], maxHe[s]);
            EXPECT_GT(hottest[s], .95 * f.temperature);
            EXPECT_LT(mantle[s], hottest[s]);
        }
    }

    void exercise() {
        configure();
        Fixture const primary{"white_dwarf_primary.data", .62, .02, .35, 1.2e7, false};
        Fixture const secondary{"white_dwarf_secondary.data", .58, .0001, .65, 2.e7, true};
        primary.write();
        secondary.write();
        scf::Parameters p;
        p.star[0].mesaProfile = primary.file;
        auto const single = white_dwarf::solve(16, p);
        verify(single, {&primary, nullptr});
        p.star[0].mesaRotation = true;
        auto const rotating = white_dwarf::solve(32, p);
        auto const& star = rotating.model.star[0];
        EXPECT_GT(star.referenceSpin, 0.);
        EXPECT_NEAR(star.spin / star.referenceSpin, 1., 4 * p.tolerance);
        EXPECT_EQ(rotating.model.omega, 0.);
        auto const moving = rotating.cell(19, 16, 16);
        EXPECT_GT(moving.conserved[1], 0.);
        EXPECT_GT(moving.conserved[4], moving.material.internal);
        p.star[0].mesaRotation = false;
        Mesh mesh(16, 0);
        mesh.reset({{0, {{0, 0, 0}, {16, 16, 16}}}});
        white_dwarf::initialize(mesh, single);
        ASSERT_EQ(mesh.speciesCount(), getOptions().hydro.species);
        auto const& fields = mesh.state(0);
        auto const partial = mesh.species(0);
        auto const stride = mesh.region(0).box.strides();
        for (int i = 0; i < 16; ++i)
            for (int j = 0; j < 16; ++j)
                for (int k = 0; k < 16; ++k) {
                    auto const index = i * stride[0] + j * stride[1] + k * stride[2];
                    auto const cell = single.cell(i, j, k);
                    for (int f = 0; f < 5; ++f)
                        ASSERT_EQ(fields[f][0][index], cell.conserved[f]);
                    for (int s = 0; s < mesh.speciesCount(); ++s)
                        ASSERT_EQ(partial[4096 * s + index], cell.material.partial[s]);
                }
        for (auto const& field : fields)
            for (std::size_t m = 1; m < field.size(); ++m)
                EXPECT_TRUE(std::ranges::all_of(field[m], [](double v) { return v == 0.; }));
        EXPECT_TRUE(std::ranges::all_of(mesh.speciesModes(0), [](double v) { return v == 0.; }));
        globalOptions.burn.timeUnit = 86.;
        EXPECT_THROW(white_dwarf::initialize(mesh, single), std::invalid_argument);
        p.binary = true;
        p.size = .34;
        p.star[1].mesaProfile = secondary.file;
        auto const binary = white_dwarf::solve(64, p, {.order = 4, .degree = 8});
        EXPECT_GT(binary.model.omega, 0.);
        verify(binary, {&primary, &secondary});
        std::swap(globalOptions.burn.slot[0], globalOptions.burn.slot[1]);
        EXPECT_THROW(white_dwarf::solve(64, p), std::invalid_argument);
        std::swap(globalOptions.burn.slot[0], globalOptions.burn.slot[1]);
        p.contact = .2;
        EXPECT_THROW(white_dwarf::solve(64, p), std::invalid_argument);
        p.contact = 0;
        for (auto const* text : {"mass radius_cm rho he4\n.5 9e8 1 1\n",
                 "mass radius_cm rho T he4 ne99\n.5 9e8 1 1e6 .9 .1\n",
                 "mass radius_cm rho T he4 ne99\n.5 9e8 1 1e6 1 .1\n.3 1e7 1e6 1e7 1 0\n",
                 "mass radius_cm rho logT T he4\n.5 9e8 1 6 1e6 1\n.3 1e7 1e6 7 1e7 1\n",
                 "mass radius_cm rho T he4 c12\n.5 9e8 1 1e6 1.01 -.01\n",
                 "mass radius_cm rho T he4\n.3 9e8 1 1e6 1\n.4 1e7 1e6 1e7 1\n"}) {
            std::ofstream(secondary.file) << text;
            EXPECT_THROW(white_dwarf::solve(64, p), std::invalid_argument);
        }
    }

    TEST(Scf, WhiteDwarf) {
        char name[] = "white_dwarf_tests";
        char mask[] = "--hpx:use-process-mask";
        char* argv[] = {name, mask, nullptr};
        hpx::init_params params;
        params.cfg = {"hpx.os_threads=1", "hpx.stacks.small_size=1048576"};
        EXPECT_EQ(hpx::init([](int, char**) {
            exercise();
            return hpx::finalize();
        }, 2, argv, params), 0);
    }
}    // namespace
