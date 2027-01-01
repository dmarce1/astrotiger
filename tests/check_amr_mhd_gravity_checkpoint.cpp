// Run Save and Load in separate HPX invocations on the same CPU build.
// A test launcher owns a fresh directory per (case, writer locality count).
// Only the console reads HDF5. The next step rebuilds the owner partition.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <H5Cpp.h>
#include <hpx/hpx_init.hpp>

#include "amr_io.hpp"
#include "amr_mhd_gravity.hpp"
#include "amr_mhd_gravity_checkpoint.hpp"
#include "amr_partition.hpp"
#include "amr_potential.hpp"
#include "amr_ratio.hpp"
#include "amr_workers.hpp"
#include "dg/dg_tables.hpp"

namespace {

using Gravity = amr::MagneticGravity;
using Grid = Gravity::Mesh;
using Session = amr::magnetic_checkpoint::Session<Gravity>;
using Config = amr::GravityCheckpoint;
using Point = std::array<double, 3>;
namespace d = amr::distributed;
namespace fs = std::filesystem;

constexpr double dt = 2.e-4, tolerance = 3.e-12;
constexpr Config config{1.25, 0.4};    // Simulation units.
constexpr checkpoint::Step saved{5, 5 * dt};

void check(bool ok, char const *what) {
    if (!ok) throw std::runtime_error(what);
}

void initialize(Grid &grid, double b) {
    constexpr double k = 2 * std::numbers::pi;
    grid.initialize([=](Point const &x) {
        double const delta = 0.04 * std::cos(k * x[0]);
        return Grid::State::fromPrimitive(1 + delta, {0.02 * std::sin(k * x[0]), 0, 0},
            1 / Grid::State::adiabaticIndex() + delta, {0, b * (1 + delta), 0});
    }, [=](Point const &x) -> Point {
        return {-0.04 * b * std::sin(k * x[0]) / k, 0, 0};
    }, {0, b, 0});
}

Grid::Layout mixed() {
    Grid::Layout layout;
    amr::Region<3> const inner({1, 1, 1}, {3, 3, 3});
    for (auto const &box : amr::subtract(amr::Region<3>(4), inner))
        layout.push_back({0, box});
    layout.push_back({1, amr::refine(inner)});
    return layout;
}

bool identical(double a, double b) {
    return std::bit_cast<std::uint64_t>(a) == std::bit_cast<std::uint64_t>(b);
}

double coefficient(H5::H5File const &file, std::size_t f, std::size_t m, hsize_t offset) {
    auto const data = file.openDataSet(Grid::State::getFieldNames()[f]);
    auto const space = data.getSpace();
    hsize_t const count[] = {1, 1}, start[] = {m, offset};
    space.selectHyperslab(H5S_SELECT_SET, count, start);
    double raw;
    data.read(&raw, H5::PredType::NATIVE_DOUBLE, H5::DataSpace(H5S_SCALAR), space);
    return raw;
}

// Only on failure, separate the raw HDF5 coefficient from the restored
// value. The legacy CT reader reconstructs its projection from the curl.
void reportMismatch(Grid const &a, Grid const &b, std::string const &path,
    std::size_t p, std::size_t f, std::size_t m, std::size_t i) {
    double const x = a.state(p)[f][m][i], y = b.state(p)[f][m][i];
    auto const bits = [](double value) { return std::bit_cast<unsigned long long>(value); };
    std::fprintf(stderr, "patch=%zu level=%d f=%zu m=%zu i=%zu source=%a restored=%a "
        "bits=%016llx/%016llx abs=%.17g\n",
        p, int(a.region(p).level), f, m, i, x, y, bits(x), bits(y), std::abs(x - y));
    if (a.useCT()) {
        bool same = true;
        for (std::size_t q = 0; q < a.size(); ++q) {
            auto const &u = a.potential(q), &v = b.potential(q);
            if (u.size() != v.size()) {
                same = false;
                break;
            }
            for (std::size_t c = 0; c < u.size(); ++c)
                for (std::size_t j = 0; j < u[c].size(); ++j)
                    same &= identical(u[c][j], v[c][j]);
        }
        std::fprintf(stderr, "CT potential identical=%d\n", int(same));
    }
    if (path.empty()) return;
    H5::H5File file(path, H5F_ACC_RDONLY);
    hsize_t offset = i;
    for (std::size_t q = 0; q < p; ++q) offset += a.region(q).box.volume();
    double const raw = coefficient(file, f, m, offset);
    std::fprintf(stderr, "disk=%a bits=%016llx\n", raw, bits(raw));
}

// Comparing every mode includes GLM psi and all magnetic projections.
void compare(Grid const &a, Grid const &b, bool exact, std::string const &path = {}) {
    auto same = [exact](double x, double y) {
        return exact ? identical(x, y) : std::abs(x - y) < tolerance;
    };
    check(a.useCT() == b.useCT() && a.size() == b.size(), "restore layout");
    if (a.useCT())
        for (int j = 0; j < 3; ++j)
            check(same(a.background()[j], b.background()[j]), "background");
    for (std::size_t p = 0; p < a.size(); ++p) {
        check(a.region(p).level == b.region(p).level && a.region(p).box == b.region(p).box,
            "restore patch");
        auto const &u = a.state(p);
        auto const &v = b.state(p);
        for (std::size_t f = 0; f < u.size(); ++f)
            for (std::size_t m = 0; m < u[f].size(); ++m) {
                check(u[f][m].size() == v[f][m].size(), "mode extent");
                for (std::size_t i = 0; i < u[f][m].size(); ++i) {
                    if (!same(u[f][m][i], v[f][m][i])) {
                        reportMismatch(a, b, path, p, f, m, i);
                        throw std::runtime_error("mode value");
                    }
                }
            }
        if (!a.useCT()) continue;
        check(a.potential(p).size() == b.potential(p).size(), "potential extent");
        for (std::size_t i = 0; i < a.potential(p).size(); ++i)
            for (std::size_t j = 0; j < a.potential(p)[i].size(); ++j)
                check(same(a.potential(p)[i][j], b.potential(p)[i][j]), "CT potential");
    }
}

auto conserved(Grid const &grid, Gravity const &field) {
    auto totals = grid.totals();
    totals[4] += field.potentialEnergy();
    return totals;
}

void balance(Grid const &grid, Gravity const &field, std::array<double, 8> const &initial) {
    auto const now = conserved(grid, field);
    for (std::size_t i = 0; i < now.size(); ++i)
        check(std::abs(now[i] - initial[i]) < tolerance, "mass, momentum, energy or magnetic flux");
    if (grid.useCT())
        check(grid.maxMagneticDivergence() < tolerance && grid.maxNormalJump() < tolerance,
            "CT endpoint");
    for (std::size_t p = 0; p < grid.size(); ++p)
        for (int i = 0; i < grid.region(p).box.volume(); ++i) {
            Grid::State mean;
            for (std::size_t f = 0; f < mean.size(); ++f) mean[f] = grid.state(p)[f][0][i];
            check(mean.getDensity() > 0 && mean.getPressure() > 0, "thermal reserve");
        }
}

void compareFields(Grid const &grid, Gravity const &a, Gravity const &b) {
    check(a.residual() >= 0 && a.residual() <= 1.e-11 &&
        b.residual() >= 0 && b.residual() <= 1.e-11, "multigrid convergence");
    double const bound = tolerance + a.residual() + b.residual();
    double const shift = a.potential(0, 0) - b.potential(0, 0);
    check(std::abs(a.potentialEnergy() - b.potentialEnergy()) < bound, "binding energy");
    for (std::size_t p = 0; p < grid.size(); ++p)
        for (int i = 0; i < grid.region(p).box.volume(); ++i) {
            check(std::abs(a.potential(p, i) - b.potential(p, i) - shift) < bound,
                "potential modulo gauge");
            auto const x = a.acceleration(p, i), y = b.acceleration(p, i);
            for (int j = 0; j < 3; ++j)
                check(std::abs(x[j] - y[j]) < bound, "acceleration");
        }
}

double advance(Session &live, double target, auto const &remap) {
    auto const &grid = live.mesh();
    bool const subcycle = getOptions().amr.subcycle;
    Grid::CTChecks checks;
    bool const audit = subcycle && grid.useCT() && grid.coarseFineFaces();
    auto const checkBusy = [&] {
        bool refused = false;
        try {
            live.save([](auto const &...) {});
        } catch (std::logic_error const &) {
            refused = true;
        }
        check(refused, "checkpoint during a step");
    };
    bool inspected = false;
    if (audit)
        checks.inspectElectric = [&](auto const &) {
            checkBusy();
            inspected = true;
        };
    double const step = live.advance(target, [&](Gravity &gravity, Grid const &mesh, double) {
        checkBusy();
        return remap(gravity, mesh);
    }, audit ? &checks : nullptr);
    check(!audit || inspected, "missing intermediate save probe");
    if (audit)
        for (auto const *m : {&checks.stages, &checks.intermediate, &checks.closing})
            check(m->count && m->divergence < tolerance && m->jump < tolerance &&
                m->coarseFineJump < tolerance, "CT substep");
    return step;
}

std::size_t remoteCells(Grid const &grid, std::size_t sites) {
    auto const &o = getOptions();
    bool const weighted = o.amr.subcycle && !(grid.useCT() && o.hydro.integrator == "ader");
    auto const cut = d::partition<3>(mixed(), 1, sites, weighted);
    std::size_t remote = 0;
    check(cut.size() == grid.size(), "owner count");
    for (std::size_t p = 0; p < cut.size(); ++p)
        if (cut[p]) remote += grid.region(p).box.volume();
    check(sites == 1 ? remote == 0 : remote && remote < grid.cells(), "inactive owner");
    check(sites == 1 ? !grid.lastTraffic().cells : grid.lastTraffic().cells >= remote,
        "missing remote work");
    return remote;
}

// An independent oracle for the first Bx slope that differed during the
// v18 investigation. Check both raw datasets before testing the legacy curl.
double legacySlope(Grid const &source, H5::H5File const &file) {
    Grid::Potential a{};
    auto const data = file.openDataSet("ct_potential");
    auto const space = data.getSpace();
    hsize_t const shape[] = {1, a.size()}, origin[] = {0, 0};
    space.selectHyperslab(H5S_SELECT_SET, shape, origin);
    data.read(a.data(), H5::PredType::NATIVE_DOUBLE, H5::DataSpace(2, shape), space);
    for (std::size_t j = 0; j < a.size(); ++j)
        check(identical(a[j], source.potential(0)[0][j]), "legacy on-disk CT potential");
    check(identical(coefficient(file, 5, 1, 0), source.state(0)[5][1][0]), "legacy on-disk Bx");
    Point background;
    file.openDataSet("ct_background").read(background.data(), H5::PredType::NATIVE_DOUBLE);
    for (int j = 0; j < 3; ++j)
        check(identical(background[j], source.background()[j]), "legacy on-disk background");
    double const h = 1. / (source.baseWidth() * amr::refinementPower(source.region(0).level));
    using Basis = amr::PotentialBasis<3, 3>;
    auto const b = Basis::curl(a, background, h);
    auto const e = dg_detail::gradedPowers<3, 3>[1];
    return b[0][(e[0] * Basis::Q + e[1]) * Basis::Q + e[2]];
}

// Corrupt a private test fixture only. Keep a live, different destination and
// a recognizable regrid offset so even late failures exercise rollback.
void rejection(std::string const &path, Grid const &source) {
    Grid live(4, 1);
    initialize(live, 0.125);
    Grid const original = live;
    int offset = -1;
    auto reject = [&](std::optional<Config> expected) {
        try {
            amr::readCheckpoint(live, path, 1., expected, std::nullopt, &offset);
        } catch (std::exception const &) {
            check(offset == -1, "rejected read changed phase");
            compare(original, live, true);
            return;
        }
        throw std::runtime_error("accepted incompatible file");
    };
    auto write = [&](std::optional<Config> spec = config) {
        amr::writeCheckpoint(source, path, saved.cycle, saved.time, spec);
    };
    auto verify = [&](std::optional<Config> spec, int version) {
        std::optional<double> expectedSlope;
        {
            H5::H5File file(path, H5F_ACC_RDONLY);
            int raw = 0;
            file.openAttribute("octoII_amr_version").read(H5::PredType::NATIVE_INT, &raw);
            check(raw == version, "format discriminator");
            if (version == 4 && source.useCT()) expectedSlope = legacySlope(source, file);
            check(file.attrExists("gravity_constant") == spec.has_value(), "gravity marker");
        }
        Grid copy(4, 1);
        int phase = -1;
        auto const step = amr::readCheckpoint(copy, path, 1., spec, std::nullopt, &phase);
        check(phase == (getOptions().amr.regridByFineStep ? 0 : -1) &&
            step.cycle == saved.cycle && identical(step.time, saved.time),
            "cycle or phase");
        if (version == 4 && source.useCT()) {
            // Legacy files reconstruct B from the potential, just like a
            // direct restore. Use that independent memory path as the oracle.
            check(expectedSlope && identical(*expectedSlope, copy.state(0)[5][1][0]),
                "legacy projection of Bx");
            std::printf("PASS v4 Bx raw=%a curl=%a restored=%a\n",
                source.state(0)[5][1][0], *expectedSlope, copy.state(0)[5][1][0]);
            Grid legacy(4, 1);
            Grid::Layout layout;
            std::vector<Grid::Fields> fields;
            Grid::Potentials potentials;
            for (std::size_t p = 0; p < source.size(); ++p) {
                layout.push_back(source.region(p));
                fields.push_back(source.state(p));
                potentials.push_back(source.potential(p));
            }
            legacy.restore(layout, fields, true, source.background(), std::move(potentials));
            compare(legacy, copy, true, path);
        } else {
            compare(source, copy, true, path);
        }
    };

    write(std::nullopt);
    verify(std::nullopt, 4);
    reject(config);
    write();
    verify(config, 18);
    reject(std::nullopt);
    reject(Config{2., config.constant});
    reject(Config{config.length, 0.25});
    auto invalid = config;
    invalid.method = gravity::Method::fft;
    reject(invalid);
    invalid = config;
    invalid.isolated = true;
    reject(invalid);
    bool failed = false;
    try {
        amr::writeCheckpoint(source, path, 0, saved.time, config);
    } catch (std::exception const &) {
        failed = true;
    }
    check(failed && !fs::exists(path + ".tmp"), "invalid write published");
    verify(config, 18);

    auto corrupt = [&](auto change) {
        {
            H5::H5File file(path, H5F_ACC_RDWR);
            change(file);
        }
        reject(config);
        write();
    };
    auto replace = [&](char const *name, int value) {
        corrupt([&](auto &file) {
            file.openAttribute(name).write(H5::PredType::NATIVE_INT, &value);
        });
    };
    replace("octoII_amr_version", 4);
    replace("octoII_amr_version", 6);
    replace("octoII_amr_version", 17);
    replace("octoII_amr_version", 999);
    // A stripped, downgraded v18 must fail even when opened as plain v4.
    for (auto const keep : {"mhd_synchronized", "mhd_solver"}) {
        {
            H5::H5File file(path, H5F_ACC_RDWR);
            int const legacy = 4;
            file.openAttribute("octoII_amr_version").write(H5::PredType::NATIVE_INT, &legacy);
            for (auto const key : {"gravity_box_length", "gravity_constant", "gravity_solver",
                     "gravity_isolated", "mhd_synchronized", "mhd_solver"})
                if (std::string_view(key) != keep) file.removeAttr(key);
        }
        reject(std::nullopt);
        write();
    }
    auto const insert = [](auto &file, char const *key) {
        int const flag = std::string_view(key) == "regrid_offset" ? 0 : 1;
        auto const &type = H5::PredType::NATIVE_INT;
        file.createAttribute(key, type, H5::DataSpace(H5S_SCALAR)).write(type, &flag);
    };
    for (auto const key : {"srhd", "helmholtz_abar", "helmholtz_saha_1_X", "burn_time_unit",
             "pressure_switch", "scale_initial", "omega_baryon", "omega_x", "diode"})
        corrupt([&](auto &file) { insert(file, key); });
    globalOptions.amr.regridByFineStep = false;
    write();
    verify(config, 18);
    corrupt([&](auto &file) { insert(file, "regrid_offset"); });
    globalOptions.amr.regridByFineStep = true;
    write();
    replace("cycle", 0);
    replace("regrid_offset", 2);    // Less than the budget but invalid for a 2:1 layout.
    replace("mhd_synchronized", 0);
    replace("mhd_ct", !source.useCT());
    replace("mhd_solver", int(RiemannSolver::hll));
    replace("subcycle", !getOptions().amr.subcycle);
    replace("regrid_by_fine_step", 0);
    replace("ader", int(getOptions().hydro.integrator != "ader"));
    replace("weno", !getOptions().hydro.weno());
    replace("gravity_isolated", 1);
    for (auto const key : {"gravity_solver", "gravity_constant", "gravity_box_length",
             "gravity_isolated", "refinement_ratio", "regrid_offset", "mhd_synchronized"})
        corrupt([&](auto &file) { file.removeAttr(key); });
    corrupt([](auto &file) {
        auto const nan = std::numeric_limits<double>::quiet_NaN();
        file.openAttribute("time").write(H5::PredType::NATIVE_DOUBLE, &nan);
    });
    corrupt([&](auto &file) {
        if (source.useCT()) {
            auto const data = file.openDataSet("ct_background");
            Point b{};
            data.read(b.data(), H5::PredType::NATIVE_DOUBLE);
            b[1] += 0.125;    // Finite, shared normal trace, inconsistent with stored modes.
            data.write(b.data(), H5::PredType::NATIVE_DOUBLE);
        } else {
            auto const data = file.openDataSet("psi");
            auto const space = data.getSpace();
            hsize_t const count[] = {1, 1}, start[] = {0, source.cells() - 1};
            space.selectHyperslab(H5S_SELECT_SET, count, start);
            auto const nan = std::numeric_limits<double>::quiet_NaN();
            data.write(&nan, H5::PredType::NATIVE_DOUBLE, H5::DataSpace(H5S_SCALAR), space);
        }
    });
    // A plausible face field is insufficient if its redundant DG projection
    // was damaged. A finite change to a higher mode must also reject the file.
    if (source.useCT()) {
        for (auto const *key : {"Bx", "psi"})
            corrupt([&](auto &file) {
                auto const data = file.openDataSet(key);
                auto const space = data.getSpace();
                hsize_t const count[] = {1, 1}, start[] = {1, 0};
                space.selectHyperslab(H5S_SELECT_SET, count, start);
                H5::DataSpace const scalar(H5S_SCALAR);
                double x;
                data.read(&x, H5::PredType::NATIVE_DOUBLE, scalar, space);
                x += 0.125;
                data.write(&x, H5::PredType::NATIVE_DOUBLE, scalar, space);
            });
    }
    verify(config, 18);
}

// Complete a real load and Poisson solve, then fail the last validation.
// Only the test field can inject a bad residual or nonfinite acceleration.
struct FaultField : Gravity {
    using Gravity::Gravity;
    inline static int next = 0;
    int fault = std::exchange(next, 0);

    double residual() const {
        return fault == 1 ? 1. : Gravity::residual();
    }
    auto acceleration(std::size_t p, std::size_t i) const {
        auto g = Gravity::acceleration(p, i);
        if (fault == 2) g[1] = std::numeric_limits<double>::infinity();
        return g;
    }
};

auto load(std::string const &path) {
    return [&path](Grid &grid, Config const &spec, int &phase) {
        return amr::readCheckpoint(grid, path, 1., spec, std::nullopt, &phase);
    };
}

void write(Session const &live, std::string const &path) {
    live.save([&](Grid const &grid, checkpoint::Step step, Config const &spec, int phase) {
        amr::writeCheckpoint(grid, path, step.cycle, step.time, spec, phase);
    });
}

void lateFailure(std::string const &path) {
    using Trial = amr::magnetic_checkpoint::Session<FaultField>;
    auto const prepare = [](Grid &grid, Config const &, int &phase) {
        initialize(grid, 0.125);
        phase = 1;
        return checkpoint::Step{1, dt};
    };
    auto live = std::make_unique<Trial>(config, prepare, 4, 1);
    auto const *before = live.get();
    Trial const expected(config, prepare, 4, 1);
    for (int fault : {1, 2}) {
        FaultField::next = fault;
        bool failed = false;
        try {
            live = std::make_unique<Trial>(config, load(path), 4, 1);
        } catch (std::runtime_error const &) {
            failed = true;
        }
        check(failed && FaultField::next == 0 && live.get() == before, "late rejection");
        check(live->phase() == 1 && live->clock().cycle == 1 && identical(live->clock().time, dt),
            "live endpoint changed");
        compare(expected.mesh(), live->mesh(), true);
        compareFields(expected.mesh(), expected.field(), live->field());
    }
}

// Even an empty particle vector selects mixed gravity. A bad fresh request
// must fail before invoking the initializer, without consulting any file.
void freshFailures() {
    auto const reject = [](Config const &spec) {
        bool entered = false;
        try {
            Session trial(spec, [&](Grid &, Config const &, int &) {
                entered = true;
                return checkpoint::Step{};
            }, 4, 1);
        } catch (std::invalid_argument const &) {
            check(!entered, "invalid fresh configuration reached initializer");
            return;
        }
        throw std::runtime_error("accepted invalid fresh magnetic gravity");
    };
    Config isolated = config;
    isolated.isolated = true;
    reject(isolated);
    reject(Config{config.length, config.constant, nullptr, gravity::Method::fft});
    std::vector<dark_matter::Particle> bodies;
    reject(Config{config.length, config.constant, &bodies});
    reject(Config{0., config.constant});
    reject(Config{config.length, std::numeric_limits<double>::infinity()});

    auto const incompatible = [&](auto &option, auto value) {
        auto old = std::exchange(option, value);
        reject(config);
        option = std::move(old);
    };
    auto &o = globalOptions;
    incompatible(o.gravity.solver, gravity::Method::fft);
    incompatible(o.gravity.isolated, true);
    incompatible(o.gravity.darkMatter, true);
    incompatible(o.gravity.dimensions, 2);
    incompatible(o.grid.omega.x, 1.);
    incompatible(o.grid.scale.rate, 0.1);
    incompatible(o.hydro.magneticDiffusivity, 0.01);
    incompatible(o.hydro.eos, "helmholtz");
    incompatible(o.hydro.gamma, 1.);
    incompatible(o.hydro.species, 1);
    incompatible(o.hydro.integrator, "invalid");
    incompatible(o.hydro.reconstruction, "nodal");
    incompatible(o.hydro.mhdSolver, RiemannSolver::hllc);
    incompatible(o.amr.patchTime, true);
}

// Advance the field and perform an actual remap before injecting failure.
// No clock/phase or file may be published for this incomplete cycle.
void failedRemap(Session &live) {
    struct Failure {};
    auto const previous = live.clock();
    int const phase = live.phase();
    bool failed = false;
    try {
        live.advance(previous.time + dt, [](Gravity &field, Grid const &, double) -> bool {
            check(field.regrid({{0, amr::Region<3>(4)}}), "expected coarsening");
            throw Failure{};
        });
    } catch (Failure const &) {
        failed = true;
    }
    check(failed && live.clock().cycle == previous.cycle &&
        identical(live.clock().time, previous.time) && live.phase() == phase,
        "failed remap published an endpoint");
    bool invoked = false;
    try {
        live.save([&](auto const &...) { invoked = true; });
    } catch (std::logic_error const &) {
        check(!invoked, "failed remap invoked writer");
        return;
    }
    throw std::runtime_error("save enabled after failed remap");
}

// Coarsening at cycle 6 resets the four-cycle cadence to 6 mod 4. Merely
// checking the saved offset would miss a scheduler reset to cycle zero.
void continueCoarse(Session &reference, Session &restored, std::array<double, 8> const &initial) {
    for (int cycle = 7; cycle <= 10; ++cycle) {
        double const target = reference.clock().time + dt;
        auto const next = [&](Session &live, bool distributed) {
            globalOptions.amr.distributed = distributed;
            int calls = 0;
            double const step = advance(live, target, [&](Gravity &field, Grid const &mesh) {
                ++calls;
                check(cycle == 10 && calls == 1, "incorrect regrid cycle");
                balance(mesh, field, initial);
                check(field.regrid(mixed()), "missing scheduled refinement");
                return true;
            });
            check(calls == int(cycle == 10) && live.clock().cycle == cycle &&
                identical(live.clock().time, target), "restored regrid cadence");
            check(live.phase() == (cycle == 10 ? 0 : 2) &&
                bool(live.mesh().coarseFineFaces()) == (cycle == 10), "post-restart hierarchy");
            balance(live.mesh(), live.field(), initial);
            return step;
        };
        double const expected = next(reference, false);
        double const actual = next(restored, true);
        check(expected > 0 && std::abs(actual - expected) < tolerance, "continuation step");
        compare(reference.mesh(), restored.mesh(), false);
        compareFields(reference.mesh(), reference.field(), restored.field());
    }
}

void exercise(std::string const &path, bool save, bool sameOwners, bool negative, double b) {
    auto const sites = d::sites();
    check(sites == 1 || sites == 2, "expected one or two localities");
    check(!path.empty(), "supply Path=<private checkpoint file>");
    auto const receipt = path + ".writer";
    if (save || negative)
        check(!fs::exists(path) && !fs::exists(receipt), "use a fresh fixture");

    if (negative) freshFailures();

    // The load invocation constructs its uninterrupted reference independently
    // on this console. All non-reference work uses the actual HPX placement.
    globalOptions.amr.distributed = save || negative;
    Session reference(config, [=](Grid &grid, Config const &, int &) {
        initialize(grid, b);
        return checkpoint::Step{};
    }, 4, 1);
    auto const initial = conserved(reference.mesh(), reference.field());
    for (int cycle = 1; cycle <= saved.cycle; ++cycle) {
        advance(reference, cycle * dt, [](Gravity &field, Grid const &) {
            return field.regrid(mixed());
        });
        check(reference.clock().cycle == cycle && identical(reference.clock().time, cycle * dt),
            "clipped clock");
        balance(reference.mesh(), reference.field(), initial);
    }
    check(reference.mesh().coarseFineFaces() && !reference.phase(), "missing mixed endpoint");
    if (negative) {
        rejection(path, reference.mesh());
        lateFailure(path);
        failedRemap(reference);
        return;
    }
    if (save) {
        auto const remote = remoteCells(reference.mesh(), sites);
        write(reference, path);
        Session const copy(config, load(path), 4, 1);
        compare(reference.mesh(), copy.mesh(), true, path);
        compareFields(reference.mesh(), reference.field(), copy.field());
        // Test evidence only. No owner-dependent dataset in the checkpoint.
        std::ofstream out;
        out.exceptions(std::ios::badbit | std::ios::failbit);
        out.open(receipt, std::ios::noreplace);
        out << sites << ' ' << remote << '\n';
        out.close();
        std::printf("PASS save sites=%zu remote=%zu\n", sites, remote);
        return;
    }

    std::size_t writer{}, previous{};
    std::ifstream in(receipt);
    check(bool(in >> writer >> previous) && (writer == 1 || writer == 2) &&
        (writer == sites) == sameOwners, "writer and reader placements");
    globalOptions.amr.distributed = true;
    Session restored(config, load(path), 4, 1);
    check(restored.clock().cycle == saved.cycle && identical(restored.clock().time, saved.time) &&
        !restored.phase(), "restored clock");
    compare(reference.mesh(), restored.mesh(), true, path);
    compareFields(reference.mesh(), reference.field(), restored.field());
    balance(restored.mesh(), restored.field(), initial);

    // Both trajectories advance at their own CFL limit and coarsen when due.
    // The old mixed layout determines the just-completed quadrature work.
    std::size_t current = 0;
    auto const coarsen = [&](Gravity &gravity, Grid const &mesh) {
        balance(mesh, gravity, initial);
        if (getOptions().amr.distributed) current = remoteCells(mesh, sites);
        return gravity.regrid({{0, amr::Region<3>(4)}});
    };
    globalOptions.amr.distributed = false;
    double const expected = advance(reference, 1., coarsen);
    globalOptions.amr.distributed = true;
    double const actual = advance(restored, 1., coarsen);
    check(expected > 0 && expected < 1. - saved.time && std::abs(actual - expected) < tolerance,
        "post-restart CFL");
    check((current == previous) == sameOwners, "changed quadrature assignment");
    check(restored.clock().cycle == 6 && restored.phase() == 2 &&
        !restored.mesh().coarseFineFaces(), "coarsening phase");
    compare(reference.mesh(), restored.mesh(), false);
    compareFields(reference.mesh(), reference.field(), restored.field());
    balance(restored.mesh(), restored.field(), initial);
    auto const after = path + ".coarse" + std::to_string(sites);
    check(!fs::exists(after), "use a fresh coarsening fixture");
    write(restored, after);
    Session coarse(config, load(after), 4, 1);
    check(coarse.phase() == 2 && coarse.clock().cycle == 6 &&
        identical(coarse.clock().time, restored.clock().time), "nonzero phase restart");
    compare(restored.mesh(), coarse.mesh(), true, after);
    compareFields(restored.mesh(), restored.field(), coarse.field());
    continueCoarse(reference, coarse, initial);
    std::printf("PASS load sites=%zu->%zu remote=%zu->%zu dt=%.17g phase=%d cycle=%d\n",
        writer, sites, previous, current, actual, restored.phase(), coarse.clock().cycle);
}

}    // namespace

int main(int argc, char **argv) {
    std::string path;
    bool save = false, same = false, negative = false, zero = false;
    for (int i = 1; i < argc; ++i) {
        std::string_view const arg(argv[i]);
        if (arg.starts_with("Path=")) path = arg.substr(5);
        if (arg == "Save") save = true;
        if (arg == "Same") same = true;
        if (arg == "Reject") negative = true;
        if (arg == "ZeroB") zero = true;
        if (arg == "Weno") globalOptions.hydro.reconstruction = "weno";
        if (arg == "Ader") globalOptions.hydro.integrator = "ader";
        if (arg == "Glm") globalOptions.hydro.mhdCleaning = MhdCleaning::glm;
        if (arg == "Subcycle") globalOptions.amr.subcycle = true;
    }
    globalOptions.amr.regridInterval = 4;
    globalOptions.amr.regridByFineStep = true;
    globalOptions.amr.distributed = true;
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=2097152"};
    return hpx::init([=](int, char **) {
        int code = 0;
        try {
            exercise(path, save, same, negative, zero ? 0. : 0.5);
        } catch (H5::Exception const &e) {
            std::fprintf(stderr, "HDF5 fixture failed: %s\n", e.getDetailMsg().c_str());
            code = 1;
        } catch (std::exception const &e) {
            std::fprintf(stderr, "Magnetic restart failed: %s\n", e.what());
            code = 1;
        }
        hpx::finalize();
        return code;
    }, argc, argv, params);
}
