#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx_init.hpp>

#include "amr_collectives.hpp"
#include "amr_console.hpp"
#include "constants.hpp"
#include "fld_euler.hpp"
#include "options.hpp"

namespace {

using fld::Euler;
using Gas = Euler::Gas;
using Step = amr::TimeStepping;
namespace dist = amr::distributed;
namespace po = hpx::program_options;
constexpr int width = 8;
constexpr double heat = .01;
constexpr double dt = .001;

void require(bool local, char const *message) {
    if (dist::maximum({double(!local), 0., 0., 0.})[0])
        throw std::runtime_error(message);
}

void rejected(auto const &trial) {
    bool caught = false;
    try {
        trial();
    } catch (std::exception const &) {
        caught = true;
    }
    require(caught, "Missing collective rejection");
}

Gas::Initial material(double v) {
    return [v](auto const &) {
        Gas::State u;
        u.setDensity(1.);
        u.setMomentum({v, 0., 0.});
        u.setEnergy(heat + .5 * v * v);
        u.setTau(u.entropyTracer(heat));
        return u;
    };
}

auto layout(bool refined = false) {
    std::vector<std::vector<amr::PointD<3>>> tags(1);
    if (refined) tags[0].push_back({1, 3, 5});
    return amr::makeLayout<3>(width, tags, amr::LayoutMode::octree, 2);
}

double pulse(int level, amr::PointD<3> const &x) {
    double const phase = (x[0] + .5) / (width * amr::refinementPower(level));
    return .003 - .002 * std::cos(2. * std::numbers::pi * phase);
}

void cells(Euler const &s, auto const &apply) {
    for (std::size_t p = 0; p < s.gas().size(); ++p) {
        if (!s.gas().owns(p)) continue;
        auto const &[level, box] = s.gas().region(p);
        auto const &u = s.gas().state(p);
        auto const e = s.radiation(p);
        forEach(box, [&](auto const &x) {
            auto const j = box.flatten(x);
            double sum = 0.;
            for (std::size_t g = 0; g < s.groups(); ++g) sum += e[j * s.groups() + g];
            apply(level, x, u, j, sum);
        });
    }
}

auto budget(Euler const &s) {
    std::vector<double> values(5);
    cells(s, [&](int level, auto, auto const &u, auto j, double e) {
        double const h = 1. / (width * amr::refinementPower(level));
        double const volume = h * h * h;
        for (int k = 0; k < 5; ++k) values[k] += u[k][0][j] * volume;
        values[4] += e * volume;
    });
    auto rows = dist::gatherRows(std::move(values));
    std::vector<double> sum;
    if (!dist::rank()) {
        sum = std::move(rows[0]);
        for (std::size_t r = 1; r < rows.size(); ++r)
            for (int k = 0; k < 5; ++k) sum[k] += rows[r][k];
    }
    return dist::broadcastRows(std::move(sum));
}

void compare(std::vector<double> const &a, std::vector<double> const &b,
    double eps, char const *reason) {
    bool ok = a.size() == b.size();
    for (std::size_t i = 0; ok && i < a.size(); ++i)
        ok = std::abs(a[i] - b[i]) <= eps;
    require(ok, reason);
}

auto snapshot(Euler const &s) {
    std::vector<double> values{s.time(), double(s.steps()), double(s.gas().size())};
    cells(s, [&](int, auto, auto const &u, auto j, double e) {
        for (auto const &field : u)
            for (auto const &mode : field) values.push_back(mode[j]);
        values.push_back(e);
    });
    if (s.groups() > 1)
        for (std::size_t p = 0; p < s.gas().size(); ++p) {
            auto const row = s.radiation(p);
            values.insert(values.end(), row.begin(), row.end());
        }
    return values;
}

void stepLimits() {
    // The second locality has no cells on this layout, but must still
    // participate in the moving-material reduction.
    Euler::Layout const single{{0, amr::Region<3>(width)}};
    auto const counters = [](Euler const &s) {
        auto const &gas = s.gas();
        return std::array{s.ownedCells(), gas.payloadBytes(), gas.packets(),
            gas.lastCellUpdates(), std::size_t(gas.lastFineSteps())};
    };

    {
        Euler fixed(single, width, {0., 30., 1., true}, material(0.), pulse);
        auto const before = snapshot(fixed);
        auto const counts = counters(fixed);
        double const limit = fixed.radiationStepLimit();
        require(std::isinf(limit) && limit > 0., "Fixed material radiation step limit");
        compare(before, snapshot(fixed), 0., "Fixed step limit changed fields or clock");
        require(counts == counters(fixed), "Fixed step limit changed counters");
    }

    auto const moving = [&](Euler::Layout const &grid, bool singlePatch) {
        constexpr double velocity = .04;
        Euler s(grid, width, {0., 30., 1.}, material(velocity), pulse);
        auto const before = snapshot(s);
        auto const counts = counters(s);

        // The prescribed state has unit density and x-velocity only.
        // Evaluate the signal from the initial data and physical cell width.
        double localRate = 0.;
        cells(s, [&](int level, auto const &x, auto const &, auto, double) {
            double const rate = (velocity + 2. * std::sqrt(pulse(level, x))) *
                (width * amr::refinementPower(level));
            localRate = std::max(localRate, rate);
        });
        auto const bounds = dist::maximum({localRate, double(!s.ownedCells()), 0., 0.});
        double const limit = s.radiationStepLimit();
        double const expected = .4 / bounds[0];
        require(std::isfinite(expected) && expected > 0. && std::isfinite(limit) &&
            std::abs(limit - expected) <= 8. * std::numeric_limits<double>::epsilon() * expected,
            "Moving material radiation step limit");
        require(!singlePatch || (bounds[1] != 0.) == (dist::sites() > 1),
            "Single-patch radiation step limit did not exercise an empty owner");
        compare(before, snapshot(s), 0., "Moving step limit changed fields or clock");
        require(counts == counters(s), "Moving step limit changed counters");
    };
    moving(single, true);
    moving(layout(true), false);
}

void stationary() {
    auto const grid = layout(true);
    Euler s(grid, width, {0., 30., 1., true}, material(0), pulse);
    fld::Composite reference(grid, width, 1., true);
    std::vector<double> row;
    cells(s, [&](int, auto, auto const &, auto, double e) {
        row.push_back(e);
        row.push_back(heat);
    });
    auto const result = reference.advance(row, std::array{30.}, dt * getCodeConstants().c);
    auto const step = s.advance(dt);
    bool ok = result.cycles == step.diffusion.cycles && !step.faceBytes;
    std::size_t i = 0;
    cells(s, [&](int, auto, auto const &u, auto j, double e) {
        ok &= e == row[i] && std::abs(u[4][0][j] - heat) < 1.e-14;
        i += 2;
    });
    require(ok, "Fixed material diverged from composite FLD");
}

void recoil(bool moving) {
    double const v = moving ? .04 : 0.;
    auto const tube = [](int, auto const &x) { return x[0] < width / 2 ? .006 : .001; };
    Euler::Initial const initial = moving ? Euler::Initial(pulse) : Euler::Initial(tube);
    Euler s(layout(), width, {0., 1.e10, 1.}, material(v), initial);
    auto const before = budget(s);
    auto const step = s.advance(dt);
    bool ok = step.dt == dt;
    cells(s, [&](int, auto x, auto const &u, auto j, double e) {
        auto value = [&](int shift) {
            auto y = x;
            y[0] = (x[0] + width + shift) % width;
            return initial(0, y);
        };
        // At constant initial velocity, the pressure part of the enthalpy
        // divergence cancels v.dp. The half-kick kinetic energy remains.
        double const dp = dt * width * (value(-1) - value(1)) / 6.;
        double const advected = value(0) - v * dt * width * (value(0) - value(-1));
        ok &= std::abs(u[0][0][j] - v - dp) < 2.e-13 &&
            std::abs(u[4][0][j] - heat - .5 * (v + dp) * (v + dp)) < 2.e-13 &&
            std::abs(e - advected + .5 * dp * dp) < 2.e-12;
    });
    require(ok, moving ? "Moving thick pulse" : "Radiation pressure tube");
    compare(before, budget(s), 2.e-12, "Recoil conservation");
}

fld::EulerMedium absorbing() {
    auto const c = getCodeConstants();
    double const mu = std::pow(.0001 / c.aR, .25) * c.kB /
        ((Gas::State::kGamma - 1.) * c.amu * heat);
    return {100., 30., mu};
}

void thermal(double initial) {
    Euler s(layout(), width, absorbing(), material(0), [=](int, auto) { return initial; });
    s.advance(dt);
    double lo = 0., hi = heat + initial;
    for (int k = 0; k < 64; ++k) {
        double const h = .5 * (hi + lo);
        double const emit = .0001 * std::pow(h / heat, 4);
        double const change = 100. * dt * getCodeConstants().c * (heat + initial - h - emit);
        if (h - heat < change) lo = h;
        else hi = h;
    }
    bool ok = true;
    cells(s, [&](int, auto, auto const &u, auto j, double e) {
        ok &= std::abs(u[4][0][j] - lo) < 1.e-13 &&
            std::abs(e - (heat + initial - lo)) < 1.e-13;
    });
    require(ok, "Implicit thermal exchange");
}

void transfer(bool write, bool read) {
    Euler s(layout(), width, absorbing(), material(.03), pulse);
    auto const initial = snapshot(s);
    auto const before = budget(s);
    rejected([&] { s.advance(dt, Step::synchronized, dist::rank() != 0); });
    compare(initial, snapshot(s), 0., "Late rejection changed state");
    rejected([&] { s.couple(.5, dt); });
    rejected([&] { s.regrid(layout(true), dist::rank() != 0); });
    compare(initial, snapshot(s), 0., "Rejected remap changed state");

    auto const sent = s.regrid(layout(true));
    auto const step = s.advance(dt, Step::subcycle);
    auto const bytes = dist::maximum({double(sent), double(step.faceBytes),
        double(step.haloBytes), double(s.gas().lastFineSteps())});
    require(bytes[3] == 2 && step.dt == dt && s.steps() == 1 &&
        (dist::sites() == 1 || (bytes[0] && bytes[1] && bytes[2])),
        "Expected joint migration, face transfer, diffusion and subcycling");
    compare(before, budget(s), 2.e-11, "AMR combined conservation");

    // Reconstruct both the saved state and its continuation independently
    // when restoring a file written with a different locality count.
    require(!(read && write), "Ambiguous test fixture");
    std::string const path = write || read ? "fld_euler_pair.h5" : "fld_euler_single.h5";
    if (!read) s.save(path);
    auto r = Euler::restore(path);
    compare(snapshot(s), snapshot(*r), !read ? 0. : 1.e-10, "Restored fields");
    if (!write) require(dist::rank() || std::remove(path.c_str()) == 0,
        "Remove own FLD test checkpoint");

    auto const interval = s.advance(2 * dt);
    double const accepted = r->candidateGas().advance(dt, 2 * dt);
    r->couple(dt, accepted);
    require(interval.dt == accepted && r->time() == s.time() && r->steps() == 2,
        "Inconsistent accepted gas interval");
    compare(snapshot(s), snapshot(*r), 1.e-10, "Restart continuation");
    r->regrid(layout());
    compare(before, budget(*r), 2.e-11, "AMR restriction conservation");
}

constexpr double infinity = std::numeric_limits<double>::infinity();

void groupThermal() {
    auto const c = getCodeConstants();
    auto const mu = absorbing().molecularWeight;
    double const t0 = (Gas::State::kGamma - 1.) * mu * c.amu * heat / c.kB;
    fld::EulerMedium const medium{0., 0., mu, true,
        {{2. * t0, 100., 30.}, {4. * t0, 0., 250.}, {infinity, 450., 5.}}};
    constexpr std::array initial{.001, .0006, .0004};
    Euler s(layout(), width, medium, material(0), [&](int, auto, std::span<double> row) {
        std::copy(initial.begin(), initial.end(), row.begin());
    });
    s.advance(dt);

    // Independent composite Simpson quadrature, then bisection of the
    // total energy equation. The middle group only scatters.
    auto const fraction = [](double edge) {
        double const dx = edge / 512;
        double sum = 0.;
        for (int i = 1; i <= 512; ++i) {
            double const x = i * dx;
            sum += (i == 512 ? 1 : (i % 2 ? 4 : 2)) * x * x * x / std::expm1(x);
        }
        return 5. * dx * sum / std::pow(std::numbers::pi, 4);
    };
    std::array<double, 3> expected{};
    double lo = heat, hi = .012;
    for (int n = 0; n < 60; ++n) {
        double const h = (lo + hi) / 2;
        double const b = .0001 * std::pow(h / heat, 4);
        double balance = h - heat;
        for (int g = 0; g < 3; ++g) {
            double const q = c.c * dt * medium.bands[g].absorption;
            double const w = g ? 1. - fraction(4. * heat / h) : fraction(2. * heat / h);
            expected[g] = (initial[g] + q * b * w) / (1. + q);
            balance += expected[g] - initial[g];
        }
        if (balance > 0) hi = h;
        else lo = h;
    }
    bool ok = true;
    cells(s, [&](int, auto, auto const &u, auto j, double) {
        ok &= std::abs(u[4][0][j] - lo) < 2.e-13;
    });
    for (std::size_t p = 0; p < s.gas().size(); ++p) {
        auto const row = s.radiation(p);
        for (std::size_t k = 0; k < row.size(); ++k)
            ok &= std::abs(row[k] - expected[k % 3]) < 2.e-13;
    }
    require(ok, "Independent multigroup thermal balance");
}

void frequencyDrift() {
    fld::EulerMedium const m{0., 0., 1., false, {{1., 0., 1.e12}, {infinity, 0., 1.e12}}};
    Euler s(layout(), width, m, material(0), [](int, auto, std::span<double> row) {
        row[0] = row[1] = .002;
    });
    auto const v = [](int x) { return .02 * std::sin(2. * std::numbers::pi * x / width); };
    auto const visit = [&](auto const &op) {
        for (std::size_t p = 0; p < s.gas().size(); ++p) {
            if (!s.gas().owns(p)) continue;
            auto const &box = s.gas().region(p).box;
            forEach(box, [&](auto x) { op(p, box.flatten(x), x[0]); });
        }
    };
    visit([&](auto p, auto j, int x) {
        auto &u = s.candidateGas().state(p);
        u[0][0][j] = v(x);
        u[4][0][j] = heat + .5 * v(x) * v(x);
    });
    auto const before = budget(s);
    s.couple(0., dt);
    bool ok = true;
    visit([&](auto p, auto j, int x) {
        // Uniform pressure, no kick. Expansion redshifts the high band,
        // compression blueshifts the low band. Both edge weights are one.
        double const a = dt * width * (v(x + 1) - v(x - 1)) / 6.;
        double const e = .002 * (1. - 4. * a);
        double const donor = e / (1. + std::abs(a));
        int const d = a > 0 ? 1 : 0;
        auto const row = s.radiation(p);
        ok &= std::abs(row[2 * j + d] - donor) < 2.e-12 &&
            std::abs(row[2 * j + 1 - d] - (2. * e - donor)) < 2.e-12;
    });
    require(ok, "Redshift and blueshift of thick groups");
    compare(before, budget(s), 2.e-12, "Frequency transfer conservation");
}

void groupDiffusion() {
    auto const grid = layout(true);
    fld::EulerMedium const m{0., 0., 1., true, {{1., 0., 30.}, {infinity, 0., 500.}}};
    Euler s(grid, width, m, material(0), [](int level, auto x, std::span<double> row) {
        row[0] = pulse(level, x);
        row[1] = .006 - row[0];
    });
    std::array<std::vector<double>, 2> separate;
    for (std::size_t g = 0; g < separate.size(); ++g) {
        auto &row = separate[g];
        for (std::size_t p = 0; p < s.gas().size(); ++p) {
            auto const e = s.radiation(p);
            for (std::size_t k = g; k < e.size(); k += 2) {
                row.push_back(e[k]);
                row.push_back(heat);
            }
        }
        fld::Composite reference(grid, width, 1., true);
        reference.advance(row, std::array{m.bands[g].scattering}, dt * getCodeConstants().c);
    }
    s.advance(dt);
    bool ok = true;
    std::size_t i = 0;
    for (std::size_t p = 0; p < s.gas().size(); ++p) {
        auto const e = s.radiation(p);
        for (std::size_t k = 0; k < e.size(); k += 2, i += 2)
            for (std::size_t g = 0; g < separate.size(); ++g)
                ok &= std::abs(e[k + g] - separate[g][i]) < 1.e-12;
    }
    require(ok, "Unequal group diffusion differs from separate gray solves");
}

void groupedTransfer() {
    fld::EulerMedium const m{0., 0., 1., false, {{1., 0., 30.}, {infinity, 0., 500.}}};
    Euler s(layout(), width, m, material(.03), [](int level, auto x, std::span<double> row) {
        row[0] = pulse(level, x);
        row[1] = .006 - row[0];
    });
    auto const initial = snapshot(s);
    auto const before = budget(s);
    rejected([&] { s.advance(dt, Step::synchronized, dist::rank() != 0); });
    compare(initial, snapshot(s), 0., "Multigroup step rollback");
    rejected([&] { s.regrid(layout(true), dist::rank() != 0); });
    compare(initial, snapshot(s), 0., "Multigroup transfer rollback");
    s.regrid(layout(true));
    s.advance(dt, Step::subcycle);
    s.regrid(layout());
    compare(before, budget(s), 2.e-11, "Multigroup AMR conservation");
}

int run(po::variables_map &vm) {
    int status = 0;
    try {
        require(int(dist::sites()) == vm["sites"].as<int>(), "HPX locality count");
        globalOptions.amr.ratio = 2;
        globalOptions.amr.levels = 1;
        globalOptions.amr.parallel = false;
        stepLimits();
        stationary();
        recoil(true);
        recoil(false);
        thermal(.00001);
        thermal(.001);
        groupThermal();
        frequencyDrift();
        groupDiffusion();
        groupedTransfer();
        transfer(vm["save-test"].as<bool>(), vm["load-test"].as<bool>());
        if (!dist::rank()) std::printf("FLD Euler passed on %zu site(s)\n", std::size_t(dist::sites()));
    } catch (std::exception const &e) {
        std::fprintf(stderr, "FLD Euler failed on owner %zu, %s\n", std::size_t(dist::rank()), e.what());
        status = 1;
    }
    auto const result = dist::maximum({double(status), 0., 0., 0.});
    if (!dist::rank()) hpx::finalize();
    return int(result[0]);
}

}    // namespace

int main(int argc, char **argv) {
    po::options_description options("Moving Euler and gray or multigroup FLD");
    options.add_options()
        ("sites", po::value<int>()->default_value(1), "Expected HPX sites")
        ("save-test", po::bool_switch(), "Keep test checkpoint")
        ("load-test", po::bool_switch(), "Consume test checkpoint");
    hpx::init_params params;
    params.cfg = {"hpx.run_hpx_main!=1", "hpx.stacks.small_size=1048576"};
    params.desc_cmdline = options;
    return hpx::init(run, argc, argv, params);
}
