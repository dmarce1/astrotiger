// Exercise the public Session at a regrid boundary. Supply a fresh Path=...
// for each HPX invocation. Clocks uses one locality and Retry requires two.
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <filesystem>
#include <limits>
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
#include "amr_ratio.hpp"
#include "amr_workers.hpp"

namespace {

using Field = amr::MagneticGravity;
using Grid = Field::Mesh;
using Session = amr::magnetic_checkpoint::Session<Field>;
using Config = amr::GravityCheckpoint;
using Point = std::array<double, 3>;
namespace d = amr::distributed;

// Simulation units. The clock and half-step are exact in both time and time/L.
constexpr Config config{1.25, 0.4};
constexpr double dt = config.length * 0x1p-14;
constexpr double tolerance = 3.e-12;
constexpr checkpoint::Step start{5, 5 * dt};

void require(bool ok, char const *message) {
    if (!ok) throw std::runtime_error(message);
}

void initialize(Grid &grid) {
    constexpr double k = 2 * std::numbers::pi;
    grid.initialize([](Point const &x) {
        double const delta = 0.04 * std::cos(k * x[0]);
        return Grid::State::fromPrimitive(1 + delta, {0.02 * std::sin(k * x[0]), 0, 0},
            1 / Grid::State::adiabaticIndex() + delta, {0, 0.5 * (1 + delta), 0});
    }, [](Point const &x) -> Point {
        return {-0.02 * std::sin(k * x[0]) / k, 0, 0};
    }, {0, 0.5, 0});
}

void mixed(Grid &grid) {
    initialize(grid);
    Grid::Layout layout;
    amr::Region<3> const inner({1, 1, 1}, {3, 3, 3});
    for (auto const &box : amr::subtract(amr::Region<3>(4), inner))
        layout.push_back({0, box});
    layout.push_back({1, amr::refine(inner)});
    require(grid.regrid(layout) && grid.coarseFineFaces(), "mixed grid required");
}

void endpoint(Session const &session, checkpoint::Step step, int phase) {
    require(session.clock().cycle == step.cycle && session.clock().time == step.time &&
        session.phase() == phase, "incorrect physical clock or regrid phase");
}

void unavailable(Session const &session) {
    bool called = false;
    try {
        session.save([&](auto const &...) { called = true; });
    } catch (std::logic_error const &) {
        require(!called, "writer ran on incomplete step");
        return;
    }
    throw std::runtime_error("incomplete step available for checkpoint");
}

void save(Session const &session, std::string const &path) {
    require(!std::filesystem::exists(path) && !std::filesystem::exists(path + ".tmp"),
        "supply a fresh checkpoint path");
    int writes = 0;
    session.save([&](Grid const &grid, checkpoint::Step step, Config const &spec, int phase) {
        require(++writes == 1, "duplicate write");
        endpoint(session, step, phase);
        amr::writeCheckpoint(grid, path, step.cycle, step.time, spec, phase);
    });
    require(writes == 1, "missing checkpoint");
    H5::H5File file(path, H5F_ACC_RDONLY);
    int version = 0;
    file.openAttribute("octoII_amr_version").read(H5::PredType::NATIVE_INT, &version);
    require(version == 18, "expected v18 magnetic gravity");
}

Session readSession(std::string const &path, double end) {
    return Session(config, [&](Grid &grid, Config const &spec, int &phase) {
        return amr::readCheckpoint(grid, path, end, spec, std::nullopt, &phase);
    }, 4, 1);
}

auto conserved(Grid const &grid, Field const &field) {
    auto values = grid.totals();
    values[4] += field.potentialEnergy();
    return values;
}

void balance(Grid const &grid, Field const &field, std::array<double, 8> const &initial) {
    auto const values = conserved(grid, field);
    for (std::size_t i = 0; i < values.size(); ++i)
        require(std::abs(values[i] - initial[i]) < tolerance,
            "mass, momentum, gas plus binding energy or magnetic flux");
    if (grid.useCT())
        require(grid.maxMagneticDivergence() < tolerance && grid.maxNormalJump() < tolerance,
            "CT endpoint");
}

// Compare the whole mixed mesh before restriction can hide a failed rollback.
// Only file round trips require identical bits. The derived field is solved anew.
void compare(Grid const &a, Field const &left, Grid const &b, Field const &right, bool exact) {
    auto const same = [exact](double x, double y) {
        return exact ? std::bit_cast<std::uint64_t>(x) == std::bit_cast<std::uint64_t>(y) :
                       std::abs(x - y) < tolerance;
    };
    require(a.size() == b.size() && a.useCT() == b.useCT(), "mesh mismatch");
    if (a.useCT())
        for (int j = 0; j < 3; ++j)
            require(same(a.background()[j], b.background()[j]), "background field");
    require(left.residual() >= 0 && left.residual() <= 1.e-11 &&
        right.residual() >= 0 && right.residual() <= 1.e-11, "Poisson convergence");
    double const bound = tolerance + left.residual() + right.residual();
    double const shift = left.potential(0, 0) - right.potential(0, 0);
    require(std::abs(left.potentialEnergy() - right.potentialEnergy()) < bound, "binding energy");
    for (std::size_t p = 0; p < a.size(); ++p) {
        require(a.region(p).level == b.region(p).level && a.region(p).box == b.region(p).box,
            "patch mismatch");
        auto const &u = a.state(p);
        auto const &v = b.state(p);
        for (std::size_t f = 0; f < u.size(); ++f)
            for (std::size_t m = 0; m < u[f].size(); ++m) {
                require(u[f][m].size() == v[f][m].size(), "field extent");
                for (std::size_t i = 0; i < u[f][m].size(); ++i)
                    require(same(u[f][m][i], v[f][m][i]), "field coefficient");
            }
        if (a.useCT()) {
            require(a.potential(p).size() == b.potential(p).size(), "CT extent");
            for (std::size_t i = 0; i < a.potential(p).size(); ++i)
                for (std::size_t j = 0; j < a.potential(p)[i].size(); ++j)
                    require(same(a.potential(p)[i][j], b.potential(p)[i][j]), "CT potential");
        }
        for (int i = 0; i < a.region(p).box.volume(); ++i) {
            require(std::abs(left.potential(p, i) - right.potential(p, i) - shift) < bound,
                "gravity potential modulo gauge");
            auto const x = left.acceleration(p, i), y = right.acceleration(p, i);
            for (int j = 0; j < 3; ++j)
                require(std::abs(x[j] - y[j]) < bound, "gravity acceleration");
        }
    }
}

bool unexpectedRegrid(Field &, Grid const &, double) {
    throw std::runtime_error("unexpected regrid callback");
}

void retry(std::string const &path) {
    require(d::sites() == 2 && Grid::State::useCT(), "Retry requires two HPX localities and CT");
    constexpr double accepted = start.time + dt, proposed = start.time + 2 * dt;
    constexpr auto mode = amr::TimeStepping::subcycle;
    Grid::Layout const coarse{{0, amr::Region<3>(4)}};

    // Independent reference without Session, remote work or a rejected trial.
    globalOptions.amr.distributed = false;
    Grid control(4, 1);
    mixed(control);
    Field reference(control, config.length, config.constant);
    auto const initial = conserved(control, reference);
    Grid::CTChecks clean;
    require(reference.advance(start.time, accepted, mode, &clean) == dt, "clean half-step");

    globalOptions.amr.distributed = true;
    Session trial(config, [](Grid &grid, Config const &, int &) {
        mixed(grid);
        return start;
    }, 4, 1);
    endpoint(trial, start, 0);
    Grid::CTChecks audit;
    std::vector<std::size_t> const owners(trial.mesh().size(), 1);
    audit.owners = owners;
    int rejected = 0, remaps = 0;
    bool recovered = false;
    audit.exchange = [&](auto jobs, auto &traffic) {
        require(jobs.size() == 2, "missing remote electric owner");
        bool const active = !jobs[1].data.empty();
        bool const inject = !rejected && audit.intermediate.count != 0;
        if (inject) {
            require(active && audit.intermediate.count == 1 && !audit.closing.count,
                "expected a remote batch between fine steps");
            endpoint(trial, start, 0);
            unavailable(trial);
            jobs[1].data.front() = std::numeric_limits<double>::quiet_NaN();
        }
        auto replies = d::electricBatches(std::move(jobs), traffic);
        require(replies.size() == 2, "missing electric reply");
        if (inject) {
            require(replies[1].empty(), "owner accepted invalid electric batch");
            ++rejected;
        } else if (active) {
            require(!replies[1].empty(), "unexpected owner rejection");
            if (rejected && !audit.intermediate.count) recovered = true;
        }
        return replies;
    };
    auto const coarsen = [&](Field &field, Grid const &grid, double time) {
        require(++remaps == 1 && rejected == 1 && recovered && time == accepted,
            "regrid did not follow the accepted retry");
        endpoint(trial, start, 0);
        unavailable(trial);
        auto const traffic = grid.lastTraffic();
        require(traffic.cells && traffic.edgeBuffers && grid.lastFineSteps() == 2,
            "missing remote work or fine steps");
        compare(control, reference, grid, field, false);
        balance(grid, field, initial);
        require(field.regrid(coarse), "coarsening failed");
        return true;
    };
    require(trial.advance(proposed, coarsen, &audit) == dt && remaps == 1,
        "expected one accepted half-step and one remap");
    require(audit.stages.count == clean.stages.count && audit.intermediate.count == 1 &&
        audit.closing.count == 1, "rejected substeps leaked into CT accounting");
    for (auto const *m : {&audit.stages, &audit.intermediate, &audit.closing})
        require(m->count && m->divergence < tolerance && m->jump < tolerance &&
            m->coarseFineJump < tolerance, "retry violated CT");

    // The fine-step schedule shrinks to two cycles on the mixed grid.
    // Coarsening at cycle six restores a four-cycle period with offset two.
    endpoint(trial, {6, accepted}, 2);
    require(reference.regrid(coarse), "reference coarsening failed");
    compare(control, reference, trial.mesh(), trial.field(), false);
    balance(trial.mesh(), trial.field(), initial);
    save(trial, path);
    auto restored = readSession(path, 8 * dt);
    endpoint(restored, {6, accepted}, 2);
    compare(trial.mesh(), trial.field(), restored.mesh(), restored.field(), true);

    // A lost phase would spuriously regrid at cycle eight.
    for (int cycle : {7, 8}) {
        double const end = cycle * dt;
        globalOptions.amr.distributed = false;
        require(reference.advance(end - dt, end, mode) == dt, "reference continuation");
        globalOptions.amr.distributed = true;
        require(restored.advance(end, unexpectedRegrid) == dt, "restart continuation");
        endpoint(restored, {cycle, end}, 2);
        compare(control, reference, restored.mesh(), restored.field(), false);
        balance(restored.mesh(), restored.field(), initial);
    }
    std::printf("PASS retry sites=2 rejected=%d regrids=%d time=%.17g phase=%d cycle=%d "
                "intermediate_divB=%.9g intermediate_cf=%.9g\n",
        rejected, remaps, accepted, restored.phase(), restored.clock().cycle,
        audit.intermediate.divergence, audit.intermediate.coarseFineJump);
}

template <class Action>
void expectOverflow(Action const &action) {
    try {
        action();
    } catch (std::overflow_error const &) {
        return;
    }
    throw std::runtime_error("cycle overflow was accepted");
}

void clocks(std::string const &path) {
    require(d::sites() == 1, "Clocks requires one HPX locality");
    auto const seed = [](checkpoint::Step step) {
        return Session(config, [step](Grid &grid, Config const &, int &) {
            initialize(grid);
            return step;
        }, 4, 1);
    };

    // Reading the final endpoint is legal even if another cycle is impossible.
    // A refused cycle never started, so its synchronized state is still usable.
    {
        constexpr checkpoint::Step last{std::numeric_limits<int>::max(), 1.};
        auto const source = seed(last);
        save(source, path);
        auto final = readSession(path, last.time);
        endpoint(final, last, 0);
        require(!checkpoint::willAdvance(final.clock(), last.time), "advanced at final time");
        expectOverflow([&] { readSession(path, last.time + dt); });
        expectOverflow([&] { final.advance(last.time + dt, unexpectedRegrid); });
        endpoint(final, last, 0);
        compare(source.mesh(), source.field(), final.mesh(), final.field(), true);
        bool saved = false;
        final.save([&](Grid const &, checkpoint::Step step, Config const &, int phase) {
            endpoint(final, step, phase);
            saved = true;
        });
        require(saved, "clock overflow invalidated a synchronized session");
    }

    // A CFL step can advance the unit-domain clock but round away on the
    // physical clock. Transport has run, so this session must not be saved.
    constexpr checkpoint::Step late{3, 0x1p52};
    auto const stall = path + ".stall";
    save(seed(late), stall);
    auto live = readSession(stall, late.time + 1.);
    bool refused = false;
    try {
        live.advance(late.time + 1., unexpectedRegrid);
    } catch (std::runtime_error const &error) {
        if (std::string_view(error.what()) != "Euler-Poisson time step stalled") throw;
        refused = true;
    }
    require(refused, "nonprogress accepted");
    endpoint(live, late, 0);
    unavailable(live);
    std::printf("PASS clocks sites=1 ct=%d final=1 overflow=1 stalled=1\n",
        int(live.mesh().useCT()));
}

}    // namespace

int main(int argc, char **argv) {
    std::string path;
    bool retryCase = false, clockCase = false;
    for (int i = 1; i < argc; ++i) {
        std::string_view const arg(argv[i]);
        if (arg.starts_with("Path=")) path = arg.substr(5);
        if (arg == "Clocks") clockCase = true;
        if (arg == "Retry") retryCase = true;
        if (arg == "Weno") globalOptions.hydro.reconstruction = "weno";
        if (arg == "Ader") globalOptions.hydro.integrator = "ader";
        if (arg == "Glm") globalOptions.hydro.mhdCleaning = MhdCleaning::glm;
    }
    globalOptions.amr.subcycle = true;
    globalOptions.amr.regridInterval = 4;
    globalOptions.amr.regridByFineStep = true;
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=2097152"};
    return hpx::init([=](int, char **) {
        int code = 0;
        try {
            require(!path.empty() && retryCase != clockCase, "supply Path=... and Retry or Clocks");
            if (retryCase)
                retry(path);
            else
                clocks(path);
        } catch (H5::Exception const &error) {
            std::fprintf(stderr, "MHD driver HDF5: %s\n", error.getDetailMsg().c_str());
            code = 1;
        } catch (std::exception const &error) {
            std::fprintf(stderr, "MHD driver: %s\n", error.what());
            code = 1;
        }
        hpx::finalize();
        return code;
    }, argc, argv, params);
}
