// Fixed periodic unit cube. Use the existing split and conservative gravity
// work (Reynolds et al., arXiv:0901.1110 and Mullen et al., arXiv:2012.01340).
// FLD is the last participant to vote and the first to publish.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <numbers>
#include <optional>
#include <span>
#include <stdexcept>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include <hpx/collectives/channel_communicator.hpp>
#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>
#include <hpx/serialization/array.hpp>

#include "amr_collectives.hpp"
#include "amr_console.hpp"
#include "amr_gravity.hpp"
#include "amr_particles.hpp"
#include "constants.hpp"
#include "fld_euler.hpp"
#include "options.hpp"

namespace {

namespace d = amr::distributed;
namespace channels = hpx::collectives;
using Gas = fld::Euler::Gas;
using Field = amr::PeriodicGravity<Gas>;
using Particle = dark_matter::Particle;
static_assert(std::is_same_v<Gas, amr::Hydro3D>);
constexpr auto synchronized = amr::TimeStepping::synchronized;
constexpr int width = 8;
constexpr double heat = .01, firstEnd = 0x1p-13;
constexpr std::size_t count = 8;

void require(bool local, char const *message) {
    if (d::maximum({double(!local), 0., 0., 0.})[0])
        throw std::runtime_error(message);
}

// Same two-site ordered reduction as the resident driver. The independent
// ID blocks stay put even when every particle crosses the ownership cut.
struct Store final : d::ParticleStore {
    struct Row {
        gravity::KickMoments gas;
        double energy = 0;

        void serialize(auto &ar, unsigned) {
            ar & gas.mass & gas.force & gas.torque & gas.geometry.first;
            for (int i = 0; i < 3; ++i)
                for (int j = 0; j <= i; ++j)
                    ar & gas.geometry.second[i][j];
            ar & energy;
        }
    };

    channels::channel_communicator chain = channels::create_channel_communicator(
        "/octoII/test/fldCosmology/ordered/", channels::num_sites_arg{d::sites()},
        channels::this_site_arg{d::rank()}).get();

    Store() { d::resident = this; }
    ~Store() override { d::resident = nullptr; }

    d::GravityBuffers transfer(d::GravityBuffers) const override {
        throw std::logic_error("Expected direct two-owner particle exchange");
    }

    void fold(gravity::KickMoments gas, d::Result &traffic) override {
        require(std::ranges::all_of(samples, [](auto const &s) { return s.mass > 0; }),
            "Missing particle ID");
        auto const peer = channels::that_site_arg{1 - d::rank()};
        auto const tag = channels::tag_arg{0};
        Row row{gas};
        if (d::rank()) row = channels::get<Row>(chain, peer, tag).get();
        for (auto const &s : samples) {
            row.gas.add(s.x, s.mass, s.force);
            row.energy += dark_matter::detail::bindingEnergy(s.mass, s.potential);
        }
        channels::set(chain, peer, std::move(row), tag).get();
        if (!d::rank()) {
            row = channels::get<Row>(chain, peer, tag).get();
            moments = row.gas;
            moments.packed = gas.packed;
            potential = row.energy;
        }
        traffic.gravityBytes += 16 * sizeof(long double) + sizeof(double);
        ++traffic.gravityPackets;
    }
};

fld::EulerMedium medium() {
    // Match the moving gray thermal test in test_fld_euler.cpp.
    auto const c = getCodeConstants();
    double const mu = std::pow(.0001 / c.aR, .25) * c.kB /
        ((Gas::State::kGamma - 1.) * c.amu * heat);
    return {100., 30., mu};
}

Gas::State gasInitial(std::array<double, 3> const &x) {
    double const rho = 1. + .05 * std::cos(2. * std::numbers::pi * x[0]);
    Gas::State u;
    u.setDensity(rho);
    u.setMomentum({.03 * rho, 0., 0.});
    u.setEnergy(heat + .5 * rho * .03 * .03);
    u.setTau(u.entropyTracer(heat));
    return u;
}

double pulse(int, amr::PointD<3> const &x) {
    return .003 - .002 * std::cos(2. * std::numbers::pi * (x[0] + .5) / width);
}

Particle seed(std::size_t id) {
    return {{id & 4 ? .75 : .25, id & 2 ? .75 : .25, id & 1 ? .5001 : .4999},
        {.01, .02, id & 1 ? -.16 : .16}, .001};
}

bool exactInterval(double start, double target, double limit, double dt) {
    double const end = start + dt;
    return dt > 0 && dt <= limit && dt <= target - start && end > start &&
        std::isfinite(end) && end <= target && Gas::Grid::stepEndTime(start, dt, target) == end;
}

struct Trial {
    double dt = 0, limit = 0, target = 0, before = 0, after = 0;
    std::size_t migrations = 0;
    double momentum = 0;
    fld::EulerStep radiation{};
};

struct Case {
    fld::Euler state{amr::makeLayout<3>(width, {}, amr::LayoutMode::octree, 4),
        width, medium(), gasInitial, pulse};
    std::vector<Particle> local;
    d::Result stats;
    std::optional<Field> field;
    std::size_t probe = 0;

    Case() {
        auto const &gas = state.gas();
        require(&gas == &state.candidateGas() && state.ownedCells() &&
            !gas.scale().enabled() && !gas.speciesCount() &&
            state.groups() == 1 && !state.medium().fixedMaterial, "Invalid shared gray gas");
        while (!gas.owns(probe)) ++probe;
        if (auto *s = d::resident) {
            s->count = s->cold = count;
            s->bodies.clear();
            s->samples.clear();
            s->moments = {};
            s->potential = 0.;
        }
        for (std::size_t id = 0; id < count; ++id) {
            auto const body = seed(id);
            if (!d::resident) local.push_back(body);
            else if (gas.owns(d::particlePatch(gas, 1., body.position)))
                d::resident->bodies.push_back({id, body});
        }
        prepare();
    }

    void prepare() {
        auto *owned = d::resident ? &d::resident->bodies : nullptr;
        field.emplace(state.candidateGas(), 1., .1, owned ? &stats : nullptr,
            std::span<Particle>(local), true, owned, gravity::Method::multigrid);
    }

    template <class F>
    void particles(F const &visit) const {
        if (d::resident) {
            for (auto const &b : d::resident->bodies) visit(b.id, b.particle);
        } else {
            for (std::size_t i = 0; i < local.size(); ++i) visit(i, local[i]);
        }
    }

    // This CPU test saves the mesh itself because the gas work counters
    // and partition traffic counters have no public setters. Retain only
    // local particles and ordered samples. FLD retains the accepted light.
    // A veto invalidates the derived Poisson slabs.
    void advance(double stop, bool accept, Trial &trial) {
        auto &gas = state.candidateGas();
        double const start = state.time();
        auto const phase = std::array{start, stop, double(state.steps()), double(stats.cycles)};
        auto const bounds = d::maximum(phase);
        require(phase == bounds && stats.time == start && state.steps() == std::size_t(stats.cycles) &&
            stop > start && std::isfinite(stop), "Inconsistent owner clocks");
        trial.limit = state.radiationStepLimit();
        trial.target = std::min(stop, start + trial.limit);
        require(trial.limit > 0 && trial.target > start, "Stalled radiation clock");

        auto const previous = stats;
        Gas saved = gas;
        auto savedLocal = local;
        auto *s = d::resident;
        std::vector<d::Body> bodies;
        std::vector<d::ParticleStore::Sample> samples;
        gravity::KickMoments moments;
        double potential = 0;
        if (s) {
            bodies = s->bodies;
            moments = s->moments;
            potential = s->potential;
            samples.swap(s->samples);
        }
        try {
            trial.before = field->potentialEnergy();
            trial.dt = field->advance(start, trial.target, synchronized);
            trial.after = field->potentialEnergy();
            trial.migrations = stats.particleMigrations - previous.particleMigrations;
            double const dt = trial.dt;
            bool const valid = exactInterval(start, trial.target, trial.limit, dt);
            auto const vote = d::maximum({valid ? dt : 0., valid ? -dt : 0., start, -start});
            if (!(vote[0] > 0 && vote[0] == -vote[1] && vote[2] == -vote[3]))
                throw std::runtime_error("Inconsistent gravity and FLD interval");
            // Record one owned momentum after both gravity kicks to isolate
            // the mechanical recoil from the gray pressure gradient.
            trial.momentum = state.gas().state(probe)[0][0][0];
            // All gravity work, including the second kicks, is complete.
            // No further fallible operation participates in this commit.
            trial.radiation = state.couple(start, dt, accept);
        } catch (...) {
            field.reset();
            gas = std::move(saved);
            local.swap(savedLocal);
            if (s) {
                s->bodies.swap(bodies);
                s->samples.swap(samples);
                s->moments = moments;
                s->potential = potential;
            }
            stats = previous;
            throw;
        }
        stats.time = start + trial.dt;
        ++stats.cycles;
        stats.fineSteps += gas.lastFineSteps();
        stats.updates += gas.lastCellUpdates();
        stats.bytes = gas.payloadBytes();
        stats.packets = gas.packets();
    }

    // All six modal fields, every gray cell, ID-sorted owner records and
    // accepted work. No field or particle arrays cross the owner boundary.
    auto snapshot() const {
        auto const &g = state.gas();
        std::vector<double> out{state.time(), double(state.steps()), stats.time, double(stats.cycles),
            double(stats.fineSteps), double(stats.updates), double(g.lastFineSteps()),
            double(g.lastCellUpdates()), double(g.payloadBytes()), double(g.packets()),
            double(stats.bytes), double(stats.packets), double(stats.gravityBytes),
            double(stats.gravityPackets), double(stats.particleMigrations),
            double(stats.remoteParticleSteps), double(stats.poissonCells),
            double(stats.remotePoissonCells), double(stats.poissonCycles),
            double(stats.poissonBytes), double(stats.poissonPackets)};
        out.reserve(out.size() + state.ownedCells() * (6 * g.state(probe)[0].size() + 1)
            + 16 * count + 18);
        auto const append = [&](auto const &a) {
            for (double x : a) out.push_back(x);
        };
        for (std::size_t p = 0; p < g.size(); ++p) {
            if (!g.owns(p)) continue;
            for (auto const &f : g.state(p))
                for (auto const &mode : f) append(mode);
            append(state.radiation(p));
        }
        particles([&](std::size_t id, Particle const &b) {
            out.push_back(double(id));
            append(b.position);
            append(b.momentum);
            out.push_back(b.mass);
        });
        if (auto const *s = d::resident) {
            out.push_back(s->potential);
            append(s->moments.pack());
            out.push_back(double(s->moments.packed));
            for (auto const &sample : s->samples) {
                append(sample.x);
                append(sample.force);
                out.push_back(sample.mass);
                out.push_back(sample.potential);
            }
        }
        return out;
    }

    // The gravity solver finishes the global binding sum on site zero.
    // For this unit cube the integrated and volume-averaged energies agree.
    auto budget() const {
        auto const &g = state.gas();
        auto const gas = g.totals();
        std::vector<double> row(gas.begin(), gas.end());
        row.resize(8);
        for (std::size_t p = 0; p < g.size(); ++p)
            if (g.owns(p))
                for (double e : state.radiation(p)) row[5] += e / (width * width * width);
        particles([&](std::size_t, Particle const &b) {
            row[6] += b.mass;
            for (int k = 0; k < 3; ++k) {
                double const v = b.momentum[k];
                row[k] += b.mass * v;
                row[7] += .5 * b.mass * v * v;
            }
        });
        auto const rows = d::gatherRows(std::move(row));
        std::array<double, 8> total{};
        if (!d::rank()) {
            for (auto const &r : rows)
                for (std::size_t i = 0; i < total.size(); ++i) total[i] += r[i];
            total[4] += total[5] + total[7] + field->potentialEnergy();
        }
        return total;
    }

    void checkOwners(bool crossed) const {
        auto const &g = state.gas();
        std::array<bool, count> seen{};
        bool ok = true;
        particles([&](std::size_t id, Particle const &b) {
            if (id >= count || seen[id]) {
                ok = false;
                return;
            }
            seen[id] = true;
            auto const initial = seed(id);
            ok &= b.mass == initial.mass && g.owns(d::particlePatch(g, 1., b.position)) &&
                ((b.position[2] < .5) != (initial.position[2] < .5)) == crossed;
        });
        for (std::size_t id = 0; id < count; ++id) {
            auto const origin = d::particlePatch(g, 1., seed(id).position);
            ok &= seen[id] == (g.owns(origin) != (crossed && d::sites() == 2));
        }
        require(ok, "Wrong particle ID, mass, drift or owner");
    }
};

struct Outcome {
    double stop, binding;
    std::vector<double> data;
};

// Check the accepted path independently of the rejection and rollback code.
// The clean run uses the same two physical endpoints on a fresh hierarchy.
Outcome exercise(bool inject, double stop) {
    Case test;
    auto const initial = test.budget();
    double const binding = test.field->potentialEnergy();
    Trial first;
    test.advance(firstEnd, true, first);
    require(first.dt == firstEnd && first.radiation.dt == firstEnd &&
        test.state.time() == firstEnd && test.state.steps() == 1 && !first.migrations &&
        first.before == binding, "First accepted interval");
    test.checkOwners(false);

    auto const migrants = d::sites() == 1 ? 0 : count / 2;
    if (inject) {
        auto const prior = test.snapshot();
        // The wire representation in snapshot() rounds these sums to double.
        auto const native = d::resident ? d::resident->moments : gravity::KickMoments{};
        if (d::sites() == 2) {
            bool mismatch = false;
            Trial skewed;
            try {
                test.advance(d::rank() ? .5 : 1., true, skewed);
            } catch (std::runtime_error const &error) {
                mismatch = std::string_view(error.what()) == "Inconsistent owner clocks";
            }
            require(mismatch && !skewed.dt && prior == test.snapshot(),
                "Mismatched endpoints reached gravity");
        }
        Trial failed;
        bool const veto = d::rank() + 1 == d::sites();
        bool rejected = false;
        try {
            test.advance(1., !veto, failed);
        } catch (std::runtime_error const &error) {
            rejected = std::string_view(error.what()) == (veto ?
                "FLD gas interval rejected" : "Peer rejected the FLD gas interval");
        }
        require(rejected && !test.field && failed.target == firstEnd + failed.limit &&
            failed.target < 1. && failed.before == first.after &&
            failed.migrations == migrants && failed.dt > 0 && failed.dt <= failed.limit &&
            (d::rank() || std::abs(failed.after - failed.before) > 1.e-12),
            "Missing late FLD veto after completed gravity and migration");
        require(prior == test.snapshot(), "Rollback changed fields, clocks, particles or counters");
        if (auto const *s = d::resident) {
            auto const &m = s->moments;
            require(m.packed == native.packed && m.mass == native.mass &&
                m.force == native.force && m.torque == native.torque &&
                m.geometry.first == native.geometry.first && m.geometry.second == native.geometry.second &&
                s->count == count && s->cold == count, "Native particle moments or counts changed");
        }
        test.checkOwners(false);

        // Rebuild derived caches on retry. Count this recovery solve separately
        // from accepted work so the clean trajectory has identical counters.
        auto const accepted = test.stats;
        test.prepare();
        auto const recoveryBytes = test.stats.gravityBytes - accepted.gravityBytes;
        test.stats = accepted;
        require(std::abs(test.field->potentialEnergy() - first.after) < 1.e-12 &&
            (d::sites() == 1 || recoveryBytes > 0), "Recovered gravity binding");
        if (!d::rank())
            std::printf("rollback=exact veto_owner=%zu rejected_dt=%a rejected_migrations=%zu "
                        "accepted_binding=%a rebuilt_binding=%a recovery_bytes_root=%zu\n",
                d::sites() - 1, failed.dt, failed.migrations * d::sites(), first.after,
                test.field->potentialEnergy(), recoveryBytes);
        stop = firstEnd + .5 * failed.dt;
        require(stop > firstEnd && stop < firstEnd + failed.dt, "Expected a shorter retry");
    }

    Trial last;
    test.advance(stop, true, last);
    auto const &r = test.stats;
    require(last.target == stop && last.dt == stop - firstEnd && last.radiation.dt == last.dt &&
        last.migrations == migrants && r.particleMigrations == migrants &&
        std::abs(test.state.gas().state(test.probe)[0][0][0] - last.momentum) > 1.e-12 &&
        std::abs(last.before - first.after) < 1.e-12 &&
        r.time == stop && test.state.time() == stop && r.cycles == 2 && test.state.steps() == 2 &&
        r.fineSteps == 2 && r.updates == 2 * width * width * width &&
        (d::sites() == 1 || (r.gravityBytes && r.gravityPackets && last.radiation.faceBytes &&
            last.radiation.haloBytes && (d::rank() == 0 || r.remoteParticleSteps))),
        "Accepted interval, traffic or work counters");
    test.checkOwners(true);
    auto const final = test.budget();
    bool ok = true;
    if (!d::rank()) {
        for (int i = 0; i < 4; ++i) ok &= std::abs(final[i] - initial[i]) < 1.e-12;
        ok &= std::abs(final[6] - initial[6]) < 1.e-15 &&
            std::abs(final[4] - initial[4]) < 2.e-11 &&
            std::abs(final[5] - initial[5]) > 1.e-10 &&
            std::abs(last.after - binding) > 1.e-12;
        std::printf("fld_cosmology sites=%zu veto=%d dt=%.17g binding=%.17g "
                    "energy_error=%.9g radiation_change=%.9g migrations=%zu\n",
            d::sites(), int(inject), last.dt, last.after, final[4] - initial[4],
            final[5] - initial[5], migrants * d::sites());
    }
    require(ok, "Gas, radiation, particle and gravity budget");
    return {stop, last.after, test.snapshot()};
}

void check() {
    auto const *expected = std::getenv("OCTOII_TEST_SITES");
    require(!d::resident && (d::sites() == 1 || d::sites() == 2) &&
        (!expected || std::size_t(std::atoi(expected)) == d::sites()), "Expected one or two HPX sites");
    globalOptions.amr.ratio = 2;
    globalOptions.amr.levels = 0;
    globalOptions.amr.parallel = false;
    globalOptions.amr.partition = AmrPartition::level;

    // This remainder rounds to 1. Grid::stepEndTime snaps to the requested
    // endpoint while start + dt rounds down. Reject before FLD can publish.
    constexpr double start = 0x1p-53, end = 0x1.0000000000001p0;
    require(!exactInterval(start, end, 2., end - start) &&
        !exactInterval(0., 1., .25, .5) && exactInterval(.25, 1., .25, .125),
        "Clock rounding or cap guard");
    std::optional<Store> store;
    if (d::sites() == 2) store.emplace();
    auto const retry = exercise(true, 0.);
    auto const clean = exercise(false, retry.stop);
    double maxError = 0.;
    bool same = retry.data.size() == clean.data.size() &&
        std::abs(retry.binding - clean.binding) < 1.e-12;
    for (std::size_t i = 0; same && i < retry.data.size(); ++i) {
        double const error = std::abs(retry.data[i] - clean.data[i]);
        same = error < 2.e-11;
        maxError = std::max(maxError, error);
    }
    auto const errors = d::maximum({double(!same), maxError, 0., 0.});
    if (errors[0]) throw std::runtime_error("Reduced retry differs from the clean accepted trajectory");
    if (!d::rank())
        std::printf("clean_retry=pass start=%a stop=%a max_error=%.17g binding_error=%.17g\n",
            firstEnd, retry.stop, errors[1], std::abs(retry.binding - clean.binding));
}

int run(int, char **) {
    int status = 0;
    try {
        check();
    } catch (std::exception const &e) {
        std::fprintf(stderr, "fld_cosmology owner %zu failed: %s\n", d::rank(), e.what());
        status = 1;
    }
    auto const result = d::maximum({double(status), 0., 0., 0.});
    if (!d::rank()) hpx::finalize();
    return int(result[0]);
}

}    // namespace

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.run_hpx_main!=1", "hpx.stacks.small_size=1048576"};
    return hpx::init(run, argc, argv, params);
}
