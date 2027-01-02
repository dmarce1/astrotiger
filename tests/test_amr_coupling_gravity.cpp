// Independent serial composition and conservation checks for an accepted
// Euler-Poisson interval on displaced gas and gray radiation hierarchies.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/collectives/channel_communicator.hpp>
#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>
#include <hpx/serialization/array.hpp>

#include "amr_apex.hpp"
#include "amr_coupled_io.hpp"
#include "amr_coupling_gravity.hpp"
#include "amr_partition.hpp"
#include "constants.hpp"
#include "options.hpp"

namespace {

namespace channels = hpx::collectives;
namespace d = amr::distributed;
namespace c = amr::coupling;
using Gas = amr::Hydro3D;
using Light = amr::M1Mesh;
using Particle = dark_matter::Particle;
using Point = amr::PointD<3>;
constexpr auto tree = amr::LayoutMode::octree;
constexpr auto method = amr::TimeStepping::synchronized;
constexpr d::MeshStamp g{51, 1}, l{52, 2};
constexpr double ratio = 2., end = .048;
constexpr int width = 8;

struct Checks {
    int errors = 0;
    void require(bool ok, char const *what) {
        if (!ok && ++errors <= 8)
            std::fprintf(stderr, "M1 gravity site %zu failed %s\n", d::rank(), what);
    }
};

// Exercise ParticleBatch's resident, contiguous ID reduction. The driver
// store lives in src/amr_resident.cpp. Use its two-owner ordered fold here
// without linking the application or copying particles to the console.
struct TestStore final : d::ParticleStore {
    struct Partial {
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
        "/octoII/test/coupledGravity/ordered/", channels::num_sites_arg{d::sites()},
        channels::this_site_arg{d::rank()}).get();

    TestStore() {
        if (d::resident || d::sites() != 2) throw std::logic_error("Expected two free owners");
        d::resident = this;
    }
    ~TestStore() override { d::resident = nullptr; }

    d::GravityBuffers transfer(d::GravityBuffers) const override {
        throw std::logic_error("Two owners use the direct pair exchange");
    }

    void fold(gravity::KickMoments gas, d::Result &traffic) override {
        bool const missing = std::any_of(samples.begin(), samples.end(),
            [](Sample const &sample) { return !(sample.mass > 0); });
        if (d::maximum({double(missing), 0., 0., 0.})[0])
            throw std::runtime_error("Missing resident particle ID");
        auto const peer = channels::that_site_arg{1 - d::rank()};
        auto const tag = channels::tag_arg{0};
        Partial row{gas};
        if (d::rank()) row = channels::get<Partial>(chain, peer, tag).get();
        for (auto const &s : samples) {
            row.gas.add(s.x, s.mass, s.force);
            row.energy += dark_matter::detail::bindingEnergy(s.mass, s.potential);
        }
        channels::set(chain, peer, std::move(row), tag).get();
        if (!d::rank()) {
            row = channels::get<Partial>(chain, peer, tag).get();
            moments = row.gas;
            potential = row.energy;
        }
        traffic.gravityBytes += 16 * sizeof(long double) + sizeof(double);
        ++traffic.gravityPackets;
    }
};

struct Budget {
    // Total momentum, gas mass, total energy, radiation momentum and
    // energy, followed by particle mass, count and kinetic energy.
    std::array<double, 12> value{};
};

Budget budget(Gas const &gas, Light const &light, std::span<Particle const> particles,
    std::span<d::Body const> owned) {
    Budget result;
    auto &u = result.value;
    auto const totals = gas.totals();
    double const speed = getCodeConstants().c;
    std::copy(totals.begin(), totals.end(), u.begin());
    for (std::size_t p = 0; p < light.size(); ++p) {
        if (!light.owns(p)) continue;
        double const h = 1. / (light.baseWidth() * amr::refinementPower(light.region(p).level));
        double const weight = ratio * h * h * h;
        for (auto const &s : light.state(p)) {
            for (int axis = 0; axis < 3; ++axis)
                u[5 + axis] += weight * s[axis] / speed;
            u[8] += weight * s[3];
        }
    }
    for (int axis = 0; axis < 3; ++axis) u[axis] += u[5 + axis];
    u[4] += u[8];
    auto const add = [&](Particle const &particle) {
        u[9] += particle.mass;
        ++u[10];
        for (int axis = 0; axis < 3; ++axis) {
            double const p = particle.momentum[axis];
            u[axis] += particle.mass * p;
            u[11] += .5 * particle.mass * p * p;
        }
    };
    if (d::sites() == 1) {
        for (auto const &p : particles) add(p);
    } else {
        for (auto const &b : owned) add(b.particle);
    }
    u[4] += u[11];
    if (d::sites() > 1) {
        std::vector<std::vector<double>> out(d::sites());
        if (d::rank()) out.front().assign(u.begin(), u.end());
        for (auto const &v : d::exchange(std::move(out)))
            for (std::size_t i = 0; i < v.size(); ++i) u[i] += v[i];
    }
    return result;
}

double discrepancy(Gas const &gas, Light const &light, Gas const &reference,
    Light const &radiation, std::span<Particle const> particles, std::span<d::Body const> owned,
    std::span<Particle const> expected) {
    double error = 0;
    auto const diff = [&](double a, double b) {
        if (!std::isfinite(a) || !std::isfinite(b)) error = 1;
        error = std::max(error, std::abs(a - b));
    };
    for (std::size_t p = 0; p < gas.size(); ++p) {
        if (!gas.owns(p)) continue;
        for (int f = 0; f < 6; ++f) {
            auto const &a = gas.state(p)[f];
            auto const &b = reference.state(p)[f];
            for (std::size_t m = 0; m < a.size(); ++m)
                for (std::size_t i = 0; i < a[m].size(); ++i) diff(a[m][i], b[m][i]);
        }
    }
    for (std::size_t p = 0; p < light.size(); ++p) {
        if (!light.owns(p)) continue;
        for (std::size_t i = 0; i < light.state(p).size(); ++i)
            for (int f = 0; f < 4; ++f) diff(light.state(p)[i][f], radiation.state(p)[i][f]);
    }
    auto const body = [&](std::size_t id, Particle const &a) {
        if (id >= expected.size()) {
            error = 1;
            return;
        }
        auto const &b = expected[id];
        diff(a.mass, b.mass);
        for (int i = 0; i < 3; ++i) {
            diff(a.position[i], b.position[i]);
            diff(a.momentum[i], b.momentum[i]);
        }
    };
    if (d::sites() == 1) {
        if (particles.size() != expected.size()) error = 1;
        for (std::size_t i = 0; i < particles.size(); ++i) body(i, particles[i]);
    } else {
        // Require every expected ID exactly once at its actual owner,
        // including immediately after a rejected migrating step.
        std::size_t next = 0;
        for (std::size_t id = 0; id < expected.size(); ++id) {
            if (!gas.owns(d::particlePatch(gas, 1., expected[id].position))) continue;
            if (next == owned.size() || owned[next].id != id) {
                error = 1;
                break;
            }
            auto const &p = owned[next++].particle;
            if (!gas.owns(d::particlePatch(gas, 1., p.position))) error = 1;
            body(id, p);
        }
        if (next != owned.size()) error = 1;
    }
    return d::maximum({error, 0, 0, 0})[0];
}

void run(Checks &checks, d::CouplingLinks const &links, bool force, bool mixed, bool exchange) {
    // Use a small complete serial oracle in this test only.
    Gas reference(width, 1, tree, 2);
    reference.initialize([](auto const &x) {
        Gas::State u;
        double const rho = x[0] > .125 && x[0] < .375 && x[1] > .375 && x[1] < .625 &&
            x[2] > .375 && x[2] < .625 ? 1.25 : 1.;
        u.setDensity(rho);
        u.setMomentum({.0001, -.000025, .00005});
        u.setEnergy(.009 + .002 * x[0]);
        u.setTau(u.entropyTracer(u.getEnergy()));
        return u;
    });
    Light radiation(width, 1, tree, 2);
    radiation.initialize([](Point x) {
        return RadiationState<double>({1.e-5, 2.e-5, 3.e-5,
            x == Point{6, 4, 4} ? 2.e-4 : 1.e-4 + 1.e-7 * (x[1] + 3 * x[2])});
    });
    checks.require(reference.adapt(.1), "gas refinement");
    checks.require(radiation.adapt(.1), "radiation refinement");
    auto owners = d::partition(reference.layout(), 1, d::sites(), false, AmrPartition::level);
    // Symmetric Morton cuts split both meshes at the same z face. Rotate
    // gas ranks to require remote projections in both refinement directions.
    if (d::sites() > 1)
        for (auto &owner : owners) owner = (owner + 1) % d::sites();
    Gas gas(width, 1, reference.layout(), std::move(owners), {}, {}, true);
    Light light(width, 1, tree, 2, radiation.layout(), false);
    for (std::size_t p = 0; p < gas.size(); ++p)
        if (gas.owns(p)) gas.state(p) = reference.state(p);
    for (std::size_t p = 0; p < light.size(); ++p)
        if (light.owns(p)) light.state(p) = radiation.state(p);

    std::vector<Particle> expected;
    if (mixed) {
        // Cross Morton planes in both directions during the first drift.
        for (double x : {.25, .75})
            for (double y : {.25, .75})
                for (double z : {.49999, .50001})
                    expected.push_back({{x, y, z}, {.01, .02, z < .5 ? .16 : -.16}, .001});
    }
    auto local = d::sites() == 1 ? expected : std::vector<Particle>{};
    std::vector<d::Body> empty;
    auto &owned = d::resident ? d::resident->bodies : empty;
    if (d::resident) {
        d::resident->count = d::resident->cold = expected.size();
        owned.clear();
        d::resident->samples.clear();
        d::resident->moments = {};
        d::resident->potential = 0.;
        for (std::size_t i = 0; i < expected.size(); ++i)
            if (gas.owns(d::particlePatch(gas, 1., expected[i].position)))
                owned.push_back({i, expected[i]});
        checks.require(!owned.empty() && owned.size() < expected.size() && local.empty(),
            "split particle owners without a console copy");
    }
    c::GravityMatter matter{local, d::resident};
    c::GravityPhysics const physics{force ? .1 : 0., amr::coupledMu(Gas::State::kGamma), ratio,
        exchange ? amr::coupledOpacity : Opacities{0, 0, 0}};
    c::GravityCycle candidate(gas, g, light, l, links, physics, matter);
    c::GravityClock clock;
    auto const initial = budget(gas, light, local, owned);
    auto const error = [&] { return discrepancy(gas, light, reference, radiation, local, owned, expected); };
    auto const counters = [&] {
        auto const &r = candidate.traffic();
        return std::array{r.gravityBytes, r.gravityPackets, r.poissonCells, r.poissonCycles,
            r.poissonBytes, r.poissonPackets, r.particleMigrations, r.remoteParticleSteps};
    };
    bool const last = d::rank() + 1 == d::sites();
    auto const reject = [&](c::GravityClock probe, d::MeshStamp gasStamp, d::MeshStamp lightStamp,
                            bool late, char const *what) {
        auto const before = probe;
        auto const traffic = counters();
        using Samples = std::vector<d::ParticleStore::Sample>;
        auto const samples = d::resident ? d::resident->samples : Samples{};
        auto const moments = d::resident ? d::resident->moments : gravity::KickMoments{};
        double const potential = d::resident ? d::resident->potential : 0.;
        bool vetoed = false, reviewed = false;
        try {
            candidate.advance(probe, end, gasStamp, lightStamp, [&](c::GravityInterval const &trial) {
                reviewed = true;
                checks.require(trial.dt > 0 && trial.cycles > 0, "completed rejected interval");
                if (last) throw std::runtime_error("Late owner veto");
            });
        } catch (std::exception const &) {
            vetoed = true;
        }
        checks.require(vetoed && reviewed == late, what);
        if (auto const *store = d::resident) {
            auto const &m = store->moments;
            checks.require(store->potential == potential && moments.mass == m.mass &&
                moments.force == m.force && moments.torque == m.torque &&
                moments.geometry.first == m.geometry.first && moments.geometry.second == m.geometry.second,
                "accepted particle moments after veto");
            checks.require(std::equal(samples.begin(), samples.end(), store->samples.begin(),
                store->samples.end(), [](auto const &a, auto const &b) {
                    return a.mass == b.mass && a.x == b.x && a.force == b.force && a.potential == b.potential;
                }), "accepted binding samples after veto");
        }
        double const restored = error();
        checks.require(probe.steps == before.steps && probe.cycles == before.cycles &&
            probe.time == before.time && counters() == traffic && restored == 0.,
            "pre-step state, counters and clock after veto");
    };
    if (mixed && exchange) {
        auto stale = g;
        if (last) ++stale.revision;
        reject(clock, stale, l, false, "stale gas stamp");
        stale = l;
        if (last) ++stale.revision;
        reject(clock, g, stale, false, "stale light stamp");
        reject({0., 0, std::numeric_limits<int>::max()}, g, l, false, "exhausted M1 counter");
        if (d::sites() > 1) {
            // Both clocks are individually valid. Only the shared vote can reject them.
            c::GravityClock probe{.001, 1, 2};
            if (last) ++probe.steps;
            reject(probe, g, l, false, "mismatched gas steps");
            probe.steps = 1;
            if (last) ++probe.cycles;
            reject(probe, g, l, false, "mismatched M1 cycles");
        }
        reject(clock, g, l, true, "initial late owner veto");
    }

    std::optional<amr::PeriodicGravity<Gas>> gravity;
    if (force) gravity.emplace(reference, 1., physics.constant, std::span<Particle>(expected));
    amr::RadiationHydro<Gas> native(reference, radiation, physics.mu, physics.opacity, ratio);
    double const binding = force ? gravity->potentialEnergy() : 0.;
    std::size_t cycles = 0, steps = 0;
    double maxError = 0, time = 0;
    d::CouplingTraffic traffic{};
    while (time < end) {
        bool const retry = steps == 1 && mixed && exchange;
        double const acceptedBinding = retry && force ? gravity->potentialEnergy() : 0.;
        if (retry) {
            if (d::sites() > 1)
                checks.require(candidate.traffic().particleMigrations > 0, "migration before veto");
            reject(clock, g, l, true, "late owner veto after first accepted drift");
        }
        auto const beforeCycles = cycles;
        double dt;
        if (force) {
            dt = gravity->advance(time, end, method);
            double elapsed = 0;
            while (elapsed < dt) {
                double const sub = radiation.advance(dt - elapsed, method, 0., ratio, false,
                    [](auto const &u) {
                        if (!u.sanityCheck()) throw std::runtime_error("Serial M1 moment");
                    }, elapsed, 1.);
                native.exchange(sub);
                elapsed += sub;
                ++cycles;
            }
        } else {
            dt = native.advance(time, end, method);
            cycles += native.lastRadiationCycles();
        }
        time = Gas::Grid::stepEndTime(time, dt, end);
        ++steps;
        auto const result = candidate.advance(clock, end, g, l);
        traffic.bytes += result.exchange.bytes;
        traffic.packets += result.exchange.packets;
        traffic.gasFiner += result.exchange.gasFiner;
        traffic.lightFiner += result.exchange.lightFiner;
        checks.require(std::abs(result.dt - dt) < 1.e-13 && clock.steps == steps &&
            clock.cycles == cycles && result.cycles == cycles - beforeCycles &&
            std::abs(clock.time - time) < 1.e-13, "single accepted clock");
        if (!d::rank() && force) {
            checks.require(std::abs(result.bindingAfter - gravity->potentialEnergy()) < 1.e-12,
                "binding after gravity");
            if (steps == 1)
                checks.require(std::abs(result.bindingBefore - binding) < 1.e-12, "binding at start");
            if (retry)
                checks.require(std::abs(result.bindingBefore - acceptedBinding) < 1.e-12,
                    "rebuilt binding after post-migration veto");
        }
        maxError = std::max(maxError, error());
    }
    if (mixed && exchange)
        checks.require(steps >= 2 && cycles > steps, "accepted retry and M1 subcycling");
    auto const final = budget(gas, light, local, owned);
    auto const &stats = candidate.traffic();
    std::vector<std::vector<double>> counts(d::sites());
    counts.front() = {double(traffic.bytes), double(traffic.packets), double(traffic.gasFiner),
        double(traffic.lightFiner), double(stats.gravityBytes), double(stats.gravityPackets),
        double(stats.particleMigrations), double(stats.remoteParticleSteps)};
    std::array<std::size_t, 8> sums{};
    for (auto const &v : d::exchange(std::move(counts)))
        for (std::size_t j = 0; j < v.size(); ++j) sums[j] += std::size_t(v[j]);
    if (d::rank()) return;
    auto const &a = initial.value;
    auto const &b = final.value;
    double const work = force ? gravity->potentialEnergy() - binding : 0.;
    double const defect = (b[4] - a[4]) + work;
    double const recoil = b[5] - a[5];
    std::printf("M1-gravity sites=%zu force=%d dm=%d source=%d steps=%zu cycles=%zu "
                "error=%.9g recoil=%.9g work=%.9g energy_error=%.9g "
                "coupled=%zu/%zu finer=%zu/%zu gravity=%zu/%zu migrations=%zu remote_steps=%zu\n",
        d::sites(), int(force), int(mixed), int(exchange), steps, cycles, maxError, recoil,
        work, defect, sums[0], sums[1], sums[2], sums[3], sums[4], sums[5], sums[6], sums[7]);
    checks.require(maxError < 2.e-11, "all fields vs independent serial composition");
    checks.require(std::abs(defect) < 1.e-12, "total energy including binding");
    checks.require(std::abs(b[3] - a[3]) < 1.e-12 && std::abs(b[9] - a[9]) < 1.e-15 &&
        b[10] == expected.size(), "gas and dark matter mass and particle count");
    for (int axis = 0; axis < 3; ++axis)
        checks.require(std::abs(b[axis] - a[axis]) < 1.e-12, "combined momentum");
    if (exchange)
        checks.require(std::abs(recoil) > 1.e-10 && std::abs(b[8] - a[8]) > 1.e-10, "radiation work");
    else checks.require(std::abs(recoil) < 1.e-14 && !sums[0] && !sums[1], "uncoupled light");
    if (force) checks.require(std::abs(work) > 1.e-12, "time-dependent binding");
    else checks.require(!sums[4] && !sums[5], "zero-gravity limit");
    if (d::sites() > 1) {
        if (exchange) checks.require(sums[0] && sums[1] && sums[2] && sums[3], "remote mixed source");
        if (force) checks.require(sums[4] && sums[5], "remote gravity");
        if (mixed) checks.require(sums[6] && sums[7], "cross-owner particle work");
    }
}

}    // namespace

int checkCoupledGravity() {
    OCTOII_APEX_SCOPE(timer, "action.checkCoupledGravity_action");
    globalOptions.amr.parallel = false;
    globalOptions.amr.ratio = 2;
    globalOptions.amr.partition = AmrPartition::level;
    Checks checks;
    d::CouplingLinks links;
    run(checks, links, false, false, true);
    run(checks, links, true, false, true);
    std::optional<TestStore> store;
    if (d::sites() > 1) store.emplace();
    run(checks, links, true, true, false);
    run(checks, links, true, true, true);
    return checks.errors;
}

HPX_PLAIN_ACTION(checkCoupledGravity, checkCoupledGravity_action);

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init([](int, char **) {
        if (auto const *sites = std::getenv("OCTOII_TEST_SITES");
                sites && std::size_t(std::atoi(sites)) != d::sites()) {
            std::fprintf(stderr, "Incorrect number of HPX localities\n");
            hpx::finalize();
            return 1;
        }
        std::vector<hpx::future<int>> pending;
        for (auto const &peer : hpx::find_remote_localities())
            pending.push_back(hpx::async<checkCoupledGravity_action>(peer));
        int errors = checkCoupledGravity();
        for (auto &result : pending) errors += result.get();
        hpx::finalize();
        return errors ? 1 : 0;
    }, argc, argv, params);
}
