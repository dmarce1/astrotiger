// The test driver keeps a real instance across separate HPX calls. Only
// scalar diagnostics are returned between intervals. The final field
// comparison sends bounded slices of the serial oracle to the owners.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_exchange.hpp"
#include "amr_ownership.hpp"
#include "amr_partition.hpp"
#include "amr_workers.hpp"
#include "constants.hpp"
#include "fld_owners.hpp"
#include "multigroup.hpp"

namespace fixture {

namespace d = amr::distributed;
using Point = amr::PointD<3>;
using Token = d::MeshToken;
using Fields = std::vector<double>;
constexpr int width = 8;
constexpr double tolerance = 1.e-11;
constexpr double heat = .01, floorEnergy = 1.e-4;
d::OwnerSlot<fld::GrayOwner> active;

void require(bool ok, char const *message) {
    if (!ok) throw std::runtime_error(message);
}

fld::Layout geometry(int scenario) {
    auto &opts = globalOptions.amr;
    opts.ratio = scenario == 2 ? 3 : 2;
    // The active maximum can be below the configured partition cap.
    opts.levels = 2;
    opts.parallel = false;
    if (scenario == 3) return {{0, amr::Region<3>(width)}};
    auto const mode = scenario == 1 ? amr::LayoutMode::patch : amr::LayoutMode::octree;
    return amr::makeLayout<3>(width, {{Point{4, 4, 4}}}, mode, 2);
}

fld::GrayMedium medium(int scenario) {
    auto const c = getCodeConstants();
    double const temp = std::sqrt(std::sqrt(floorEnergy / c.aR));
    constexpr double gamma = 5. / 3;
    return {scenario == 0 ? 0. : 10., 30., 1.,
        temp * c.kB / ((gamma - 1.) * c.amu * heat), gamma, scenario == 1 ? 2. : 1.};
}

std::array<double, 2> pulse(int level, Point const &x) {
    double const n = width * amr::refinementPower(level);
    double r2 = 0;
    for (int i : x) {
        double const r = (i + .5) / n - .5;
        r2 += r * r;
    }
    return {floorEnergy * (1 + std::exp(-50 * r2)), heat};
}

struct Report {
    std::size_t cells = 0, steps = 0;
    long double energy = 0;
    double time = 0;
    fld::GrayBatch batch;

    void serialize(auto &ar, unsigned) {
        ar & cells & steps & energy & time & batch.updates & batch.materialSolves &
            batch.diffusion.cycles & batch.diffusion.relativeResidual &
            batch.haloBytes & batch.haloPackets;
    }
};

enum class Op { open, veto, run, close };

Report owner(Token key, Op op, int arg, double dt) {
    if (op == Op::close) {
        active.close(key);
        return {};
    }
    if (op == Op::open) {
        auto const layout = geometry(arg);
        active.open(key, std::make_unique<fld::GrayOwner>(layout, width, 1., medium(arg), pulse));
    }
    auto &state = active.get(key);
    Report reply;
    if (op == Op::veto) {
        auto const input = state.values();
        Fields const saved(input.begin(), input.end());
        auto const clock = state.time();
        bool rejected = false;
        try {
            state.advance(d::rank() + 1 == d::sites() ? -dt : dt, arg);
        } catch (std::invalid_argument const &) {
            rejected = true;
        }
        require(rejected && std::ranges::equal(saved, state.values()) && clock == state.time(),
            "bad owner interval was not rejected atomically");
    }
    if (op == Op::run) reply.batch = state.advance(dt, arg);
    reply.cells = state.cells();
    reply.steps = state.steps();
    reply.energy = state.localEnergy();
    reply.time = state.time();
    return reply;
}

std::array<double, 2> compare(Token key, std::size_t first, Fields const &expected) {
    auto const values = active.get(key).values();
    require(first <= values.size() && expected.size() <= values.size() - first,
        "incorrect FLD owner coverage");
    std::array<double, 2> peak{};
    for (std::size_t i = 0; i < expected.size(); ++i) {
        auto const x = values[first + i];
        require(x > 0. && std::isfinite(x), "invalid FLD output");
        peak[i % 2] = std::max(peak[i % 2], std::abs(x - expected[i]) / expected[i]);
    }
    return peak;
}

}    // namespace fixture

HPX_PLAIN_ACTION(fixture::owner, grayOwner_action);
HPX_PLAIN_ACTION(fixture::compare, compareGrayOwner_action);

namespace fixture {

auto dispatch(Token key, Op op, int arg = 0, double dt = 0.) {
    std::vector<hpx::future<Report>> futures;
    auto const &targets = d::workerTargets();
    for (std::size_t i = 1; i < targets.size(); ++i)
        futures.push_back(hpx::async<grayOwner_action>(targets[i], key, op, arg, dt));
    std::vector<Report> replies(targets.size());
    std::exception_ptr error;
    for (std::size_t i = 0; i < replies.size(); ++i) {
        try {
            replies[i] = i ? futures[i - 1].get() : owner(key, op, arg, dt);
        } catch (...) {
            if (!error) error = std::current_exception();
        }
    }
    if (error) std::rethrow_exception(error);
    return replies;
}

// Independent single-domain reference using the existing production
// row solve and stationary gray exchange, in global layout order.
struct Reference {
    using Exchange = radiation::MultigroupExchange<1>;
    fld::Composite rows;
    Fields values;
    fld::GrayMedium m;
    std::array<radiation::FrequencyGroup, 1> bands;
    Exchange source;
    double time = 0, residual = 0;
    std::size_t iterations = 0;
    long double initial = 0;

    Reference(fld::Layout const &layout, fld::GrayMedium material)
      : rows(layout, width, 1., false), m(material),
        bands{{{std::numeric_limits<double>::infinity(), m.absorption, m.scattering}}},
        source(bands, radiation::Redistribution::none) {
        for (auto const &[level, box] : layout) {
            long double const n = width * amr::refinementPower(level);
            auto const offset = values.size();
            values.resize(offset + 2 * box.volume());
            forEach(box, [&](Point x) {
                auto const u = pulse(level, x);
                values[offset + 2 * box.flatten(x)] = u[0];
                values[offset + 2 * box.flatten(x) + 1] = u[1];
                initial += (u[1] + static_cast<long double>(m.lightRatio) * u[0]) / (n * n * n);
            });
        }
    }

    void advance(double dt) {
        std::array const chi{bands[0].extinction()};
        auto const result = rows.advance(values, chi, getCodeConstants().c * dt / m.lightRatio);
        iterations += result.cycles;
        residual = std::max(residual, result.relativeResidual);
        if (m.absorption > 0) {
            for (std::size_t i = 0; i < values.size(); i += 2) {
                std::array<Exchange::Moments, 1> state{{{values[i], 0., 0., 0.}}};
                Exchange::Gas gas{0., 0., 0., values[i + 1]};
                source.solve(state, gas, m.density, m.molecularWeight, m.gamma, dt, m.lightRatio);
                values[i] = state[0][0];
                values[i + 1] = gas[3];
            }
        }
        time += dt;
    }
};

void check(int scenario) {
    auto const key = d::nextMeshToken();
    auto reports = dispatch(key, Op::open, scenario);
    auto const layout = geometry(scenario);
    auto const peers = d::partition<3>(layout, getOptions().amr.levels, d::sites(), false);
    auto const m = medium(scenario);
    Reference reference(layout, m);
    double const dt = .5 / (width * amr::refinementPower(scenario == 3 ? 0 : 1)) *
        m.lightRatio / getCodeConstants().c;
    std::size_t edges = 0;
    for (auto const &[a, b, axis, half] : amr::ExchangePlanD<3>(layout, width).interfaces)
        if (peers[a.patch] != peers[b.patch] && layout[a.patch].level != layout[b.patch].level)
            ++edges;

    std::size_t steps = 0, remote = 0, remoteSolves = 0, bytes = 0, packets = 0, cycles = 0;
    double residual = 0;
    long double energyError = 0;
    auto inspect = [&](int n) {
        std::size_t cells = 0;
        long double energy = 0;
        auto const &front = reports.front().batch.diffusion;
        cycles += front.cycles;
        residual = std::max(residual, front.relativeResidual);
        for (std::size_t i = 0; i < reports.size(); ++i) {
            auto const &result = reports[i];
            auto const &batch = result.batch;
            require(result.steps == steps && result.time == reference.time, "wrong FLD clock");
            require(batch.diffusion.relativeResidual == front.relativeResidual &&
                    batch.diffusion.cycles == front.cycles, "inconsistent FLD defect");
            require(batch.updates == result.cells * n &&
                    batch.materialSolves == (m.absorption > 0 ? batch.updates : 0),
                "incorrect local FLD work");
            cells += result.cells;
            energy += result.energy;
            bytes += batch.haloBytes;
            packets += batch.haloPackets;
            if (i) {
                remote += batch.updates;
                remoteSolves += batch.materialSolves;
            }
        }
        require(cells * 2 == reference.values.size(), "FLD duplicate or missing rows");
        long double const err = std::abs((energy - reference.initial) / reference.initial);
        require(err <= 1.e-10L, "FLD volume-weighted heat plus radiation drift");
        energyError = std::max(energyError, err);
    };
    inspect(0);
    for (int n : {2, 3}) {
        if (steps) {
            reports = dispatch(key, Op::veto, n, dt);
            inspect(0);
        }
        reports = dispatch(key, Op::run, n, dt);
        for (int i = 0; i < n; ++i) reference.advance(dt);
        steps += n;
        inspect(n);
    }

    std::array<double, 2> errors{};
    std::vector<std::size_t> cursor(reports.size());
    std::size_t offset = 0;
    for (std::size_t p = 0; p < layout.size(); ++p) {
        auto const peer = peers[p];
        auto const end = offset + 2 * layout[p].box.volume();
        while (offset < end) {
            auto const count = std::min<std::size_t>(end - offset, 8192);
            Fields expected(reference.values.begin() + offset, reference.values.begin() + offset + count);
            auto const difference = peer ?
                hpx::async<compareGrayOwner_action>(
                    d::workerTargets()[peer], key, cursor[peer], std::move(expected)).get() :
                compare(key, cursor[peer], expected);
            for (int f = 0; f < 2; ++f) errors[f] = std::max(errors[f], difference[f]);
            cursor[peer] += count;
            offset += count;
        }
    }
    for (std::size_t i = 0; i < reports.size(); ++i)
        require(cursor[i] == 2 * reports[i].cells, "nonlocal FLD field");
    dispatch(key, Op::close);
    std::printf("gray_case=%d sites=%zu cells=%zu mixed_faces=%zu remote_updates=%zu "
                "remote_source=%zu halo_bytes=%zu halo_packets=%zu vcycles=%zu/%zu "
                "residual=%.4g/%.4g energy_error=%.4Lg field=%.4g heat=%.4g\n",
        scenario, d::sites(), offset / 2, edges, remote, remoteSolves, bytes, packets,
        cycles, reference.iterations, residual, reference.residual, energyError, errors[0], errors[1]);
    require(residual <= tolerance && reference.residual <= tolerance && cycles && reference.iterations,
        "failed gray FLD residual check");
    require(errors[0] < 1.e-9 && errors[1] < 1.e-9, "FLD differs from serial");
    if (d::sites() > 1 && scenario != 3) {
        require(remote && bytes && packets, "no cross-owner FLD work");
        if (m.absorption) require(remoteSolves, "no remote material solves");
        if (scenario != 1) require(edges, "missing remote mixed-level FLD face");
    } else require(!bytes && !packets, "unexpected FLD halo traffic");
}

}    // namespace fixture

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init([](int, char **) {
        int status = 0;
        try {
            if (auto const *count = std::getenv("OCTOII_TEST_SITES"))
                fixture::require(fixture::d::sites() == std::stoul(count), "wrong HPX locality count");
            for (int scenario = 0; scenario < 4; ++scenario) fixture::check(scenario);
        } catch (std::exception const &e) {
            std::fprintf(stderr, "Gray FLD pilot failed: %s\n", e.what());
            status = 1;
        }
        hpx::finalize();
        return status;
    }, argc, argv, params);
}
