// Only the fixed-mesh test collects a field, once after each case. The
// serial oracle uses the native composite transport and material solve.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <filesystem>
#include <fstream>
#include <functional>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <H5Cpp.h>
#include <hpx/hpx.hpp>
#include <hpx/hpx_init.hpp>
#include <hpx/serialization/array.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_collectives.hpp"
#include "amr_exchange.hpp"
#include "amr_partition.hpp"
#include "amr_ratio.hpp"
#include "amr_workers.hpp"
#include "constants.hpp"
#include "fld_group_owner.hpp"
#include "fld_group_owner_checkpoint.hpp"
#include "options.hpp"
#include "../src/radiation_spectrum.hpp"

namespace fixture {

namespace d = amr::distributed;
using Fields = std::vector<double>;
using Point = amr::PointD<3>;
using Exchange = radiation::MultigroupExchange<1>;
constexpr int width = 8, steps = 12;
constexpr double background = 1.e-4, heat = .01, gammaGas = 5. / 3;

// A global residual bound applies to each solve. Resolve individual faint
// cells tightly enough for the twelve-step pointwise comparison.
constexpr fld::Options controls{.tolerance = 1.e-13};

void require(bool condition, char const *message) {
    if (!condition) throw std::runtime_error(message);
}

bool identical(std::span<double const> a, std::span<double const> b) {
    return a.size() == b.size() && (a.empty() || !std::memcmp(a.data(), b.data(), a.size_bytes()));
}

fld::Layout geometry(int scenario) {
    auto &a = globalOptions.amr;
    a.distributed = true;
    a.parallel = false;
    a.subcycle = false;
    a.regridInterval = 0;
    a.levels = 2;
    a.blockSize = 2;
    a.layout = "octree";
    a.ratio = scenario == 1 ? 3 : 2;
    if (scenario == 3) return {{0, amr::Region<3>(width)}};
    return amr::makeLayout<3>(width, {{Point{4, 4, 4}}}, amr::LayoutMode::octree, 2);
}

struct Problem {
    int const id;
    fld::Layout const layout;
    double const temperature = std::sqrt(std::sqrt(background / getCodeConstants().aR));
    double const dt = .0025 / getCodeConstants().c;
    problems::Spectrum spectrum;

    explicit Problem(int scenario) : id(scenario), layout(geometry(id)) {
        Options::Radiation o;
        if (id == 1) {
            o.groupEdges = "1,3,6";
            o.absorption = "10,10,0,3";
            o.scattering = "0,5,30,12";
        } else if (id == 2) {
            o.groupEdges = "2";
            o.absorption = "0";
            o.scattering = "100,3";
        } else {
            o.groupEdges = "2,5";
            o.absorption = "1,10,40";
            o.scattering = "30,3,0";
        }
        spectrum = problems::Spectrum(o, temperature, background);
    }

    fld::GroupMedium medium() const {
        auto const c = getCodeConstants();
        double const mu = temperature * c.kB / ((gammaGas - 1) * c.amu * heat);
        return {spectrum.bands, 1., mu, gammaGas, id == 0 ? 2. : 1.};
    }

    void operator()(int level, Point const &x, std::span<double> cell) const {
        double r2 = 0.;
        for (int axis = 0; axis < 3; ++axis) {
            double const dx = (x[axis] + .5) / (width * amr::refinementPower(level)) - .5;
            r2 += dx * dx;
        }
        double const pulse = 1. + std::exp(-50. * r2);
        for (std::size_t g = 0; g < spectrum.fractions.size(); ++g)
            cell[g] = background * spectrum.fractions[g] * (id == 1 && g > 0 ? 1. : pulse);
        cell.back() = heat;
    }
};

struct Reply {
    Fields values;
    double initial = 0., final = 0., residual = 0.;
    std::size_t updates = 0, solves = 0, cycles = 0, bytes = 0, packets = 0, setup = 0;
    std::size_t rejectedBytes = 0, rejectedPackets = 0;
    bool ok = true;

    void serialize(auto &ar, unsigned) {
        ar & values & initial & final & residual & updates & solves & cycles & bytes & packets &
            setup & rejectedBytes & rejectedPackets & ok;
    }
};

bool rejected(auto &&operation) {
    try {
        operation();
        return false;
    } catch (std::exception const &) {
        return true;
    }
}

// Force genuine nonconvergence in band two, after native Composite has
// already updated the opaque first band. Retry with smaller travel.
bool lateDiffusionFailure(Problem const &p) {
    auto bands = p.spectrum.bands;
    bands[0].scattering = 1.e6;
    bands[1].scattering = 1.;
    auto medium = p.medium();
    medium.bands = bands;
    fld::Options options;
    options.maxCycles = 3;
    fld::GroupOwner owner(p.layout, width, 1., medium, std::cref(p), options);
    Fields baseline(owner.values().begin(), owner.values().end());
    Fields partial = baseline;
    fld::Composite native(p.layout, width, 1., true, options);
    Fields const extinction{1.e6, 1.};
    auto const speed = getCodeConstants().c;
    bool const failed = rejected([&] { native.advance(partial, extinction, speed * p.dt); });
    bool first = false, other = false;
    for (std::size_t i = 0; i < partial.size(); i += 3) {
        first |= partial[i] != baseline[i];
        other |= partial[i + 1] != baseline[i + 1] || partial[i + 2] != baseline[i + 2];
    }
    auto const updates = d::maximum({double(first), double(other), 0., 0.});
    bool const changed = updates[0] && !updates[1];
    bool const rolledBack = rejected([&] { owner.advance(p.dt, 1); }) &&
        identical(owner.values(), baseline) && !owner.steps() && owner.time() == 0.;
    double const retry = 1.e-6 / speed;
    native.advance(baseline, extinction, speed * retry);
    owner.advance(retry, 1);
    bool const matched = owner.steps() == 1 && identical(owner.values(), baseline);
    if (d::rank() == 0)
        std::printf("late_band failure=%d partial=%d rollback=%d retry=%d\n",
            int(failed), int(changed), int(rolledBack), int(matched));
    return failed && changed && rolledBack && matched;
}

Reply runLocal(int scenario) {
    Problem const p(scenario);
    bool const last = d::rank() + 1 == d::sites();
    auto const m = p.medium();
    Reply out;
    if (scenario == 0) {
        out.ok &= rejected([&] {
            fld::GroupOwner bad(p.layout, width, 1., m, [&](int l, Point const &x, auto row) {
                p(l, x, row);
                if (last) row.back() = 0.;
            });
        });
        if (d::sites() > 1) {
            auto bands = p.spectrum.bands;
            if (last) {
                ++bands[0].absorption;
                --bands[0].scattering;
            }
            auto wrong = m;
            wrong.bands = bands;
            out.ok &= rejected([&] { fld::GroupOwner bad(p.layout, width, 1., wrong, std::cref(p), controls); });
        }
    }
    if (scenario == 2) out.ok &= lateDiffusionFailure(p);
    double time;
    {
        fld::GroupOwner owner(p.layout, width, 1., m, std::cref(p), controls);
        out.initial = double(owner.localEnergy());
        auto const batch = owner.advance(p.dt, steps);
        out.final = double(owner.localEnergy());
        out.updates = batch.updates;
        out.solves = batch.materialSolves;
        out.cycles = batch.diffusion.cycles;
        out.residual = batch.diffusion.relativeResidual;
        out.setup = owner.setupBytes();
        out.bytes = batch.haloBytes;
        out.packets = batch.haloPackets;
        out.ok &= owner.steps() == steps && batch.updates == owner.cells() * steps &&
            owner.haloBytes() == out.bytes && owner.haloPackets() == out.packets;
        out.values.assign(owner.values().begin(), owner.values().end());
        time = owner.time();
    }
    fld::GroupOwner split(p.layout, width, 1., m, std::cref(p), controls);
    if (scenario == 0) {
        out.ok &= rejected([&] { split.advance(last ? -p.dt : p.dt, 1); });
        if (d::sites() > 1)
            out.ok &= rejected([&] { split.advance(p.dt, last ? 1 : 2); });
        out.ok &= !split.steps() && !split.haloBytes();
        Fields accepted;
        bool reviewed = false;
        out.ok &= rejected([&] {
            split.advance(p.dt, 3, [&](std::size_t step, double, auto trial) {
                if (step == 1) accepted.assign(trial.begin(), trial.end());
                if (step == 2) reviewed = true;
                return step != 2 || !last;
            });
        });
        out.ok &= reviewed && split.steps() == 1 && split.time() == p.dt &&
            identical(split.values(), accepted);
        split.advance(p.dt, 3);
    } else split.advance(p.dt, 4);
    split.advance(p.dt, steps - 4);
    out.ok &= identical(split.values(), out.values) && split.time() == time && split.steps() == steps;
    out.rejectedBytes = split.haloBytes() - out.bytes;
    out.rejectedPackets = split.haloPackets() - out.packets;
    if (scenario != 0) out.ok &= !out.rejectedBytes && !out.rejectedPackets;
    return out;
}

}    // namespace fixture

HPX_PLAIN_ACTION(fixture::runLocal, testGroupOwner_action);

namespace fixture {

Fields seed(fld::Layout const &layout, std::size_t stride, auto const &initial) {
    Fields field;
    for (auto const &[level, box] : layout) {
        auto const i = field.size();
        field.resize(i + box.volume() * stride);
        forEach(box, [&](Point const &x) {
            initial(level, x, std::span(field).subspan(i + box.flatten(x) * stride, stride));
        });
    }
    return field;
}

double advanceNative(Problem const &p, fld::Layout const &layout, Fields &field,
    double dt, int count, fld::Options options, bool distributed = false) {
    auto const m = p.medium();
    auto const stride = m.bands.size() + 1;
    Fields extinction;
    double worst = 0.;
    for (auto const &band : m.bands) extinction.push_back(band.extinction());
    fld::Composite solver(layout, width, 1., distributed, options);
    Exchange material(m.bands, radiation::Redistribution::none);
    std::vector<Exchange::Moments> radiation(m.bands.size());
    for (int step = 0; step < count; ++step) {
        auto const r = solver.advance(field, extinction, getCodeConstants().c * dt / m.lightRatio);
        require(r.relativeResidual <= options.tolerance, "native residual");
        worst = std::max(worst, r.relativeResidual);
        if (p.id == 2) continue;
        for (std::size_t i = 0; i < field.size(); i += stride) {
            for (std::size_t g = 0; g < radiation.size(); ++g)
                radiation[g] = {field[i + g], 0., 0., 0.};
            Exchange::Gas gas{0., 0., 0., field[i + stride - 1]};
            material.solve(radiation, gas, m.density, m.molecularWeight, m.gamma, dt, m.lightRatio);
            for (std::size_t g = 0; g < radiation.size(); ++g) field[i + g] = radiation[g][0];
            field[i + stride - 1] = gas[3];
        }
    }
    return worst;
}

Fields serial(Problem const &p) {
    auto field = seed(p.layout, p.spectrum.bands.size() + 1, p);
    advanceNative(p, p.layout, field, p.dt, steps, controls);
    return field;
}

void check(int scenario) {
    std::vector<hpx::future<Reply>> futures;
    auto const &targets = d::workerTargets();
    for (std::size_t i = 1; i < targets.size(); ++i)
        futures.push_back(hpx::async<testGroupOwner_action>(targets[i], scenario));
    std::vector<Reply> replies(d::sites());
    std::exception_ptr failure;
    for (std::size_t i = 0; i < replies.size(); ++i) {
        try {
            replies[i] = i ? futures[i - 1].get() : runLocal(scenario);
        } catch (...) {
            failure = std::current_exception();
        }
    }
    if (failure) std::rethrow_exception(failure);

    Problem const p(scenario);
    auto const m = p.medium();
    auto const ref = serial(p);
    std::size_t const stride = m.bands.size() + 1;
    auto const peers = d::partition<3>(p.layout, getOptions().amr.levels, d::sites(), false);
    std::size_t edges = 0;
    for (auto const &[a, b, axis, half] : amr::ExchangePlanD<3>(p.layout, width).interfaces)
        if (peers[a.patch] != peers[b.patch] && p.layout[a.patch].level != p.layout[b.patch].level)
            ++edges;
    std::size_t i = 0;
    std::vector<std::size_t> cursor(d::sites());
    double error = 0., gasError = 0., response = 0., invariant = 0.;
    long double referenceEnergy = 0.;
    for (std::size_t patch = 0; patch < p.layout.size(); ++patch) {
        auto const &[level, box] = p.layout[patch];
        long double const h = 1.L / (width * amr::refinementPower(level));
        auto const peer = peers[patch];
        auto const &values = replies[peer].values;
        for (std::size_t j = 0; j < std::size_t(box.volume()); ++j) {
            for (std::size_t g = 0; g < stride; ++g, ++i) {
                bool const gas = g == stride - 1;
                double const v = values.at(cursor[peer]++);
                require(std::isfinite(v) && v >= 0. && (!gas || v > 0.), "invalid material or radiation");
                double const diff = std::abs(v - ref[i]);
                auto &peak = gas ? gasError : error;
                peak = std::max(peak, diff / std::max(ref[i], 1.e-16));
                referenceEnergy += ref[i] * h * h * h * (gas ? 1. : m.lightRatio);
                if (scenario == 1 && g == 1)
                    response = std::max(response, std::abs(v - background * p.spectrum.fractions[g]));
                if (scenario == 1 && g == 2)
                    invariant = std::max(invariant, std::abs(v - background * p.spectrum.fractions[g]));
                if (scenario == 2 && gas) require(v == heat, "pure scattering changed heat");
            }
        }
    }
    std::size_t remote = 0, remoteSolves = 0, updates = 0, solves = 0, bytes = 0, packets = 0;
    std::size_t retryBytes = 0, retryPackets = 0, testBytes = 0;
    double before = 0., after = 0., residual = 0.;
    for (std::size_t site = 0; site < d::sites(); ++site) {
        auto const &r = replies[site];
        require(r.ok && r.values.size() == cursor[site], "rollback, retry or ownership mismatch");
        require(r.setup == replies[0].setup && bool(r.setup) == (d::sites() > 1), "setup payload");
        require(r.cycles && r.residual <= controls.tolerance, "distributed residual");
        before += r.initial;
        after += r.final;
        residual = std::max(residual, r.residual);
        updates += r.updates;
        solves += r.solves;
        bytes += r.bytes;
        packets += r.packets;
        retryBytes += r.rejectedBytes;
        retryPackets += r.rejectedPackets;
        if (site) {
            testBytes += r.values.size() * sizeof(double);
            remote += r.updates;
            remoteSolves += r.solves;
        }
    }
    double const drift = std::abs(after - before) / before;
    std::printf("groups_case=%d sites=%zu bands=%zu cells=%zu mixed=%zu cycles=%zu remote=%zu "
        "remote_solves=%zu setup_per_site=%zu halo=%zu/%zu veto=%zu/%zu test_gather=%zu "
        "residual=%.6g radiation=%.6g heat=%.6g drift=%.6g response=%.6g\n", scenario,
        d::sites(), stride - 1, ref.size() / stride, edges, replies[0].cycles, remote, remoteSolves,
        replies[0].setup, bytes, packets, retryBytes, retryPackets, testBytes, residual, error,
        gasError, drift, response);
    require(updates == ref.size() / stride * steps && solves == (scenario == 2 ? 0 : updates),
        "wrong number of material solves");
    require(error <= 5.e-10 && gasError <= 5.e-10, "serial field mismatch");
    require(drift <= 1.e-10 && std::abs(after - referenceEnergy) <= 1.e-10 * before, "energy defect");
    if (scenario == 1) require(response > 1.e-14 && invariant < 1.e-16, "shared material response");
    if (d::sites() > 1 && scenario != 3) {
        require(edges && remote && bytes && packets, "no distributed mixed-level work");
        if (scenario != 2) require(remoteSolves, "no remote material solves");
        if (!scenario) require(retryBytes && retryPackets, "no rejected halo traffic");
    } else require(!bytes && !packets && !retryBytes && !retryPackets, "unexpected halo traffic");
}

}    // namespace fixture

#include "test_fld_group_owner_adapt.ipp"
#include "test_fld_group_owner_spike.ipp"
#include "test_fld_group_owner_checkpoint.ipp"
#include "test_fld_group_owner_evolve.ipp"
#include "test_fld_group_owner_accuracy.ipp"
#include "test_fld_group_owner_wall.ipp"
#include "test_fld_group_owner_chain.ipp"

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init([](int, char **) {
        int status = 0;
        try {
            if (auto const *count = std::getenv("OCTOII_TEST_SITES"))
                fixture::require(fixture::d::sites() == std::stoul(count), "wrong HPX locality count");
            if (auto const *mode = std::getenv("OCTOII_GROUP_CHAIN")) {
                fixture::chainTests(mode);
                return hpx::finalize();
            }
            if (auto const *mode = std::getenv("OCTOII_GROUP_WALL")) {
                fixture::wallTests(mode);
                return hpx::finalize();
            }
            if (auto const *mode = std::getenv("OCTOII_GROUP_ACCURACY")) {
                fixture::accuracyTests(mode);
                return hpx::finalize();
            }
            if (auto const *mode = std::getenv("OCTOII_GROUP_SPIKE")) {
                fixture::spikeTests(mode);
                return hpx::finalize();
            }
            if (auto const *mode = std::getenv("OCTOII_GROUP_EVOLVE")) {
                fixture::lifecycleTests(mode);
                return hpx::finalize();
            }
            if (auto const *mode = std::getenv("OCTOII_GROUP_RESTART")) {
                fixture::restartTests(mode);
                return hpx::finalize();
            }
            for (int scenario = 0; scenario < 4; ++scenario) fixture::check(scenario);
            fixture::adaptiveTests();
        } catch (H5::Exception const &e) {
            std::fprintf(stderr, "Multigroup FLD fixture HDF5 failed: %s\n", e.getDetailMsg().c_str());
            status = 1;
        } catch (std::exception const &e) {
            std::fprintf(stderr, "Multigroup FLD fixture failed: %s\n", e.what());
            status = 1;
        }
        hpx::finalize();
        return status;
    }, argc, argv, params);
}
