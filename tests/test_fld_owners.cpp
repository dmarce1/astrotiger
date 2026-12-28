// The test driver keeps a real instance across separate HPX calls. Only
// scalar diagnostics are returned between intervals. The final field
// comparison sends bounded slices of the serial oracle to the owners.
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <filesystem>
#include <fstream>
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

#include "amr_exchange.hpp"
#include "amr_ownership.hpp"
#include "amr_partition.hpp"
#include "amr_workers.hpp"
#include "constants.hpp"
#include "fld_checkpoint.hpp"
#include "fld_owners.hpp"
#include "multigroup.hpp"
#include "problems.hpp"

namespace fixture {

namespace d = amr::distributed;
using Point = amr::PointD<3>;
using Token = d::MeshToken;
using Fields = std::vector<double>;
constexpr int width = 8;
constexpr double tolerance = 1.e-11;

// The hot-cell lifecycle spans three meshes. Resolve the faint cells
// more tightly than the default global residual stopping criterion.
constexpr double lifecycleTolerance = 1.e-12;
fld::Options solveOptions(int scenario) {
    fld::Options options;
    if (scenario == 15) options.tolerance = lifecycleTolerance;
    if (scenario == 12) options.boundary = fld::Boundary::reflecting;
    return options;
}
constexpr double heat = .01, floorEnergy = 1.e-4;
auto &active = fld::grayOwners();

void require(bool ok, char const *message) {
    if (!ok) throw std::runtime_error(message);
}

fld::Layout geometry(int scenario) {
    auto &opts = globalOptions.amr;
    // The original fixed and manually regridded controls choose their
    // batch boundaries explicitly. The restart fixture uses the scheduler.
    opts.regridInterval = 0;
    if (scenario >= 4) {
        opts.distributed = true;
        opts.blockSize = 2;
        opts.layout = scenario == 4 || scenario == 6 || scenario == 8 ? "octree" : "patch";
        opts.levels = scenario == 6 ? 2 : 1;
        opts.ratio = scenario == 9 || scenario == 10 ? 3 : 2;
        opts.threshold = .5;
        opts.parallel = false;
        if (scenario == 14) {
            opts.layout = "octree";
            opts.blockSize = width;
            opts.regridInterval = 3;
            return fld::initialLayout(width);
        }
        if (scenario == 13 || scenario == 15) {
            opts.layout = "octree";
            opts.levels = 2;
            opts.threshold = .4;
            opts.regridInterval = scenario == 13 ? 1 : 2;
            if (scenario == 15) opts.batchCycles = 0;
            return fld::initialLayout(width);
        }
        if (scenario == 4) {
            // Place the x-periodic jump on different sites before
            // switching to the adaptively refined Morton partition.
            fld::Layout slabs;
            int const count = int(d::sites());
            for (int i = 0; i < count; ++i)
                slabs.push_back({0, amr::Region<3>(
                    {i * width / count, 0, 0}, {(i + 1) * width / count, width, width})});
            return slabs;
        }
        if (scenario == 5 || scenario == 10) return {{0, amr::Region<3>(width)}};
        if (scenario == 6) {
            // Collapse two levels in one operation, including split siblings.
            return amr::makeLayout<3>(width, {{}, {{8, 8, 8}}}, amr::LayoutMode::octree, 2);
        }
        if (scenario == 8)
            return amr::makeLayout<3>(width, {{{0, 4, 4}, {7, 4, 4}}}, amr::LayoutMode::octree, 2);
        if (scenario == 9) {
            // Starting y slabs change into x slabs. Each new cell receives
            // 27 donors, so a full 4096-row batch ends within a cell.
            int const n = width * opts.ratio;
            int const count = int(d::sites());
            fld::Layout slabs;
            for (int i = 0; i < count; ++i)
                slabs.push_back({1, amr::Region<3>({0, i * n / count, 0}, {n, (i + 1) * n / count, n})});
            return slabs;
        }
        return fld::initialLayout(width);
    }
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
    return {scenario == 0 || scenario == 4 || scenario == 7 || scenario == 11 ? 0. : 10., 30., 1.,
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

fld::GrayOwner::Initial initialFields(int scenario) {
    if (scenario < 4) return pulse;
    return [scenario](int level, Point const &x) -> std::array<double, 2> {
        int const n = width * amr::refinementPower(level);
        double const gas = heat * (1 + (x[1] + 2 * x[2] + x[0]) / (10. * n));
        // Binary-exact threshold and retention jumps, only across x-periodicity.
        if (scenario == 4 || scenario == 8) {
            double const f = scenario == 4 ? .5 : .25;
            double const s = std::clamp((double(x[0] * width / n)) / (width - 1), 0., 1.);
            return {0x1p-13 * (1 - f * s), gas};
        }
        if (scenario == 5 || scenario == 10) {
            double const factor = scenario == 10 ? 8. : 3.;
            return {(x == Point{1, 1, 1} ? factor : 1.) * floorEnergy, gas};
        }
        if (scenario == 13 || scenario == 15) return {floorEnergy, x == Point{1, 1, 1} ? 4 * heat : heat};
        if (scenario == 11) return {0., 0x1p-7};
        // Keep even the global energy sum exact in either reduction order.
        if (scenario == 7) return {0x1p-13, x[1] ? 0x1p-7 : 0x1p-4};
        return {floorEnergy * (1 + (x[0] + 2 * x[1] + 3 * x[2]) / (100. * n)), gas};
    };
}

struct Report {
    std::size_t cells = 0, steps = 0;
    long double energy = 0;
    double time = 0;
    fld::GrayBatch batch;
    fld::GrayAdapt regrid;

    void serialize(auto &ar, unsigned) {
        ar & cells & steps & energy & time & batch.updates & batch.materialSolves &
            batch.diffusion.cycles & batch.diffusion.relativeResidual &
            batch.haloBytes & batch.haloPackets & regrid.tileBytes & regrid.tileDeliveries & regrid.changed & regrid.peakRows;
        for (auto *info : {&regrid.faces, &regrid.migration})
            ar & info->bytes & info->packets & info->donors;
    }
};

enum class Op { open, veto, run, stale, reject, boundary, adapt, close };

Report owner(Token key, Op op, int arg, double dt, Token next) {
    if (op == Op::close) {
        active.close(key);
        return {};
    }
    if (op == Op::open) {
        auto const layout = geometry(arg);
        auto const options = solveOptions(arg);
        active.open(key, std::make_unique<fld::GrayOwner>(
            layout, width, 1., medium(arg), initialFields(arg), options));
    }
    Report reply;
    if (op == Op::reject || op == Op::stale || op == Op::boundary) {
        auto const &old = active.get(key);
        auto const clock = old.time();
        auto const step = old.steps();
        auto const stamp = active.stamp();
        Fields const saved(old.values().begin(), old.values().end());
        bool rejected = false;
        bool const last = d::rank() + 1 == d::sites();
        if (op == Op::stale && last) (void)active.prepare(key, next);
        try {
            fld::adaptGray(key, next, op != Op::reject || !last);
        } catch (std::invalid_argument const &e) {
            auto const message = std::string(e.what());
            rejected = (op == Op::stale && message == "Inconsistent gray FLD mesh tokens") ||
                (op == Op::boundary && message == "Gray FLD adaptation requires periodic boundaries");
        } catch (std::runtime_error const &e) {
            rejected = op == Op::reject && std::string(e.what()) == "Gray FLD regrid rejected";
        }
        require(rejected && active.stamp() == stamp && &active.get(key) == &old &&
                std::ranges::equal(saved, old.values()) && old.time() == clock && old.steps() == step,
            "gray FLD veto did not preserve the old mesh");
    }
    if (op == Op::adapt) {
        auto const stamp = active.stamp();
        reply.regrid = fld::adaptGray(key, next);
        if (reply.regrid.changed) key = next;
        require(active.stamp().revision == stamp.revision + reply.regrid.changed, "wrong FLD revision");
    }
    auto &state = active.get(key);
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
        auto const f = (first + i) % 2;
        auto const valid = [f](double v) { return std::isfinite(v) && (f ? v > 0 : v >= 0); };
        require(valid(x) && valid(expected[i]), "invalid FLD energy");
        if (expected[i] == 0)
            require(x == 0, "spurious radiation in a dark cell");
        else peak[f] = std::max(peak[f], std::abs(x - expected[i]) / expected[i]);
    }
    return peak;
}

// Test-only metadata oracle. No field is returned to the console.
using Boxes = std::vector<std::array<int, 7>>;
Boxes boxes(fld::Layout const &layout) {
    Boxes result;
    for (auto const &[level, b] : layout)
        result.push_back({level, b.lowerBound(0), b.lowerBound(1), b.lowerBound(2),
            b.upperBound(0), b.upperBound(1), b.upperBound(2)});
    return result;
}
bool sameMesh(Token key, Boxes const &expected) {
    return boxes(active.get(key).layout()) == expected;
}

}    // namespace fixture

HPX_PLAIN_ACTION(fixture::sameMesh, sameGrayMesh_action);
HPX_PLAIN_ACTION(fixture::owner, grayOwner_action);
HPX_PLAIN_ACTION(fixture::compare, compareGrayOwner_action);

namespace fixture {

auto dispatch(Token key, Op op, int arg = 0, double dt = 0., Token next = 0) {
    std::vector<hpx::future<Report>> futures;
    auto const &targets = d::workerTargets();
    for (std::size_t i = 1; i < targets.size(); ++i)
        futures.push_back(hpx::async<grayOwner_action>(targets[i], key, op, arg, dt, next));
    std::vector<Report> replies(targets.size());
    std::exception_ptr error;
    for (std::size_t i = 0; i < replies.size(); ++i) {
        try {
            replies[i] = i ? futures[i - 1].get() : owner(key, op, arg, dt, next);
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
    std::unique_ptr<fld::Composite> rows;
    Fields values;
    fld::GrayMedium m;
    std::array<radiation::FrequencyGroup, 1> bands;
    Exchange source;
    double time = 0, residual = 0;
    std::size_t iterations = 0;
    long double initial = 0;

    Reference(fld::Layout const &layout, fld::GrayMedium material, int scenario)
      : rows(std::make_unique<fld::Composite>(layout, width, 1., false, solveOptions(scenario))), m(material),
        bands{{{std::numeric_limits<double>::infinity(), m.absorption, m.scattering}}},
        source(bands, radiation::Redistribution::none) {
        auto const initialize = initialFields(scenario);
        for (auto const &[level, box] : layout) {
            long double const n = width * amr::refinementPower(level);
            auto const offset = values.size();
            values.resize(offset + 2 * box.volume());
            forEach(box, [&](Point x) {
                auto const u = initialize(level, x);
                values[offset + 2 * box.flatten(x)] = u[0];
                values[offset + 2 * box.flatten(x) + 1] = u[1];
                initial += (u[1] + static_cast<long double>(m.lightRatio) * u[0]) / (n * n * n);
            });
        }
    }

    void advance(double dt) {
        std::array const chi{bands[0].extinction()};
        auto const result = rows->advance(values, chi, getCodeConstants().c * dt / m.lightRatio);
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
    auto key = d::nextMeshToken();
    auto reports = dispatch(key, Op::open, scenario);
    auto layout = geometry(scenario);
    auto peers = d::partition<3>(layout, getOptions().amr.levels, d::sites(), false);
    auto const m = medium(scenario);
    Reference reference(layout, m, scenario);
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
    std::array<double, 2> errors{};
    std::size_t offset = 0;
    auto const checkFields = [&] {
        std::vector<std::size_t> cursor(reports.size());
        offset = 0;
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
    };
    std::size_t changed = 0, noOps = 0, tileBytes = 0, deliveries = 0, peak = 0;
    fld::GrayPulls faces, migration;
    auto const regrid = [&](bool first) {
        auto const oldSize = reference.values.size();
        bool const change = fld::adapt(layout, reference.values, width, 2);
        if (first) {
            if (scenario == 4 || scenario == 5 || scenario == 10) require(reference.values.size() > oldSize, "missing refinement");
            if (scenario == 6 || scenario == 9) require(reference.values.size() < oldSize, "missing collapse");
            if (scenario == 7) require(!change, "material-only jump tagged");
            if (scenario == 8)
                require(std::ranges::any_of(layout, [](auto const &p) { return p.level > 0; }),
                    "half-threshold retention lost");
            if (change) {
                dispatch(key, Op::stale, 0, 0., d::nextMeshToken());
                dispatch(key, Op::reject, 0, 0., d::nextMeshToken());
            }
        }
        auto const next = d::nextMeshToken();
        reports = dispatch(key, Op::adapt, 0, 0., next);
        if (change) {
            key = next;
            ++changed;
            peers = d::partition<3>(layout, getOptions().amr.levels, d::sites(), false);
            reference.rows = std::make_unique<fld::Composite>(layout, width, 1., false);
        } else ++noOps;
        auto const expected = boxes(layout);
        for (std::size_t i = 0; i < reports.size(); ++i) {
            auto const &grid = reports[i].regrid;
            require(grid.changed == change, "FLD regrid decision differs from serial");
            require(i ? hpx::async<sameGrayMesh_action>(d::workerTargets()[i], key, expected).get() :
                sameMesh(key, expected), "FLD layout differs from serial");
            if (!change) require(!grid.migration.bytes && !grid.migration.packets, "unnecessary FLD remap");
            auto const add = [](fld::GrayPulls &total, fld::GrayPulls src) {
                total.bytes += src.bytes;
                total.packets += src.packets;
                total.donors += src.donors;
            };
            add(faces, grid.faces);
            add(migration, grid.migration);
            tileBytes += grid.tileBytes;
            deliveries += grid.tileDeliveries;
            peak = std::max(peak, grid.peakRows);
        }
        inspect(0);
        checkFields();
        if (!steps) require(!errors[0] && !errors[1], "inexact FLD remap before diffusion");
    };
    inspect(0);
    if (scenario >= 4 && scenario != 10) {
        regrid(true);
        regrid(false);
        require(noOps, "stable FLD layout was rebuilt");
    }
    for (int n : {2, 3}) {
        if (steps) {
            reports = dispatch(key, Op::veto, n, dt);
            inspect(0);
            if (scenario == 10) {
                // Start on one owner and change at nonzero accepted time.
                regrid(true);
                regrid(false);
            } else if (scenario >= 4) regrid(false);
        }
        reports = dispatch(key, Op::run, n, dt);
        for (int i = 0; i < n; ++i) reference.advance(dt);
        steps += n;
        inspect(n);
    }
    checkFields();
    dispatch(key, Op::close);
    std::printf("gray_case=%d sites=%zu cells=%zu mixed_faces=%zu remote_updates=%zu "
                "remote_source=%zu halo_bytes=%zu halo_packets=%zu vcycles=%zu/%zu "
                "residual=%.4g/%.4g energy_error=%.4Lg field=%.4g heat=%.4g\n",
        scenario, d::sites(), offset / 2, edges, remote, remoteSolves, bytes, packets,
        cycles, reference.iterations, residual, reference.residual, energyError, errors[0], errors[1]);
    require(residual <= tolerance && reference.residual <= tolerance, "failed gray FLD residual check");
    if (scenario == 7 || scenario == 11)
        require(!cycles && !reference.iterations && !residual && !energyError && !errors[0] && !errors[1],
            "uniform scattering solution changed");
    else require(cycles && reference.iterations, "missing FLD solve");
    require(errors[0] < 1.e-9 && errors[1] < 1.e-9, "FLD differs from serial");
    if (scenario >= 4) {
        std::printf("adaptive_case=%d sites=%zu changes=%zu unchanged=%zu face_bytes=%zu "
                    "face_packets=%zu tag_bytes=%zu tile_deliveries=%zu remap_donors=%zu remap_bytes=%zu "
                    "remap_packets=%zu peak_rows=%zu\n", scenario, d::sites(), changed, noOps,
            faces.bytes, faces.packets, tileBytes, deliveries, migration.donors, migration.bytes, migration.packets, peak);
        require(peak <= 4096, "unbounded gray donor batch");
        if (d::sites() == 1) require(!faces.bytes && !tileBytes && !migration.bytes, "serial traffic");
        else {
            require(faces.bytes && faces.packets, "no cross-owner jump detection");
            if (scenario == 4 || scenario == 5 || scenario == 10)
                require(changed && tileBytes && deliveries && migration.donors, "missing refinement and migration");
            if (scenario == 9)
                require(peak == 4096 && migration.donors && migration.packets, "missing split restriction");
        }
    }
    if (d::sites() > 1 && scenario != 3) {
        require(remote, "no remote FLD updates");
        if (scenario == 7 || scenario == 11)
            require(!bytes && !packets, "unnecessary uniform solve traffic");
        else require(bytes && packets, "missing FLD solver halo traffic");
        if (m.absorption) require(remoteSolves, "no remote material solves");
        if (scenario == 0 || scenario == 2) require(edges, "missing remote mixed-level FLD face");
    } else require(!bytes && !packets, "unexpected FLD halo traffic");
}

}    // namespace fixture

#include "test_fld_checkpoint.ipp"
#include "test_fld_evolve.ipp"

int main(int argc, char **argv) {
    hpx::init_params params;
    params.cfg = {"hpx.stacks.small_size=1048576"};
    return hpx::init([](int, char **) {
        int status = 0;
        try {
            if (auto const *count = std::getenv("OCTOII_TEST_SITES"))
                fixture::require(fixture::d::sites() == std::stoul(count), "wrong HPX locality count");
            if (auto const *mode = std::getenv("OCTOII_FLD_RESTART")) {
                fixture::restart(mode);
                fixture::lifecycle(mode);
                fixture::occupiedSlot();
                return hpx::finalize();
            }
            for (int scenario = 0; scenario < 12; ++scenario) fixture::check(scenario);
            auto const key = fixture::d::nextMeshToken();
            fixture::dispatch(key, fixture::Op::open, 12);
            fixture::dispatch(key, fixture::Op::boundary, 0, 0., fixture::d::nextMeshToken());
            fixture::dispatch(key, fixture::Op::close);
            std::printf("gray_boundary_rejected sites=%zu\n", fixture::d::sites());
        } catch (H5::Exception const &e) {
            std::fprintf(stderr, "Gray FLD HDF5 fixture failed: %s\n", e.getDetailMsg().c_str());
            status = 1;
        } catch (std::exception const &e) {
            std::fprintf(stderr, "Gray FLD pilot failed: %s\n", e.what());
            status = 1;
        }
        hpx::finalize();
        return status;
    }, argc, argv, params);
}
