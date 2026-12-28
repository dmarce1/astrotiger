// Keep gray radiation and matter on their HPX owners from initial sampling
// through regrids and checkpoint intervals. Only diagnostics return here.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>

#include "amr_workers.hpp"
#include "constants.hpp"
#include "fld_checkpoint.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "radiation_spectrum.hpp"
#include "util.hpp"

namespace fld::detail {
std::array<double, 2> globalSum(std::array<double, 2> local);
}

namespace problems::gray_run {
namespace d = amr::distributed;
using Token = d::MeshToken;
constexpr double rho = 1., heat = .01, gammaGas = 5. / 3, background = 1.e-4;

struct Job {
    int width;
    double end;
    bool output;
    int interval;
    std::string restart;

    void serialize(auto &ar, unsigned) {
        ar & width & end & output & interval & restart;
    }
};

struct Payload {
    std::size_t bytes = 0, packets = 0;

    void add(std::size_t size, std::size_t count) {
        bytes += size;
        packets += count;
    }

    void serialize(auto &ar, unsigned) { ar & bytes & packets; }
};

struct Work {
    std::size_t updates = 0, solves = 0, peak = 0;
    Payload halo, faces, tags, migration;

    void add(fld::GrayAdapt const &m) {
        faces.add(m.faces.bytes, m.faces.packets);
        tags.add(m.tileBytes, m.tileDeliveries);
        migration.add(m.migration.bytes, m.migration.packets);
        peak = std::max(peak, m.peakRows);
    }

    void serialize(auto &ar, unsigned) {
        ar & updates & solves & peak & halo & faces & tags & migration;
    }
};

struct Report {
    std::size_t start = 0, steps = 0, cycles = 0, batches = 0, regrids = 0;
    std::size_t cells = 0, patches = 0, peak = 0;
    int finest = 0;
    double residual = 0, mean = 0, error = 0;
    fld::GrayHistory history;
    Payload io;

    void record(fld::GrayStream const &stream) {
        io.add(stream.bytes, stream.packets);
        peak = std::max(peak, stream.peakRows);
    }
};

// FLD's energy invariant is the spatial mean of heat + RSLA * E.
// Reduce one scalar per site, with no per-cell concentration on the console.
double mean(fld::GrayOwner const &state) {
    long double const length = state.setup().length;
    double const value = double(state.localEnergy() / (length * length * length));
    return d::sites() == 1 ? value : fld::detail::globalSum({value, 0.})[0];
}

void checkEnergy(fld::GrayOwner const &state, Report &report) {
    report.mean = mean(state);
    report.error = std::abs(report.mean / report.history.initialMean - 1.);
    if (!(report.error <= 1.e-10))
        throw std::runtime_error("AMR FLD gas plus radiation energy budget failed");
}

Work execute(Job const &job, Report &report) {
    auto const &options = getOptions();
    auto &slot = fld::grayOwners();
    struct Close {
        bool owned = false;
        ~Close() {
            auto &s = fld::grayOwners();
            if (owned && s.key()) s.close(s.key());
        }
    } close;
    Work work;
    auto key = fld::nextGrayToken();
    fld::GraySetup setup{};
    fld::GrayOwner::Initial pulse;
    // No collectives inside this block. A failed open on one locality
    // must not leave its peers waiting for the next refinement token.
    std::exception_ptr failed;
    try {
        if (slot.key()) throw std::logic_error("Another gray FLD run is active");
        auto const c = getCodeConstants();
        double const temp = std::sqrt(std::sqrt(background / c.aR));
        double const mu = temp * c.kB * rho / ((gammaGas - 1.) * c.amu * heat);
        Spectrum const spectrum(options.radiation, temp, background);
        if (spectrum.bands.size() != 1 || options.amr.subcycle)
            throw std::invalid_argument("Resident gray FLD requires one synchronized band");
        auto const &band = spectrum.bands.front();
        setup = {job.width, options.grid.boxLength,
            {band.absorption, band.scattering, rho, mu, gammaGas, options.radiation.clightRsla}, {}};
        if (job.restart.empty()) {
            pulse = [width = job.width, weight = spectrum.fractions.front()](
                int level, amr::PointD<3> const &x) {
                double const n = width * amr::refinementPower(level);
                double r2 = 0;
                for (int i : x) r2 += sqr((i + .5) / n - .5);
                double const energy = background * (1 + std::exp(-50 * r2));
                return std::array{energy * weight, heat};
            };
            slot.open(key, std::make_unique<fld::GrayOwner>(fld::initialLayout(job.width),
                job.width, setup.length, setup.medium, pulse, setup.options));
            close.owned = true;
        }
    } catch (...) {
        failed = std::current_exception();
    }
    if (d::maximum({double(bool(failed)), 0., 0., 0.})[0]) {
        if (failed) std::rethrow_exception(failed);
        throw std::runtime_error("Another owner rejected gray FLD setup");
    }
    if (job.restart.empty()) {
        for (int l = 0; l < options.amr.levels; ++l) {
            auto const next = fld::nextGrayToken();
            auto const init = fld::adaptGray(key, next, true, {}, pulse);
            work.add(init);
            if (!init.changed) break;
            key = next;
        }
        report.history.initialMean = mean(slot.get(key));
        if (!(std::isfinite(report.history.initialMean) && report.history.initialMean > 0))
            throw std::runtime_error("Invalid initial FLD budget");
    } else {
        report.record(fld::GrayCheckpoint::load(0, key, setup, job.restart, job.end, &report.history));
        close.owned = true;
        checkEnergy(slot.get(key), report);
    }

    report.start = slot.get(key).steps();
    for (;;) {
        auto const before = slot.get(key).steps();
        fld::GrayGoal goal{job.end};
        if (job.interval) {
            auto const until = job.interval - before % job.interval;
            if (until < goal.stopStep - before) goal.stopStep = before + until;
        }
        auto const progress = fld::evolveGray(key, goal);
        key = progress.key;
        work.add(progress.transfers);
        work.updates += progress.work.updates;
        work.solves += progress.work.materialSolves;
        work.halo.add(progress.work.haloBytes, progress.work.haloPackets);
        report.history.changes += progress.changes;
        report.regrids += progress.regrids;
        report.batches += progress.batches;
        report.steps = progress.steps;
        report.cycles += progress.work.diffusion.cycles;
        report.residual = std::max(report.residual, progress.work.diffusion.relativeResidual);
        bool const final = progress.time == job.end;
        checkEnergy(slot.get(key), report);
        bool const save = job.interval && before != progress.steps;
        if (save || (final && job.output)) {
            std::string const path = save ?
                "radiation_fld." + std::to_string(report.steps) + ".chk.h5" : "";
            report.record(fld::GrayCheckpoint::save(key, path, &report.history,
                final && job.output ? "radiation_fld.csv" : ""));
        }
        if (final) break;
    }

    if (!d::rank()) {
        auto const &layout = slot.get(key).layout();
        report.patches = layout.size();
        for (auto const &[level, box] : layout) {
            report.finest = std::max(report.finest, level);
            report.cells += box.volume();
        }
    }
    return work;
}

Work remote(Job const &job) {
    Report report;
    return execute(job, report);
}

}    // namespace problems::gray_run

HPX_PLAIN_ACTION(problems::gray_run::remote, residentFld_action);

namespace problems {

void runFldOwners(Run const &run) {
    namespace g = gray_run;
    if (getOptions().amr.subcycle)
        throw std::invalid_argument("Implicit FLD requires synchronized AMR time steps");
    if (run.checkpointInterval < 0 || run.outputEvery)
        throw std::invalid_argument("Invalid gray FLD output schedule");
    g::Job const job{run.width, run.finalTime, run.output, run.output ? run.checkpointInterval : 0, run.restart};
    auto const &targets = g::d::workerTargets();
    std::vector<hpx::future<g::Work>> tasks;
    for (std::size_t i = 1; i < targets.size(); ++i)
        tasks.push_back(hpx::async<residentFld_action>(targets[i], job));

    g::Report r;
    g::Work total;
    std::size_t remoteUpdates = 0, remoteSolves = 0;
    std::exception_ptr failure;
    for (std::size_t i = 0; i < targets.size(); ++i) {
        try {
            auto const w = i ? tasks[i - 1].get() : g::execute(job, r);
            if (i) {
                remoteUpdates += w.updates;
                remoteSolves += w.solves;
            }
            total.updates += w.updates;
            total.peak = std::max(total.peak, w.peak);
            total.halo.add(w.halo.bytes, w.halo.packets);
            total.faces.add(w.faces.bytes, w.faces.packets);
            total.tags.add(w.tags.bytes, w.tags.packets);
            total.migration.add(w.migration.bytes, w.migration.packets);
        } catch (...) {
            if (!failure) failure = std::current_exception();
        }
    }
    if (failure) std::rethrow_exception(failure);

    std::printf("radiation_groups=1 steps=%zu radiation.clightRsla=%g mg_cycles=%zu "
                "residual=%.12g mean_energy=%.15g energy_error=%.12g\n",
        r.steps, getOptions().radiation.clightRsla, r.cycles, r.residual, r.mean, r.error);
    std::printf("amr dimensions=3 layout=%s patches=%zu cells=%zu finest_level=%d "
                "layout_changes=%zu stepping=synchronized fine_steps=%zu cell_updates=%zu\n",
        getOptions().amr.layout.c_str(), r.patches, r.cells, r.finest,
        std::size_t(r.history.changes), r.steps, total.updates);
    // Logical application payloads for this invocation. Exclude reductions
    // and HPX envelopes. History and accepted steps survive a restart.
    auto const &f = total.faces, &t = total.tags, &m = total.migration;
    std::printf("localities=%zu halo_bytes=%zu halo_buffers=%zu transfer_bytes=%zu transfer_buffers=%zu\n",
        targets.size(), total.halo.bytes, total.halo.packets, f.bytes + t.bytes + m.bytes + r.io.bytes,
        f.packets + t.packets + m.packets + r.io.packets);
    std::printf("fld_backend=resident_gray start_step=%zu batches=%zu regrids=%zu remote_updates=%zu "
                "remote_solves=%zu face_bytes=%zu tag_bytes=%zu migration_bytes=%zu migration_buffers=%zu "
                "peak_rows=%zu io_bytes=%zu io_buffers=%zu io_peak_rows=%zu\n",
        r.start, r.batches, r.regrids, remoteUpdates, remoteSolves, f.bytes, t.bytes, m.bytes, m.packets,
        total.peak, r.io.bytes, r.io.packets, r.peak);
}

}    // namespace problems
