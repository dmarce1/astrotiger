// Keep radiation and matter on their HPX owners from initial sampling
// through regrids and checkpoint intervals. Only diagnostics return here.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <limits>
#include <memory>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>

#include "amr_workers.hpp"
#include "constants.hpp"
#include "fld_checkpoint.hpp"
#include "fld_group_owner_checkpoint.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "radiation_spectrum.hpp"
#include "util.hpp"

namespace fld::detail {
std::array<double, 2> globalSum(std::array<double, 2> local);
}

namespace problems::owner_run {
namespace d = amr::distributed;
using Token = d::MeshToken;
constexpr double rho = 1., heat = .01, gammaGas = 5. / 3, background = 1.e-4;

struct Job {
    int width;
    double end;
    bool output, grouped, reflecting;
    int interval;
    std::string restart;

    void serialize(auto &ar, unsigned) {
        ar & width & end & output & grouped & reflecting & interval & restart;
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

    void add(auto const &m) {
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
    double estimate = 0., contrast = 0., tolerance = 1.;
    fld::GrayHistory history;
    Payload io, metadata;
    std::size_t groups = 1, peakValues = 0;

    void record(auto const &stream) {
        if constexpr (requires { stream.metadataBytes; }) {
            metadata.add(stream.metadataBytes, stream.metadataPackets);
            peakValues = std::max(peakValues, stream.peakValues);
        }
        io.add(stream.bytes, stream.packets);
        peak = std::max(peak, stream.peakRows);
    }
};

// FLD's energy invariant is the spatial mean of heat + RSLA * E.
// Reduce one scalar per site, with no per-cell concentration on the console.
double mean(auto const &state) {
    long double const length = state.setup().length;
    double const value = double(state.localEnergy() / (length * length * length));
    return d::sites() == 1 ? value : fld::detail::globalSum({value, 0.})[0];
}

void checkEnergy(auto const &state, Report &report) {
    report.mean = mean(state);
    report.error = std::abs(report.mean / report.history.initialMean - 1.);
    if (!(report.error <= 1.e-10))
        throw std::runtime_error("AMR FLD gas plus radiation energy budget failed");
}

// Vote before a participant can enter a collective constructor, and
// again before the first tag. Only close a slot opened by this request.
void prepare(auto const &action) {
    std::exception_ptr failure;
    try {
        action();
    } catch (...) {
        failure = std::current_exception();
    }
    if (d::maximum({double(bool(failure)), 0., 0., 0.})[0]) {
        if (failure) std::rethrow_exception(failure);
        throw std::runtime_error("Another owner rejected FLD setup");
    }
}

template <bool grouped>
Work execute(Job const &job, Report &report) {
    using Owner = std::conditional_t<grouped, fld::GroupOwner, fld::GrayOwner>;
    using Setup = std::conditional_t<grouped, fld::GroupSetup, fld::GraySetup>;
    using Checkpoint = std::conditional_t<grouped, fld::GroupCheckpoint, fld::GrayCheckpoint>;
    using Goal = std::conditional_t<grouped, fld::GroupGoal, fld::GrayGoal>;
    auto const &options = getOptions();
    auto &slot = []() -> auto & {
        if constexpr (grouped) return fld::groupOwners();
        else return fld::grayOwners();
    }();
    struct Close {
        decltype(slot) target;
        bool owned = false;
        ~Close() {
            if (owned && target.key()) target.close(target.key());
        }
    } close{slot};
    Work work;
    auto key = fld::nextGrayToken();
    Setup setup{};
    typename Owner::Initial pulse;
    Spectrum spectrum;
    fld::Layout root;
    prepare([&] {
        if (slot.key()) throw std::logic_error("Another FLD run is active");
        auto const c = getCodeConstants();
        double const temp = std::sqrt(std::sqrt(background / c.aR));
        double const mu = temp * c.kB * rho / ((gammaGas - 1.) * c.amu * heat);
        spectrum = Spectrum(options.radiation, temp, background);
        report.groups = spectrum.bands.size();
        if ((report.groups > 1) != grouped || options.amr.subcycle)
            throw std::invalid_argument("Inconsistent resident FLD spectrum or stepping");
        setup.width = job.width;
        setup.length = options.grid.boxLength;
        auto const ratio = options.radiation.clightRsla;
        if constexpr (grouped) {
            setup.medium = {spectrum.bands, rho, mu, gammaGas, ratio};
            if (auto const target = options.radiation.fldPointwiseTarget)
                setup.accuracy = fld::GroupAccuracy::measured(target);
            if (job.reflecting) setup.options.boundary = fld::Boundary::reflecting;
        } else {
            auto const &band = spectrum.bands.front();
            setup.medium = {band.absorption, band.scattering, rho, mu, gammaGas, ratio};
        }
        if (!job.restart.empty()) return;
        root = fld::initialLayout(job.width);
        auto const initial = [width = job.width](int level, amr::PointD<3> const &x) {
            double const n = width * amr::refinementPower(level);
            double r2 = 0;
            for (int i : x) r2 += sqr((i + .5) / n - .5);
            return background * (1 + std::exp(-50 * r2));
        };
        if constexpr (grouped) {
            pulse = [initial, &spectrum](int level, auto const &x, std::span<double> values) {
                double const energy = initial(level, x);
                for (std::size_t g = 0; g < spectrum.fractions.size(); ++g)
                    values[g] = energy * spectrum.fractions[g];
                values.back() = heat;
            };
        } else {
            pulse = [initial, weight = spectrum.fractions.front()](int level, auto const &x) {
                return std::array{initial(level, x) * weight, heat};
            };
            slot.open(key, std::make_unique<Owner>(root, job.width, setup.length, setup.medium, pulse, setup.options));
            close.owned = true;
        }
    });
    if (job.restart.empty()) {
        if constexpr (grouped) {
            // The constructor agrees on spectrum and geometry itself.
            Owner initial(root, job.width, setup.length, setup.medium, pulse, setup.options, setup.accuracy);
            prepare([&] {
                slot.open(key, std::make_unique<Owner>(std::move(initial)));
                close.owned = true;
            });
        }
        fld::Layout{}.swap(root);
        for (int l = 0; l < options.amr.levels; ++l) {
            auto const next = fld::nextGrayToken();
            auto const init = [&] {
                if constexpr (grouped) return fld::adaptGroups(key, next, {}, {}, pulse);
                else return fld::adaptGray(key, next, true, {}, pulse);
            }();
            work.add(init);
            if (!init.changed) break;
            key = next;
        }
        report.history.initialMean = mean(slot.get(key));
        if (!(std::isfinite(report.history.initialMean) && report.history.initialMean > 0))
            throw std::runtime_error("Invalid initial FLD budget");
    } else {
        if constexpr (grouped)
            report.record(Checkpoint::load(0, key, setup, job.restart, job.end, {}, &report.history));
        else report.record(Checkpoint::load(0, key, setup, job.restart, job.end, &report.history));
        close.owned = true;
        checkEnergy(slot.get(key), report);
    }

    // The owner has copied the bands. Sampling ends before the first solve.
    pulse = {};
    spectrum = {};
    report.start = slot.get(key).steps();
    for (;;) {
        auto const before = slot.get(key).steps();
        Goal goal{job.end};
        if (job.interval) {
            auto const until = job.interval - before % job.interval;
            if (until < goal.stopStep - before) goal.stopStep = before + until;
        }
        auto const progress = [&] {
            if constexpr (grouped) return fld::evolveGroups(key, goal);
            else return fld::evolveGray(key, goal);
        }();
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
        if constexpr (grouped) {
            // Each step already used global extrema and a global residual.
            report.estimate = std::max(report.estimate, progress.work.pointwiseEstimate);
            report.contrast = std::max(report.contrast, progress.work.peakContrast);
            report.tolerance = std::min(report.tolerance, progress.work.tightestTolerance);
        }
        bool const final = progress.time == job.end;
        checkEnergy(slot.get(key), report);
        bool const save = job.interval && before != progress.steps;
        if (save || (final && job.output)) {
            std::string const path = save ?
                "radiation_fld." + std::to_string(report.steps) + ".chk.h5" : "";
            report.record(Checkpoint::save(key, path, &report.history,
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

Work execute(Job const &job, Report &report) {
    return job.grouped ? execute<true>(job, report) : execute<false>(job, report);
}

Work remote(Job const &job) {
    Report report;
    return execute(job, report);
}

}    // namespace problems::owner_run

HPX_PLAIN_ACTION(problems::owner_run::remote, residentFld_action);

namespace problems {

void runFldOwners(Run const &run) {
    namespace g = owner_run;
    if (getOptions().amr.subcycle)
        throw std::invalid_argument("Implicit FLD requires synchronized AMR time steps");
    if (run.checkpointInterval < 0 || run.outputEvery)
        throw std::invalid_argument("Invalid FLD output schedule");
    g::Job const job{run.width, run.finalTime, run.output, !getOptions().radiation.groupEdges.empty(),
        getOptions().run.mode == "reflecting", run.output ? run.checkpointInterval : 0, run.restart};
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

    std::printf("radiation_groups=%zu steps=%zu radiation.clightRsla=%g mg_cycles=%zu "
                "residual=%.12g mean_energy=%.15g energy_error=%.12g\n",
        r.groups, r.steps, getOptions().radiation.clightRsla, r.cycles, r.residual, r.mean, r.error);
    std::printf("amr dimensions=3 layout=%s patches=%zu cells=%zu finest_level=%d "
                "layout_changes=%zu stepping=synchronized fine_steps=%zu cell_updates=%zu\n",
        getOptions().amr.layout.c_str(), r.patches, r.cells, r.finest,
        std::size_t(r.history.changes), r.steps, total.updates);
    // Logical application payloads for this invocation. Exclude reductions
    // and HPX envelopes. History and accepted steps survive a restart.
    auto const &f = total.faces, &t = total.tags, &m = total.migration;
    std::printf("localities=%zu halo_bytes=%zu halo_buffers=%zu transfer_bytes=%zu transfer_buffers=%zu\n",
        targets.size(), total.halo.bytes, total.halo.packets, f.bytes + t.bytes + m.bytes + r.io.bytes + r.metadata.bytes,
        f.packets + t.packets + m.packets + r.io.packets + r.metadata.packets);
    std::printf("fld_backend=%s start_step=%zu batches=%zu regrids=%zu remote_updates=%zu "
                "remote_solves=%zu face_bytes=%zu tag_bytes=%zu migration_bytes=%zu migration_buffers=%zu "
                "peak_rows=%zu io_bytes=%zu io_buffers=%zu io_peak_rows=%zu\n",
        job.grouped ? "resident_multigroup" : "resident_gray", r.start, r.batches, r.regrids,
        remoteUpdates, remoteSolves, f.bytes, t.bytes, m.bytes, m.packets,
        total.peak, r.io.bytes, r.io.packets, r.peak);
    if (job.grouped)
        std::printf("fld_boundary=%s io_peak_values=%zu metadata_bytes=%zu metadata_buffers=%zu\n",
            job.reflecting ? "reflecting" : "periodic", r.peakValues, r.metadata.bytes, r.metadata.packets);
    if (auto const target = getOptions().radiation.fldPointwiseTarget) {
        std::printf("pointwise_target=%.17g", target);
        if (r.steps > r.start)
            std::printf(" pointwise_estimate=%.17g peak_contrast=%.17g min_solver_tolerance=%.17g",
                r.estimate, r.contrast, r.tolerance);
        std::puts("");
    }
}

}    // namespace problems
