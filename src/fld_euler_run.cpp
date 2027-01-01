// One HPX invocation per remote owner for the entire accepted run.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <memory>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>

#include "amr_apex.hpp"
#include "amr_regrid.hpp"
#include "amr_workers.hpp"
#include "constants.hpp"
#ifdef OCTOII_FLD_CUDA
#include "cuda_backend.hpp"
#endif
#include "fld_euler_detail.hpp"
#include "fld_euler_run.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "radiation_spectrum.hpp"

namespace problems::moving_fld {
namespace dist = amr::distributed;
using Gas = fld::Euler::Gas;
constexpr double heat = .01, background = .0001;

fld::EulerMedium medium(std::vector<double> &weights) {
    auto const &r = getOptions().radiation;
    auto const c = getCodeConstants();
    double const temperature = std::sqrt(std::sqrt(background / c.aR));
    double const mu = temperature * c.kB / ((Gas::State::kGamma - 1.) * c.amu * heat);
    if (!r.groupEdges.empty()) {
        Spectrum spec(r, temperature, background);
        weights = std::move(spec.fractions);
        return {0., 0., mu, false, std::move(spec.bands)};
    }
    auto const opacity = [](std::string const &value, double fallback) {
        if (value.empty()) return fallback;
        auto const values = groupValues(value);
        if (values.size() != 1) throw std::invalid_argument("fld_euler requires scalar opacities");
        return values.front();
    };
    double const absorption = opacity(r.absorption, 10.);
    double const scattering = opacity(r.scattering, 30.);
    if (!(absorption + scattering > 0.) || !std::isfinite(absorption + scattering))
        throw std::invalid_argument("fld_euler requires positive finite extinction");
    return {absorption, scattering, mu};
}

void validate(Run const &run) {
    auto const &o = getOptions();
    auto const &a = o.amr;
    if (o.grid.boxLength != 1 || o.hydro.eos != "ideal" || o.hydro.gamma != 5. / 3. ||
        o.hydro.reconstruction != "modal" || o.hydro.integrator != "rk" || o.reacting() ||
        o.radiation.clightRsla != 1)
        throw std::invalid_argument("fld_euler requires periodic modal RK gas, gamma=5/3, unit cube and full-speed FLD");
    if (run.width < 4 || !std::has_single_bit(unsigned(run.width)) || a.blockSize < 2 ||
        a.blockSize % 2 || run.width % a.blockSize || !amr::fitsHierarchy<3>(run.width, a.levels))
        throw std::invalid_argument("Invalid fld_euler base width, block size or finest width");
    if (a.batchCycles || a.partition != AmrPartition::level || a.patchTime || a.shadow)
        throw std::invalid_argument("fld_euler requires synchronized endpoints, amr.batchCycles=0 and amr.partition=level");
    if (!a.distributed && dist::sites() > 1)
        throw std::invalid_argument("Multiple fld_euler localities require --amr.distributed=true");
}

// Select collectively before constructing any hierarchy. A forced device
// failure on a remote owner must not leave peers waiting for a halo.
bool useCuda(int width) {
    auto const *setting = std::getenv("OCTOII_CUDA");
    std::string_view const mode = setting ? setting : "";
    double selected = 0.;
    if (mode == "1" || mode == "auto") {
#ifdef OCTOII_FLD_CUDA
        if (fld::cudaAvailable() && astro_cuda::enabled(std::size_t(width) * width * width))
            selected = 1.;
        else if (mode == "1") selected = -1.;
#else
        (void)width;
        if (mode == "1") selected = -1.;
#endif
    } else if (!mode.empty() && mode != "0") selected = -1.;
    auto const vote = dist::maximum({selected, -selected, 0., 0.});
    if (vote[0] < 0 || vote[0] != -vote[1])
        throw std::runtime_error("fld_euler requires a consistent OCTOII_CUDA mode and an accessible GPU on each CUDA locality");
    return selected > 0;
}

std::unique_ptr<fld::Euler> initialize(int width, bool cuda) {
    auto const &o = getOptions();
    std::vector<double> weights;
    auto const m = medium(weights);
    if (!o.checkpoint.restart.empty()) {
        auto state = fld::Euler::restore(o.checkpoint.restart, cuda);
        auto const saved = state->medium();
        if (state->gas().baseWidth() != width || saved.fixedMaterial ||
            saved.absorption != m.absorption || saved.scattering != m.scattering ||
            saved.molecularWeight != m.molecularWeight ||
            !std::ranges::equal(saved.bands, m.bands, [](auto const &a, auto const &b) {
                return a.upper == b.upper && a.absorption == b.absorption && a.scattering == b.scattering;
            }))
            throw std::invalid_argument("Incompatible fld_euler checkpoint width or material");
        if (state->gas().size() == 1 && dist::sites() > 1) {
            auto next = state->gas().layout();
            fld::euler_detail::splitCube(next, width);
            state->regrid(next);
        }
        return state;
    }

    bool const tube = o.run.mode == "tube";
    auto const gas = [v = tube ? 0. : .03](auto const &) {
        Gas::State u;
        u.setDensity(1.);
        u.setMomentum({v, 0., 0.});
        u.setEnergy(heat + .5 * v * v);
        u.setTau(u.entropyTracer(heat));
        return u;
    };
    auto const radiation = [=](int level, amr::PointD<3> const &x) {
        int const n = width * amr::refinementPower(level);
        if (tube) return x[0] < n / 2 ? .006 : .001;
        double r2 = 0.;
        for (int i : x) {
            double const d = (i + .5) / n - .375;
            r2 = std::fma(d, d, r2);
        }
        return background + .004 * std::exp(-100. * r2);
    };
    auto const spectrum = [&](int level, auto const &x, std::span<double> row) {
        double const e = radiation(level, x);
        if (weights.empty()) row[0] = e;
        else for (std::size_t g = 0; g < row.size(); ++g) row[g] = weights[g] * e;
    };
    auto layout = fld::initialLayout(width);
    for (int level = 0;; ++level) {
        // Limit the error passed into the next nonlinear gas limiter.
        fld::Options opts;
        opts.tolerance = 1.e-14;
        opts.cuda = cuda;
        auto state = std::make_unique<fld::Euler>(layout, width, m, gas, spectrum, opts);
        if (level == o.amr.levels) return state;
        layout = state->taggedLayout();
        if (layout.empty()) return state;
        // Sample fresh leaves analytically. Conservative projection starts
        // only after the first accepted step.
    }
}

struct Report {
    std::size_t groups = 1, start = 0, steps = 0, cycles = 0, regrids = 0;
    double time = 0., residual = 0.;
    bool cuda = false;
};

std::size_t evolve(int width, double stop, Report &report) {
    auto const &o = getOptions();
    auto const &a = o.amr;
    auto const stepping = a.subcycle ? amr::TimeStepping::subcycle : amr::TimeStepping::synchronized;
    report.cuda = useCuda(width);
    auto state = initialize(width, report.cuda);
    if (state->time() >= stop)
        throw std::invalid_argument("fld_euler requires a final time after the checkpoint");
    report.groups = state->groups();
    report.start = state->steps();
    // Anchor to the global accepted step. A different ownership cut or a
    // restart between regrids must not reset the tagging schedule.
    amr::RegridSchedule schedule(a, state->gas());
    std::size_t updates = 0;
    auto write = [&](bool checkpoint) {
        state->save("fld_euler." + std::to_string(state->steps()) + (checkpoint ? ".chk.h5" : ".h5"));
    };
    if (o.output.enabled && !state->steps()) write(false);
    while (state->time() < stop) {
        auto const step = state->advance(stop, stepping);
        report.cycles += step.diffusion.cycles;
        report.residual = std::max(report.residual, step.diffusion.relativeResidual);
        updates += state->ownedCells();
        auto const n = state->steps();
        if (a.levels && schedule.due(n)) {
            auto const layout = state->taggedLayout();
            if (!layout.empty()) {
                state->regrid(layout);
                ++report.regrids;
                schedule = amr::RegridSchedule(a, state->gas());
            }
        }
        if (o.output.enabled) {
            bool const final = state->time() >= stop;
            bool const checkpoint = o.checkpoint.interval && (final || n % o.checkpoint.interval == 0);
            if (checkpoint || final || (o.output.interval && n % o.output.interval == 0)) write(checkpoint);
        }
    }
    report.steps = state->steps();
    report.time = state->time();
#ifdef OCTOII_FLD_CUDA
    if (report.cuda && updates)
        std::printf("fld_euler_cuda locality=%zu device=%d groups=%zu updates=%zu\n",
            std::size_t(dist::rank()), astro_cuda::deviceIndex(), report.groups, updates);
#endif
    return updates;
}

std::size_t worker(int width, double stop) {
    OCTOII_APEX_SCOPE(timer, "actions.fld_euler");
    Report report;
    return evolve(width, stop, report);
}
}    // namespace problems::moving_fld

HPX_PLAIN_ACTION(problems::moving_fld::worker, fldEulerWorker_action);

namespace problems {
void runFldEuler(Run const &run) {
    namespace f = moving_fld;
    f::validate(run);
    auto const &targets = f::dist::workerTargets();
    std::vector<hpx::future<std::size_t>> workers;
    workers.reserve(targets.size() - 1);
    for (std::size_t p = 1; p < targets.size(); ++p)
        workers.push_back(hpx::async<fldEulerWorker_action>(targets[p], run.width, run.finalTime));

    std::exception_ptr failure;
    f::Report r;
    std::size_t local = 0, remote = 0;
    for (std::size_t p = 0; p < targets.size(); ++p) {
        try {
            if (p) remote += workers[p - 1].get();
            else local = f::evolve(run.width, run.finalTime, r);
        } catch (...) {
            if (!failure) failure = std::current_exception();
        }
    }
    if (failure) std::rethrow_exception(failure);
    std::printf("fld_backend=euler_%s groups=%zu localities=%zu start_step=%zu steps=%zu time=%.17g "
                "regrids=%zu local_updates=%zu remote_updates=%zu mg_cycles=%zu residual=%.12g fu_shu_threshold=%.17g transport=%s\n",
        r.groups == 1 ? "gray" : "multigroup", r.groups, targets.size(), r.start, r.steps, r.time,
        r.regrids, local, remote, r.cycles, r.residual,
        getOptions().hydro.fuShuThreshold, r.cuda ? "cuda" : "cpu");
}
}    // namespace problems
