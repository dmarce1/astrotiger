#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <exception>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_collectives.hpp"
#include "amr_profile.hpp"
#include "amr_ratio.hpp"
#include "amr_regrid.hpp"
#include "amr_workers.hpp"
#include "box.hpp"
#include "constants.hpp"
#include "fld_amr.hpp"
#ifdef OCTOII_FLD_CUDA
#include "fld_gpu.hpp"
#endif
#include "multigroup.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "radiation_spectrum.hpp"
#include "util.hpp"

namespace problems {

namespace dist = amr::distributed;

struct FldJob {
    int width, limit;
    double time, end;
    bool cuda;
    std::vector<std::uint16_t> topology;
    std::vector<double> values;
    static constexpr std::size_t headerBytes = 2 * sizeof(int) + 2 * sizeof(double) + sizeof(bool);

    void serialize(auto &ar, unsigned) {
        ar & width & limit & time & end & cuda & topology & values;
    }
};

namespace {

    constexpr double rho = 1, heat = .01, gammaGas = 5.0 / 3, background = 1.e-4;

    struct Medium {
        using Exchange = radiation::MultigroupExchange<1>;
        Constants const c = getCodeConstants();
        double const reference = std::sqrt(std::sqrt(background / c.aR));
        double const mu = reference * c.kB * rho / ((gammaGas - 1) * c.amu * heat);
        double const ratio = getOptions().radiation.clightRsla;
        Spectrum const spectrum{getOptions().radiation, reference, background};
        std::size_t const groups = spectrum.bands.size();
        std::vector<double> extinction;
        std::optional<Exchange> exchange;
        std::vector<Exchange::Moments> state;

        bool absorbs = false;
#ifdef OCTOII_FLD_CUDA
        std::vector<fld::gpu::MaterialBand> deviceBands;
#endif

        explicit Medium([[maybe_unused]] bool cuda) {
            auto const &bands = spectrum.bands;
            if (std::any_of(bands.begin(), bands.end(), [](auto const &g) {
                    return g.absorption > 0;
                })) {
                absorbs = true;
#ifdef OCTOII_FLD_CUDA
                if (cuda) {
                    deviceBands.reserve(groups);
                    for (auto const &band : bands)
                        deviceBands.push_back({band.upper, band.absorption});
                } else
#endif
                {
                    exchange.emplace(bands, radiation::Redistribution::none);
                    state.resize(groups);
                }
            }
            extinction.reserve(groups);
            for (auto const &g : bands) {
                extinction.push_back(g.extinction());
            }
        }

        void couple(std::span<double> values, double dt) {
            radiation::MultigroupStep const step(rho, mu, gammaGas, dt, ratio);
            for (std::size_t i = 0; i < values.size(); i += groups + 1) {
                for (std::size_t g = 0; g < groups; ++g) {
                    state[g] = {values[i + g], 0, 0, 0};
                }
                Exchange::Gas material{0, 0, 0, values[i + groups]};
                exchange->solve(state, material, step);
                values[i + groups] = material[3];
                for (std::size_t g = 0; g < groups; ++g) {
                    values[i + g] = state[g][0];
                }
            }
        }
    };

    int finest(fld::Layout const &layout) {
        int level = 0;
        for (auto const &patch : layout) {
            level = std::max(level, patch.level);
        }
        return level;
    }

    // Never let an owner enter another transport collective if a peer
    // rejected the preceding local operation. Idle sites vote too.
    void checked(bool distributed, auto const &work) {
        if (!distributed) {
            work();
            return;
        }
        std::exception_ptr failure;
        try {
            work();
        } catch (...) {
            failure = std::current_exception();
        }
        if (dist::maximum({failure ? 1. : 0., 0, 0, 0})[0]) {
            if (failure) {
                std::rethrow_exception(failure);
            }
            throw std::runtime_error("A peer failed FLD setup or material exchange");
        }
    }

#ifdef OCTOII_FLD_CUDA
    void upload(fld::gpu::Engine &engine, Medium const &medium, std::vector<double> const &values,
        fld::gpu::Engine::LoadCheck checkMode) {
        auto const &c = medium.c;
        auto const &bands = medium.deviceBands;
        double const gasUnit = rho * (c.c * c.c);
        double const factor = (gammaGas - 1) * medium.mu * c.amu / c.kB * (c.c * c.c);
        engine.load(values.data(), medium.groups, true, nullptr,
            bands.empty() ? nullptr : bands.data(),
            {gasUnit, gasUnit / medium.ratio, factor, c.aR}, checkMode);
    }
#endif

    dist::Result evolve(FldJob const &job, fld::Layout const &layout, std::vector<double> &values,
        Medium &medium, fld::Composite &solver, bool distributed, fld::Result &diagnostics) {
        double const dx = getOptions().grid.boxLength / (job.width * amr::refinementPower(finest(layout)));
        double const maxStep = std::min<long double>(job.end, .5L * dx * medium.ratio / medium.c.c);
        dist::Result result{job.time};
#ifdef OCTOII_FLD_CUDA
        auto *engine = job.cuda ? &fld::gpu::Access::get(solver) : nullptr;
        if (engine && !distributed)
            upload(*engine, medium, values, fld::gpu::Engine::LoadCheck::collective);
#endif
        while (result.time < job.end && result.cycles < job.limit) {
            double const remaining = job.end - result.time;
            double const dt = std::min(remaining, maxStep);
            if (!(result.time + dt > result.time)) {
                throw std::runtime_error("AMR FLD time step stalled");
            }
            double const travel = medium.c.c * dt / medium.ratio;
            fld::Result outcome;
#ifdef OCTOII_FLD_CUDA
            if (engine) {
                auto const stats = engine->step(medium.extinction.data(), travel);
                outcome = {stats.cycles, stats.relativeResidual};
            } else
#endif
            {
                outcome = solver.advance(values, medium.extinction, travel);
                if (medium.exchange)
                    checked(distributed, [&] { medium.couple(values, dt); });
            }
            diagnostics.cycles += outcome.cycles;
            diagnostics.relativeResidual = std::max(diagnostics.relativeResidual, outcome.relativeResidual);
            result.time = dt == remaining ? job.end : result.time + dt;
            ++result.cycles;
        }
#ifdef OCTOII_FLD_CUDA
        if (engine)
            engine->store(values.data());
#endif
        result.bytes = solver.bytes();
        result.packets = solver.packets();
        return result;
    }

    dist::WorkerReply worker(FldJob job, fld::Result &diagnostics) {
        dist::profile::Worker timing{dist::rank()};
        fld::Layout layout;
        std::optional<Medium> medium;
        std::optional<fld::Composite> solver;
        checked(true, [&] {
            auto const &options = getOptions();
            layout = dist::unpackLayout<3>(std::move(job.topology), options.amr.levels);
            medium.emplace(job.cuda);
            // Give HPX a chance to deliver the remote action before the
            // console's only worker starts a long GPU hierarchy build.
#ifdef OCTOII_FLD_CUDA
            if (!job.cuda)
#endif
                solver.emplace(layout, job.width, options.grid.boxLength, true, fld::Options{.cuda = job.cuda});
            // A pure scattering interval transmits only the changing fields.
            // Insert the constant heat in place, starting at the last cell.
            if (!medium->absorbs) {
                auto const groups = medium->groups;
                auto const count = job.values.size() / groups;
                if (count > job.values.max_size() / (groups + 1)) {
                    throw std::length_error("FLD owner payload exceeds vector capacity");
                }
                job.values.resize(count * (groups + 1));
                for (std::size_t p = count; p-- > 0;) {
                    auto const i = p * (groups + 1);
                    for (std::size_t g = groups; g-- > 0;) {
                        job.values[i + g] = job.values[p * groups + g];
                    }
                    job.values[i + groups] = heat;
                }
            }
        });
#ifdef OCTOII_FLD_CUDA
        if (job.cuda) {
            // Use the existing upload vote for both operations. Even an
            // empty owner or a failed constructor must enter it exactly once.
            checked(true, [&] {
                solver.emplace(layout, job.width, getOptions().grid.boxLength, true,
                    fld::Options{.cuda = true});
                upload(fld::gpu::Access::get(*solver), *medium, job.values,
                    fld::gpu::Engine::LoadCheck::local);
            });
        }
#endif
        timing.initialized = dist::profile::now();
        auto const result = evolve(job, layout, job.values, *medium, *solver, true, diagnostics);
        timing.finished = dist::profile::now();
        if (!medium->absorbs) {
            auto const groups = medium->groups;
            std::size_t out = 0;
            for (std::size_t i = 0; i < job.values.size(); i += groups + 1) {
                for (std::size_t g = 0; g < groups; ++g) {
                    job.values[out++] = job.values[i + g];
                }
            }
            job.values.resize(out);
        }
        return {result, std::move(job.values)};
    }

}    // namespace

dist::WorkerReply fldWorker(FldJob job) {
    fld::Result diagnostics;
    return worker(std::move(job), diagnostics);
}

}    // namespace problems

HPX_PLAIN_ACTION(problems::fldWorker, amrFldWorker_action);

namespace problems {
namespace {

    dist::Result advance(FldJob job, fld::Layout const &layout, std::vector<double> &values,
        Medium &medium, fld::Result &diagnostics) {
        auto const &options = getOptions();
        if (!options.amr.distributed) {
            fld::Composite solver(layout, job.width, options.grid.boxLength, false, fld::Options{.cuda = job.cuda});
            return evolve(job, layout, values, medium, solver, false, diagnostics);
        }
        // distribute visits patches in layout order in both directions.
        // Diagnostics are global already, so keep the console worker's copy.
        std::size_t sent = 0, received = 0;
        std::size_t const fields = medium.groups + 1;
        std::size_t const wire = medium.absorbs ? fields : medium.groups;
        return dist::distribute<amrFldWorker_action>(layout, options.amr.levels, false, wire,
            std::move(job), [&](FldJob local) { return worker(std::move(local), diagnostics); },
            [&](auto &out, std::size_t p) {
                std::size_t const end = sent + layout[p].box.volume() * fields;
                if (wire == fields) {
                    out.insert(out.end(), values.data() + sent, values.data() + end);
                    sent = end;
                    return;
                }
                while (sent < end) {
                    auto const begin = values.data() + sent;
                    out.insert(out.end(), begin, begin + wire);
                    sent += fields;
                }
            },
            [&](auto &in, std::size_t p) {
                std::size_t const end = received + layout[p].box.volume() * fields;
                if (wire == fields) {
                    std::copy_n(in.data(), end - received, values.data() + received);
                    in = in.subspan(end - received);
                    received = end;
                    return;
                }
                while (received < end) {
                    std::copy_n(in.data(), wire, values.data() + received);
                    in = in.subspan(wire);
                    received += fields;
                }
            });
    }

    // Sample the analytic pulse on leaves during initialization only. Later
    // regrids transfer the evolved group and material energies conservatively.
    void initialize(fld::Layout const &layout, std::vector<double> &values, int width,
        Medium const &medium) {
        auto const fields = medium.groups + 1;
        std::size_t size = 0;
        for (auto const &patch : layout) {
            std::size_t const cells = patch.box.volume();
            if (cells > (values.max_size() - size) / fields) {
                throw std::length_error("Too many FLD groups for this mesh");
            }
            size += cells * fields;
        }
        values.resize(size);
        std::size_t i = 0;
        for (auto const &[level, box] : layout) {
            double const n = width * amr::refinementPower(level);
            forEach(box, [&](auto const &x) {
                double r2 = 0;
                for (int d = 0; d < 3; ++d) {
                    r2 += sqr((x[d] + .5) / n - .5);
                }
                double const initial = background * (1 + std::exp(-50 * r2));
                for (double weight : medium.spectrum.fractions) {
                    values[i++] = initial * weight;
                }
                values[i++] = heat;
            });
        }
    }

    long double meanEnergy(fld::Layout const &layout, std::span<double const> values,
        int width, Medium const &medium) {
        long double total = 0;
        auto const fields = medium.groups + 1;
        for (auto const &[level, box] : layout) {
            long double const n = width * amr::refinementPower(level);
            long double patch = 0;
            auto const count = fields * box.volume();
            for (std::size_t i = 0; i < count; i += fields) {
                long double radiation = 0;
                for (std::size_t g = 0; g < medium.groups; ++g) {
                    radiation += values[i + g];
                }
                patch += values[i + medium.groups] + medium.ratio * radiation;
            }
            total += patch / (n * n * n);
            values = values.subspan(count);
        }
        return total;
    }

    void writeProfile(Run const &run, fld::Layout const &layout, std::span<double const> values,
        std::size_t groups) {
        std::ofstream file;
        file.exceptions(std::ios::badbit | std::ios::failbit);
        file.open(std::string(run.name) + ".csv");
        file << "x,y,z,E,gas_energy";
        for (std::size_t g = 0; g < groups; ++g) {
            file << ",E_g" << g;
        }
        auto const &amr = getOptions().amr;
        bool const mesh = amr.distributed || amr.levels || amr.layout == "octree";
        if (mesh) file << ",level,dx";
        file << '\n' << std::setprecision(17);
        double const length = getOptions().grid.boxLength;
        for (auto const &[level, box] : layout) {
            double const dx = length / (run.width * amr::refinementPower(level));
            forEach(box, [&](auto const &x) {
                auto const band = values.first(groups);
                for (int d = 0; d < 3; ++d) {
                    file << (x[d] + .5) * dx << ',';
                }
                file << std::accumulate(band.begin(), band.end(), 0.) << ',' << values[groups];
                for (double e : band) {
                    file << ',' << e;
                }
                if (mesh) file << ',' << level << ',' << dx;
                file << '\n';
                values = values.subspan(groups + 1);
            });
        }
        file.close();
    }

}    // namespace

void runFldAmr(Run const &run, bool cuda) {
    auto const &options = getOptions().amr;
    if (options.subcycle) {
        throw std::invalid_argument("Implicit FLD requires synchronized AMR time steps");
    }
    Medium medium(cuda);
    auto const fields = medium.groups + 1;
    auto layout = fld::initialLayout(run.width);
    std::vector<double> values;
    initialize(layout, values, run.width, medium);
    for (int level = 0; level < options.levels; ++level) {
        if (!fld::adapt(layout, values, run.width, fields)) {
            break;
        }
        initialize(layout, values, run.width, medium);
    }
    long double const initial = meanEnergy(layout, values, run.width, medium);
    // With a common time step, one cycle is one fine step on every leaf.
    amr::RegridSchedule const regrid(options, 0);
    std::size_t steps = 0, changes = 0, updates = 0;
    dist::Result traffic;
    fld::Result diagnostics;
    double time = 0;
    while (time < run.finalTime) {
        int limit = options.levels ? regrid.until(steps) : std::numeric_limits<int>::max();
        if (options.batchCycles) {
            limit = std::min(limit, options.batchCycles);
        }
        FldJob job{run.width, limit, time, run.finalTime, cuda, {}, {}};
        auto const result = advance(std::move(job), layout, values, medium, diagnostics);
        time = result.time;
        steps += result.cycles;
        updates += result.cycles * (values.size() / fields);
        traffic.bytes += result.bytes;
        traffic.packets += result.packets;
        traffic.transferBytes += result.transferBytes;
        traffic.transferPackets += result.transferPackets;
        if (options.levels && regrid.due(steps) && fld::adapt(layout, values, run.width, fields)) {
            ++changes;
        }
    }

    long double const final = meanEnergy(layout, values, run.width, medium);
    long double const error = std::abs((final - initial) / initial);
    if (!(error <= 1.e-10L)) {
        throw std::runtime_error("AMR FLD gas plus radiation energy budget failed");
    }
    std::printf("radiation_groups=%zu steps=%zu radiation.clightRsla=%g mg_cycles=%zu "
                "residual=%.12g mean_energy=%.15Lg energy_error=%.12Lg\n",
        medium.groups, steps, medium.ratio, diagnostics.cycles, diagnostics.relativeResidual,
        final, error);
    if (cuda)
        std::puts("fld_backend=cuda");
    std::printf("amr dimensions=3 layout=%s patches=%zu cells=%zu finest_level=%d "
                "layout_changes=%zu stepping=synchronized fine_steps=%zu cell_updates=%zu\n",
        options.layout.c_str(), layout.size(), values.size() / fields, finest(layout), changes,
        steps, updates);
    if (options.distributed) {
        std::printf("localities=%zu halo_bytes=%zu halo_buffers=%zu transfer_bytes=%zu "
                    "transfer_buffers=%zu\n",
            dist::sites(), traffic.bytes, traffic.packets, traffic.transferBytes,
            traffic.transferPackets);
    }
    if (run.output) {
        writeProfile(run, layout, values, medium.groups);
    }
}

}    // namespace problems
