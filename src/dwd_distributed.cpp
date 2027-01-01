#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <iterator>
#include <memory>
#include <span>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_apex.hpp"
#include "amr_gravity.hpp"
#include "amr_workers.hpp"
#include "dwd_distributed.hpp"
#include "nuclear.hpp"
#ifdef OCTOII_NUCLEAR_CUDA
#include "nuclear_gpu.hpp"
#include "nuclear_gpu_helmholtz.hpp"
#endif
#include "nuclear_hydro.hpp"

namespace dwd {

void configureHydro(double length, int levels, int regrid) {
#ifndef OCTOII_NUCLEAR_CUDA
    if (auto const *mode = std::getenv("OCTOII_CUDA"); mode && *mode &&
            std::string_view(mode) != "0" && std::string_view(mode) != "auto")
        throw std::invalid_argument("Forced DWD device evolution requires an aprox13 CUDA build");
#endif
    globalOptions = {};
    auto &o = globalOptions;
    o.run.problem = "dwd_merger";
    o.gravity.selfGravity = o.gravity.isolated = true;
    o.hydro.eos = "helmholtz";
    o.hydro.densityUnit = 1.e6;
    o.hydro.velocityUnit = 1.e8;
    o.burn.hydro = true;
    o.burn.timeUnit = length / o.hydro.velocityUnit;
    o.amr.levels = levels;
    o.amr.regridInterval = regrid;
    o.amr.subcycle = true;
    nuclear::prepareHydro(o);
}

namespace owners {
    namespace dist = amr::distributed;
    using Mesh = OrbitMesh;
    using Field = amr::PeriodicGravity<Mesh>;
    using Loss = std::array<double, 3>;
    constexpr auto coefficients = (Mesh::State::fieldCount() + nuclear::count) *
        kModeSize<3, Mesh::order, Degree::total>;

    struct Job {
        int width, levels, regrid;
        double length, constant, time, until, fraction, maxHeat;
        std::vector<std::uint16_t> topology{};
        std::vector<double> values{};
        static constexpr std::size_t headerBytes = 3 * sizeof(int) + 6 * sizeof(double);

        void serialize(auto &ar, unsigned) {
            ar & width & levels & regrid & length & constant & time & until & fraction & maxHeat;
            ar & topology & values;
        }
    };

    // Same order as the synchronized mesh. The shock mask and all predictor
    // storage are rebuilt from these modes, including after a repartition.
    void visit(Mesh &mesh, std::size_t p, auto const &range) {
        for (auto &field : mesh.state(p))
            for (auto &mode : field)
                range(std::begin(mode), mode.size());
        auto &x = mesh.speciesField(p);
        range(x.density.data(), x.density.size());
        range(x.higher.data(), x.higher.size());
    }

    Loss outflow(Mesh const &mesh) {
        auto const loss = mesh.lastOutflow();
        return {loss[3], loss[4] + loss[5], mesh.lastOutflowJz()};
    }

    struct DeviceWork {
#ifdef OCTOII_NUCLEAR_CUDA
        std::size_t burned = dist::profile::enabled ? nuclear::gpu::completed() : 0;
        std::size_t closed = dist::profile::enabled ? nuclear::gpu::closedNodes() : 0;
#endif
        void report(std::size_t cells, dist::Result const &result) const {
            if (!dist::profile::enabled) return;
            std::size_t burn = 0, eos = 0;
#ifdef OCTOII_NUCLEAR_CUDA
            burn = nuclear::gpu::completed() - burned;
            eos = nuclear::gpu::closedNodes() - closed;
#endif
            std::fprintf(stderr, "dwd_owner site=%zu cells=%zu halo_bytes=%zu halo_packets=%zu "
                "gravity_bytes=%zu gpu_poisson_cells=%zu gpu_hydro_nodes=%zu gpu_source_nodes=%zu heat=%.17g\n",
                dist::rank(), cells, result.bytes, result.packets, result.gravityBytes,
                result.gpuPoissonCells, eos, burn, result.sourceHeat);
        }
    };

    dist::WorkerReply run(Job job, Field *console) {
        std::unique_ptr<Mesh> grid;
        std::exception_ptr failure;
        std::size_t cells = 0;
        try {
            if (!console) {
                configureHydro(job.length, job.levels, job.regrid);
                globalOptions.burn.maxEnergyFraction = job.maxHeat;
            }
            auto const layout = dist::unpackLayout<3>(std::move(job.topology), job.levels);
            auto owner = dist::partition<3>(layout, job.levels, dist::sites(), true);
            grid = std::make_unique<Mesh>(job.width, job.levels, layout, std::move(owner),
                Options::Grid::Omega{}, cosmology::ScaleFactor{}, false, true);
            grid->allocateSpecies(int(nuclear::count));
            grid->enableDetonation({.fraction = job.fraction});
            auto in = std::span<double const>(job.values);
            for (std::size_t p = 0; p < grid->size(); ++p) {
                if (!grid->owns(p)) continue;
                cells += grid->region(p).box.volume();
                visit(*grid, p, [&](double *dst, std::size_t n) {
                    if (in.size() < n) throw std::runtime_error("Truncated DWD owner state");
                    std::copy_n(in.data(), n, dst);
                    in = in.subspan(n);
                });
            }
            if (!in.empty()) throw std::runtime_error("Unexpected DWD owner payload");
            std::vector<double>().swap(job.values);
        } catch (...) {
            failure = std::current_exception();
        }
        if (dist::maximum({double(bool(failure)), 0., 0., 0.})[0]) {
            if (failure) std::rethrow_exception(failure);
            throw std::runtime_error("A peer failed to initialize DWD evolution");
        }

        DeviceWork const device;
        dist::Result traffic;
        dist::WorkerReply reply;
        {
            Field field(*grid, 1., job.constant, &traffic, {}, false, nullptr,
                gravity::Method::multigrid, true, console);
            reply.result = field.advanceBatch(job.time, job.until, 1, amr::TimeStepping::subcycle);
            reply.result.bytes = grid->payloadBytes();
            reply.result.packets = grid->packets();
        }
        auto &result = reply.result;
        result.gravityPackets = traffic.gravityPackets;
        result.gravityBytes = traffic.gravityBytes;
        result.poissonCells = traffic.poissonCells;
        result.poissonCycles = traffic.poissonCycles;
        result.gpuPoissonCells = traffic.gpuPoissonCells;
        device.report(cells, result);
        auto const loss = outflow(*grid);
        auto &data = reply.values;
        bool const limited = grid->takeLimitedGravity();
        data.reserve(cells * coefficients + loss.size() + limited);
        for (std::size_t p = 0; p < grid->size(); ++p) {
            if (!grid->owns(p)) continue;
            visit(*grid, p, [&](double const *src, std::size_t n) {
                data.insert(data.end(), src, src + n);
            });
            grid->state(p) = {};
            grid->speciesField(p) = {};
        }
        data.insert(data.end(), loss.begin(), loss.end());
        if (limited) data.push_back(1.);
        return reply;
    }

    dist::WorkerReply remote(Job job) {
        OCTOII_APEX_SCOPE(timer, "actions.dwd_reactive_interval");
        return run(std::move(job), nullptr);
    }
}    // namespace owners
}    // namespace dwd

HPX_PLAIN_ACTION(dwd::owners::remote, dwdReactiveInterval_action);

namespace dwd {
namespace owners {
    // Carry the three boundary integrals in the same replies as the gas.
    struct Boundary {
        Loss &loss;
        bool &limited;
        std::size_t reserve(auto &jobs, auto const &, auto const &sizes) const {
            for (std::size_t i = 0; i < jobs.size(); ++i)
                jobs[i].values.reserve(sizes[i]);
            return 0;
        }
        void pack(auto &, auto const &) const {}
        void validate(std::span<std::span<double const> const> input, auto const &,
            auto const &sizes, dist::Result &) const {
            for (std::size_t i = 0; i < input.size(); ++i) {
                auto const extra = input[i].size() - sizes[i];
                if (extra == loss.size() + 1 && input[i].back() == 1.)
                    limited = true;
                else if (extra != loss.size())
                    throw std::runtime_error("Incorrect DWD boundary payload");
            }
        }
        void commit(std::span<std::span<double const> const> input) const {
            for (auto row : input)
                for (std::size_t i = 0; i < loss.size(); ++i)
                    loss[i] += row[i];
        }
    };
}    // namespace owners

Step advance(OrbitMesh &mesh, amr::PeriodicGravity<OrbitMesh> &field, Settings const &s,
    double constant, double time, double until) {
    using namespace owners;
    if (dist::sites() == 1) {
        DeviceWork const device;
        auto const result = field.advanceBatch(time, until, 1, amr::TimeStepping::subcycle);
        device.report(mesh.cells(), result);
        auto const loss = outflow(mesh);
        return {result, loss[0], loss[1], loss[2]};
    }

    Loss loss{};
    bool limited = false;
    Job job{s.width, s.levels, s.regrid, s.length, constant, time, until, s.fraction,
        getOptions().burn.maxEnergyFraction};
    dist::Result result;
    std::exception_ptr failure;
    try {
        result = dist::distribute<dwdReactiveInterval_action, 3>(
            mesh.layout(), s.levels, true, coefficients, std::move(job),
            [&](Job local) { return run(std::move(local), &field); },
            [&](std::vector<double> &out, std::size_t p) {
                visit(mesh, p, [&](double const *src, std::size_t n) {
                    out.insert(out.end(), src, src + n);
                });
            },
            [&](std::span<double const> &in, std::size_t p) {
                visit(mesh, p, [&](double *dst, std::size_t n) {
                    std::copy_n(in.data(), n, dst);
                    in = in.subspan(n);
                });
            }, Boundary{loss, limited});
    } catch (...) {
        failure = std::current_exception();
    }
    if (failure) {
        // A late owner failure may follow the new James solve. Restore
        // outside the handler since the solve can suspend on HPX.
        try {
            field.restoreIsolated();
        } catch (...) {
            std::fprintf(stderr, "Failed to restore the isolated DWD gravity field\n");
        }
        std::rethrow_exception(failure);
    }
    field.refitIsolated(limited);
    return {result, loss[0], loss[1], loss[2]};
}
}    // namespace dwd
