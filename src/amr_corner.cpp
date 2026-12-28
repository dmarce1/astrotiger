#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/string.hpp>

#include "amr_corner_fv.hpp"
#include "amr_workers.hpp"
#include "options.hpp"

namespace amr::corner {

struct Job {
    int width, order;
    double end;
    bool output;
    int outputEvery, checkpointInterval;
    std::string restart;

    void serialize(auto& ar, unsigned) {
        ar & width & order & end & output & outputEvery & checkpointInterval & restart;
    }
};

namespace {

struct Traffic {
    size_t bytes = 0, packets = 0, remoteFaces = 0;
};

struct Diagnostics {
    double mass = 0, velocity = 0, pressure = 0;
    double minRho = std::numeric_limits<double>::max(), minP = minRho, maxRho = 0;
    Traffic traffic;
};

Diagnostics measure(Mesh const& mesh, double t, Traffic traffic) {
    Diagnostics d;
    for (int p = 0; p < int(mesh.layout.size()); ++p) {
        if (!mesh.part.owns(p)) {
            continue;
        }
        auto const& domain = mesh.domains[mesh.layout[p].level];
        double const area = domain.dx * domain.dx;
        auto const& cells = mesh.cells[p];
        for (int i = 0; i < int(cells.size()); ++i) {
            auto const x = mesh.point({p, i});
            auto const& u = cells[i];
            auto const ref = problems::literature_hydro::cellProfile<State>(domain, x[0], x[1], 0, t);
            double const rho = u.getDensity(), pressure = u.getPressure();
            d.minRho = std::min(d.minRho, rho);
            d.maxRho = std::max(d.maxRho, rho);
            d.minP = std::min(d.minP, pressure);
            d.mass += area * std::abs(rho - ref.getDensity());
            d.velocity += area * std::hypot(u[0] / rho - ref[0] / ref.getDensity(),
                u[1] / rho - ref[1] / ref.getDensity());
            d.pressure = std::max(d.pressure, std::abs(pressure - ref.getPressure()));
        }
    }
    std::vector<std::vector<double>> packets(distributed::sites());
    packets[0] = {d.mass, d.velocity, d.pressure, d.minRho, d.minP, d.maxRho,
        double(traffic.bytes), double(traffic.packets), double(traffic.remoteFaces)};
    Diagnostics all;
    for (auto const& row : distributed::exchange(std::move(packets))) {
        if (row.empty()) {
            continue;
        }
        all.mass += row[0];
        all.velocity += row[1];
        all.pressure = std::max(all.pressure, row[2]);
        all.minRho = std::min(all.minRho, row[3]);
        all.minP = std::min(all.minP, row[4]);
        all.maxRho = std::max(all.maxRho, row[5]);
        all.traffic.bytes += size_t(row[6]);
        all.traffic.packets += size_t(row[7]);
        all.traffic.remoteFaces += size_t(row[8]);
    }
    return all;
}

void report(Mesh const& mesh, History const& h, int order, Traffic traffic) {
    auto const total = totals(mesh);
    Integral error{};
    for (size_t f = 0; f < error.size(); ++f) {
        error[f] = total[f] - h.initial[f] - h.wall[f] + h.inlet[f];
        if (!(std::abs(error[f]) <= 1e-9 * std::max(1., std::abs(total[f])))) {
            throw std::runtime_error("Noh corner failed its integrated boundary budget");
        }
    }
    auto const d = measure(mesh, h.time, traffic);
    if (distributed::rank()) {
        return;
    }
    size_t cells = 0;
    for (auto const& patch : mesh.layout) {
        cells += patch.box.volume();
    }
    std::printf("case=noh_corner amr=1 steps=%d t=%.15g nx=%d order=%d sites=%zu patches=%zu cells=%zu"
                " updates=%zu regrids=%zu refined=%zu coarsened=%zu migrated=%zu"
                " remote_cf_faces=%zu stage_bytes=%zu stage_packets=%zu"
                " mass=%.15g energy=%.15g wall_mass=%.15g wall_energy=%.15g"
                " wall_mx=%.15g wall_my=%.15g inlet_mass=%.15g inlet_energy=%.15g"
                " inlet_mx=%.15g inlet_my=%.15g boundary_mass=%.15g boundary_energy=%.15g"
                " mass_error=%.6g energy_error=%.6g momentum_x_error=%.6g momentum_y_error=%.6g"
                " rho_min=%.9g p_min=%.9g rho_max=%.9g shock_radius_exact=%.12g"
                " rho_l1=%.9g velocity_l1=%.9g pressure_linf=%.9g tau_uses=%zu samples=%zu retries=%zu\n",
        h.cycle, h.time, mesh.width, order, distributed::sites(), mesh.layout.size(), cells,
        size_t(h.updates), size_t(h.regrids), size_t(h.refined), size_t(h.coarsened), size_t(h.migrated),
        d.traffic.remoteFaces, d.traffic.bytes, d.traffic.packets,
        total[2], total[3], h.wall[2], h.wall[3], h.wall[0], h.wall[1], h.inlet[2], h.inlet[3],
        h.inlet[0], h.inlet[1], h.wall[2] - h.inlet[2], h.wall[3] - h.inlet[3],
        error[2], error[3], error[0], error[1], d.minRho, d.minP, d.maxRho, h.time / 3,
        d.mass, d.velocity, d.pressure, size_t(h.tauUses), size_t(h.samples), size_t(h.retries));
}

}    // namespace

distributed::WorkerReply worker(Job job) {
    History h;
    Mesh mesh = job.restart.empty() ? initial(job.width) :
        readCheckpoint(job.width, job.order, job.restart, job.end, h);
    if (job.restart.empty()) {
        h.initial = totals(mesh);
    }
    int const interval = getOptions().amr.regridInterval;
    Traffic traffic;
    auto const snapshot = [&]() {
        report(mesh, h, job.order, traffic);
        if (job.output) {
            auto const suffix = h.time < job.end ? "." + std::to_string(h.cycle) : "";
            writeCheckpoint(mesh, h, job.order, "noh_corner" + suffix + ".h5");
        }
    };
    if (h.time >= job.end || (!h.cycle && job.output && job.outputEvery)) {
        snapshot();
    }
    std::optional<Stepper> step;
    size_t remote = 0;
    while (h.time < job.end) {
        if (!step) {
            step.emplace(mesh, job.order);
            remote = 0;
            for (auto const& face : mesh.plan.interfaces) {
                if (face.half >= 0 && mesh.part.owns(face.left.patch) && !mesh.part.owns(face.right.patch)) {
                    ++remote;
                }
            }
        }
        double const remaining = job.end - h.time;
        size_t const bytes = mesh.part.bytes, packets = mesh.part.packets;
        if (step->advance(h, remaining) >= remaining) {
            h.time = job.end;
        }
        traffic.bytes += mesh.part.bytes - bytes;
        traffic.packets += mesh.part.packets - packets;
        traffic.remoteFaces += remote;
        if (interval && h.cycle % interval == 0) {
            auto const count = h.regrids;
            adapt(mesh, h);
            if (h.regrids != count) {
                step.reset();
            }
        }
        bool const last = h.time >= job.end;
        if (job.output && job.checkpointInterval &&
            (last || h.cycle % job.checkpointInterval == 0)) {
            writeCheckpoint(mesh, h, job.order, "noh_corner." + std::to_string(h.cycle) + ".chk.h5");
        }
        if (last || (job.output && job.outputEvery && h.cycle % job.outputEvery == 0)) {
            snapshot();
        }
    }
    distributed::WorkerReply reply{};
    reply.result.time = h.time;
    reply.result.cycles = h.cycle;
    reply.result.updates = h.updates;
    return reply;
}

}    // namespace amr::corner

HPX_PLAIN_ACTION(amr::corner::worker, amrCornerWorker_action);

namespace problems {

void runAmrCorner(Run const& run) {
    namespace d = amr::distributed;
    auto const& opts = getOptions().amr;
    if (run.name != "noh_corner" || run.srhd || run.integrator != "rk" ||
        (run.order != 1 && run.order != 2) || opts.subcycle || opts.levels < 1 ||
        run.width < 4 || !amr::fitsHierarchy<2>(run.width, opts.levels) ||
        opts.blockSize < 2 || opts.blockSize % 2 || run.width % opts.blockSize ||
        opts.regridInterval < 0 || run.outputEvery < 0 || run.checkpointInterval < 0 ||
        !(run.finalTime > 0 && run.finalTime <= 3)) {
        throw std::invalid_argument("Invalid synchronized 2D Noh corner run");
    }
    amr::corner::Job job{run.width, run.order, run.finalTime, run.output,
        run.outputEvery, run.checkpointInterval, run.restart};
    if (d::sites() == 1) {
        amr::corner::worker(std::move(job));
        return;
    }
    if (!opts.distributed) {
        throw std::invalid_argument("Multiple Noh corner localities require amr.distributed");
    }
    d::execute<amrCornerWorker_action>(std::vector<amr::corner::Job>(d::sites(), job), amr::corner::worker);
}

}    // namespace problems
