#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/string.hpp>

#include "amr_noh_fv.hpp"
#include "amr_workers.hpp"
#include "options.hpp"

namespace amr::noh {

struct Job {
    Problem problem;
    int width, order;
    double end;
    bool output;
    int outputEvery, checkpointInterval;
    std::string restart;

    void serialize(auto& ar, unsigned) {
        ar & problem & width & order & end & output & outputEvery & checkpointInterval & restart;
    }
};

namespace {

struct Traffic {
    size_t bytes = 0, packets = 0, remoteFaces = 0, peakGhosts = 0, peakSlots = 0;
    size_t seam = 0, mixed = 0, mixedSeam = 0;
};

struct Front {
    double change = 0, x = 0;

    void add(double jump, double position) {
        if (jump > change || (jump == change && position < x)) {
            change = jump;
            x = position;
        }
    }
};

using Tube = reference::Tube<State>;

struct Diagnostics {
    double mass = 0, velocity = 0, pressure = 0;
    double minRho = std::numeric_limits<double>::max(), minP = minRho;
    double wallRho = 0, wallP = 0;
    double peak = 0, phase = 0, loss = 0;
    Front shock, contact;
    Traffic traffic;
};

// Stone et al. (2008), ApJS 178, §8.1. The positive family is stationary
// in the lab when the background flow cancels its unit propagation speed.
State acousticInitial(Problem problem) {
    double const drift = problem == Problem::standing ? -1. : 0.;
    double const sign = problem == Problem::left ? -1. : 1.;
    double const variance = 0.5 * waveAmplitude * waveAmplitude;
    auto mean = reference::gas<State>(1, drift, 0, 0.6);
    // Include the quadratic terms in the conserved integrals.
    mean[0] += sign * variance;
    mean[3] += (0.5 + drift * sign) * variance;
    return mean;
}

Diagnostics measureWave(Mesh const& mesh, double t, Traffic traffic) {
    // Weighted sine/cosine fit (Zechmeister & Kürster, A&A 496, 2009,
    // §2). Integrate each basis function over the actual leaf. On a
    // mixed grid a single uniform sinc and orthogonal modes would bias
    // both amplitude and phase. The mean is orthogonal over one period.
    double ss = 0, cc = 0, sc = 0, sy = 0, cy = 0;
    Diagnostics d;
    for (size_t p = 0; p < mesh.layout.size(); ++p) {
        if (!mesh.part.owns(p)) continue;
        auto const& [level, box] = mesh.layout[p];
        reference::Domain const domain(name(mesh.problem), mesh.width * refinementPower(level));
        double const h = domain.dx, z = reference::pi * h;
        double const sinc = std::sin(z) / z;
        for (int i = 0; i < box.volume(); ++i) {
            int const x = box.lowerBound(0) + i;
            auto const& u = mesh.cells[p][i];
            auto const ref = reference::profile<State>(domain, x, 0, t);
            double const pressure = u.getPressure();
            d.minRho = std::min(d.minRho, u[2]);
            d.minP = std::min(d.minP, pressure);
            d.peak = std::max(d.peak, u[2]);
            d.mass += h * std::abs(u[2] - ref[2]);
            d.velocity += h * std::abs(u[0] / u[2] - ref[0] / ref[2]);
            d.pressure = std::max(d.pressure, std::abs(pressure - ref.getPressure()));
            double const angle = 2 * reference::pi * domain.x(x);
            double const s = sinc * std::sin(angle), c = sinc * std::cos(angle);
            ss += h * s * s;
            cc += h * c * c;
            sc += h * s * c;
            sy += h * s * (u[2] - 1.);
            cy += h * c * (u[2] - 1.);
        }
    }
    std::vector<std::vector<double>> packets(distributed::sites());
    packets[0] = {ss, cc, sc, sy, cy, d.mass, d.velocity, d.pressure, d.minRho, d.minP, d.peak,
        double(traffic.bytes), double(traffic.packets), double(traffic.remoteFaces),
        double(traffic.peakGhosts), double(traffic.peakSlots), double(traffic.seam), double(traffic.mixed),
        double(traffic.mixedSeam)};
    Diagnostics result;
    auto& work = result.traffic;
    ss = cc = sc = sy = cy = 0;
    for (auto const& row : distributed::exchange(std::move(packets))) {
        if (row.empty()) continue;
        ss += row[0];
        cc += row[1];
        sc += row[2];
        sy += row[3];
        cy += row[4];
        result.mass += row[5];
        result.velocity += row[6];
        result.pressure = std::max(result.pressure, row[7]);
        result.minRho = std::min(result.minRho, row[8]);
        result.minP = std::min(result.minP, row[9]);
        result.peak = std::max(result.peak, row[10]);
        work.bytes += size_t(row[11]);
        work.packets += size_t(row[12]);
        work.remoteFaces += size_t(row[13]);
        work.peakGhosts = std::max(work.peakGhosts, size_t(row[14]));
        work.peakSlots = std::max(work.peakSlots, size_t(row[15]));
        work.seam += size_t(row[16]);
        work.mixed += size_t(row[17]);
        work.mixedSeam += size_t(row[18]);
    }
    if (distributed::rank() == 0) {
        double const det = ss * cc - sc * sc;
        double const sine = (cc * sy - sc * cy) / det;
        double const cosine = (ss * cy - sc * sy) / det;
        double const k = 2 * reference::pi;
        double const speed = mesh.problem == Problem::standing ? 0 : mesh.problem == Problem::left ? -1 : 1;
        result.phase = std::remainder(std::atan2(cosine, sine) + k * speed * t, k);
        result.loss = 1. - std::hypot(sine, cosine) / waveAmplitude;
    }
    return result;
}

Diagnostics measure(Mesh& mesh, double t, Traffic traffic, std::optional<Tube> const& tube) {
    if (acoustic(mesh.problem)) return measureWave(mesh, t, traffic);
    Diagnostics d;
    // Guermond et al., SIAM J. Sci. Comput. 40 (2018), §5.4, Table 4.
    // The fan can have the largest raw jumps on a coarse mesh. Estimate
    // the contact and shock at faces crossing the respective mid-state
    // densities and pressures, without using the expected positions.
    double const rhoMid = tube ? 0.5 * (tube->sample(tube->uStar)[2] + tube->rhoShock) : 0;
    double const pMid = tube ? 0.5 * (tube->pStar + Tube::pR) : 0;
    auto const observe = [&](State const& left, State const& right, double x) {
        double const pl = left.getPressure(), pr = right.getPressure();
        if (!tube || (pl >= pMid && pr < pMid)) d.shock.add(pl - pr, x);
        if (tube && left[2] >= rhoMid && right[2] < rhoMid)
            d.contact.add(left[2] - right[2], x);
    };
    exchangeMeans(mesh, mesh.cells);
    for (size_t p = 0; p < mesh.layout.size(); ++p) {
        if (!mesh.part.owns(p)) {
            continue;
        }
        auto const& [level, box] = mesh.layout[p];
        reference::Domain const domain(name(mesh.problem), mesh.width * refinementPower(level));
        auto const& cells = mesh.cells[p];
        for (int i = 0; i < int(cells.size()); ++i) {
            int const x = box.lowerBound(0) + i;
            auto const& u = cells[i];
            // Exact conserved mean over this leaf, including the cut cell.
            auto const ref = tube ? tube->cell(domain, x, t) : reference::profile<State>(domain, x, 0, t);
            double const rho = u.getDensity(), pressure = u.getPressure();
            d.minRho = std::min(d.minRho, rho);
            d.minP = std::min(d.minP, pressure);
            d.mass += domain.dx * std::abs(rho - ref.getDensity());
            d.velocity += domain.dx * std::abs(u[0] / rho - ref[0] / ref.getDensity());
            d.pressure = std::max(d.pressure, std::abs(pressure - ref.getPressure()));
            if (i) {
                observe(cells[i - 1], u, x * domain.dx);
            } else if (!x) {
                d.wallRho = rho;
                d.wallP = pressure;
            }
            if (tube && domain.x(x) > tube->x0)
                d.peak = std::max(d.peak, pressure / (State::kGammaMinusOne * rho));
        }
    }
    // Include drops on patch cuts. The left owner has the true coordinate
    // even when the right cell index has been remapped to a compact slot.
    for (auto const& [l, r, axis, half] : mesh.plan.interfaces) {
        if (mesh.part.owns(l.patch)) {
            auto const& [level, box] = mesh.layout[l.patch];
            observe(mesh.cells[l.patch][l.index], mesh.cells[r.patch][r.index],
                box.upperBound(0) * mesh.dx(level));
        }
    }
    // Diagnostics alone go to the console, in locality order.
    std::vector<std::vector<double>> packets(distributed::sites());
    packets[0] = {d.mass, d.velocity, d.pressure, d.minRho, d.minP, d.wallRho,
        d.wallP, d.shock.change, d.shock.x, double(traffic.bytes), double(traffic.packets),
        double(traffic.remoteFaces)};
    if (tube) packets[0].insert(packets[0].end(), {d.contact.change, d.contact.x, d.peak});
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
        all.wallRho += row[5];
        all.wallP += row[6];
        all.shock.add(row[7], row[8]);
        if (tube) {
            all.contact.add(row[12], row[13]);
            all.peak = std::max(all.peak, row[14]);
        }
        all.traffic.bytes += size_t(row[9]);
        all.traffic.packets += size_t(row[10]);
        all.traffic.remoteFaces += size_t(row[11]);
    }
    return all;
}

// On the three air tubes no face data are required by the diagnostics.
// Only the Einfeldt problem has an exact time-dependent reference.
Diagnostics measure(AirMesh const& mesh, double t, Traffic traffic,
    std::optional<reference::Tube<Air>> const& exact) {
    Diagnostics d;
    for (size_t p = 0; p < mesh.layout.size(); ++p) {
        if (!mesh.part.owns(p)) continue;
        auto const& [level, box] = mesh.layout[p];
        reference::Domain const domain(name(mesh.problem), mesh.width * refinementPower(level));
        for (int i = 0; i < box.volume(); ++i) {
            auto const& u = mesh.cells[p][i];
            double const rho = u[2], pressure = u.getPressure();
            d.minRho = std::min(d.minRho, rho);
            d.minP = std::min(d.minP, pressure);
            d.peak = std::max(d.peak, rho);
            if (exact) {
                auto const ref = exact->cell(domain, box.lowerBound(0) + i, t);
                d.mass += domain.dx * std::abs(rho - ref[2]);
                d.velocity += domain.dx * std::abs(u[0] / rho - ref[0] / ref[2]);
                d.pressure = std::max(d.pressure, std::abs(pressure - ref.getPressure()));
            }
        }
    }
    std::vector<std::vector<double>> packets(distributed::sites());
    packets[0] = {d.minRho, d.minP, d.peak, double(traffic.bytes), double(traffic.packets),
        double(traffic.remoteFaces), double(traffic.peakGhosts), double(traffic.peakSlots)};
    if (exact) packets[0].insert(packets[0].end(), {d.mass, d.velocity, d.pressure});
    Diagnostics result;
    auto& totals = result.traffic;
    for (auto const& row : distributed::exchange(std::move(packets))) {
        if (row.empty()) continue;
        result.minRho = std::min(result.minRho, row[0]);
        result.minP = std::min(result.minP, row[1]);
        result.peak = std::max(result.peak, row[2]);
        totals.bytes += size_t(row[3]);
        totals.packets += size_t(row[4]);
        totals.remoteFaces += size_t(row[5]);
        totals.peakGhosts = std::max(totals.peakGhosts, size_t(row[6]));
        totals.peakSlots = std::max(totals.peakSlots, size_t(row[7]));
        if (exact) {
            result.mass += row[8];
            result.velocity += row[9];
            result.pressure = std::max(result.pressure, row[10]);
        }
    }
    return result;
}

// Exact initial integrals, independent of the AMR layout or restart.
Air initialAir(Problem problem) {
    if (problem == Problem::rarefaction)
        return 0.5 * (reference::gas<Air>(1, -2, 0, 0.4) + reference::gas<Air>(1, 2, 0, 0.4));
    if (problem == Problem::blasts)
        return reference::gas<Air>(1, 0, 0, 0.1 * 1000 + 0.8 * 0.01 + 0.1 * 100);
    // Integrate 1 + 0.2 sin(5x) on [-4,5] in the stationary state.
    double const mass = 9 + 0.04 * (std::cos(20.) - std::cos(25.));
    return reference::shuInflow<Air>() + reference::gas<Air>(mass, 0, 0, 9);
}

template <class Gas>
void report(LineMesh<Gas>& mesh, History const& h, int order, Traffic traffic) {
    auto const total = totals(mesh);
    std::optional<reference::Tube<Gas>> tube;
    Gas initial;
    if constexpr (std::is_same_v<Gas, Air>) {
        if (mesh.problem == Problem::rarefaction) tube.emplace(true);
        initial = initialAir(mesh.problem);
    } else if (acoustic(mesh.problem)) {
        initial = acousticInitial(mesh.problem);
    } else {
        if (mesh.problem == Problem::leblanc) tube.emplace(false);
        initial = tube ? tube->x0 * tube->sample(-tube->a0) +
            (9. - tube->x0) * tube->sample(tube->shock) : reference::nohWallInflow<State>();
    }
    Integral error{};
    for (size_t f = 0; f < error.size(); ++f) {
        error[f] = total[f] - initial[f] - h.wall[f] + h.inlet[f];
        if (!(std::abs(error[f]) <= 1e-9 * std::max(1., std::abs(total[f])))) {
            throw std::runtime_error("1D FV failed its integrated boundary budget");
        }
    }
    auto const d = measure(mesh, h.time, traffic, tube);
    if (distributed::rank()) {
        return;
    }
    size_t cells = 0;
    for (auto const& patch : mesh.layout) {
        cells += patch.box.volume();
    }
    std::printf("case=%s amr=1 steps=%d t=%.15g nx=%d order=%d sites=%zu patches=%zu cells=%zu"
                " updates=%zu regrids=%zu refined=%zu coarsened=%zu migrated=%zu"
                " remote_cf_faces=%zu stage_bytes=%zu stage_packets=%zu"
                " mass=%.15g energy=%.15g momentum=%.15g",
        name(mesh.problem), h.cycle, h.time, mesh.width, order, distributed::sites(), mesh.layout.size(), cells,
        size_t(h.updates), size_t(h.regrids), size_t(h.refined), size_t(h.coarsened), size_t(h.migrated),
        d.traffic.remoteFaces, d.traffic.bytes, d.traffic.packets, total[2], total[3], total[0]);
    std::printf(mesh.problem != Problem::wall ?
        " left_mass=%.15g left_energy=%.15g left_momentum=%.15g"
        " right_mass=%.15g right_energy=%.15g right_momentum=%.15g" :
        " wall_mass=%.15g wall_energy=%.15g wall_impulse=%.15g"
        " inlet_mass=%.15g inlet_energy=%.15g inlet_momentum=%.15g",
        h.wall[2], h.wall[3], h.wall[0], h.inlet[2], h.inlet[3], h.inlet[0]);
    std::printf(" boundary_mass=%.15g boundary_energy=%.15g mass_error=%.6g energy_error=%.6g"
                " momentum_error=%.6g rho_min=%.9g p_min=%.9g",
        h.wall[2] - h.inlet[2], h.wall[3] - h.inlet[3], error[2], error[3], error[0], d.minRho, d.minP);
    double const extent = length(mesh.problem);
    if constexpr (std::is_same_v<Gas, Air>) {
        std::printf(" rho_max=%.9g peak_ghost_cells=%zu peak_field_bytes=%zu",
            d.peak, d.traffic.peakGhosts, d.traffic.peakSlots * sizeof(Gas) * (order + 1));
        if (tube) {
            std::printf(" rho_star=%.12g p_star=%.12g", tube->sample(0.)[2], tube->pStar);
        }
    } else if (acoustic(mesh.problem)) {
        std::printf(" rho_max=%.12g peak_ghost_cells=%zu peak_field_bytes=%zu"
                    " remote_seam_faces=%zu mixed_faces=%zu remote_mixed_seam_faces=%zu"
                    " phase_error=%.12g amplitude_loss=%.12g",
            d.peak, d.traffic.peakGhosts, d.traffic.peakSlots * sizeof(Gas) * (order + 1),
            d.traffic.seam, d.traffic.mixed, d.traffic.mixedSeam, d.phase, d.loss);
    } else if (tube) {
        std::printf(" shock_x=%.12g shock_exact=%.12g contact_x=%.12g contact_exact=%.12g e_overshoot=%.9g",
            d.shock.x, tube->x0 + h.time * tube->shock, d.contact.x, tube->x0 + h.time * tube->uStar,
            d.peak - tube->pStar / (State::kGammaMinusOne * tube->rhoShock));
    } else {
        std::printf(" rho_wall=%.12g p_wall=%.12g shock_x=%.12g shock_exact=%.12g wall_impulse_exact=%.15g",
            d.wallRho, d.wallP, d.shock.x, h.time * reference::nohWallSpeed(),
            h.time * reference::nohWallPost<State>().getPressure());
    }
    if (tube || !air(mesh.problem))
        std::printf(" rho_l1=%.9g velocity_l1=%.9g pressure_linf=%.9g", d.mass / extent, d.velocity / extent, d.pressure);
    std::printf(" tau_uses=%zu samples=%zu retries=%zu\n", size_t(h.tauUses), size_t(h.samples), size_t(h.retries));
}

}    // namespace

template <class Gas>
distributed::WorkerReply evolve(Job const& job) {
    History h;
    std::string const prefix(name(job.problem));
    auto mesh = job.restart.empty() ? initial<Gas>(job.width, job.problem) :
        readCheckpoint<Gas>(job.width, job.order, job.restart, job.end, h, job.problem);
    int const interval = getOptions().amr.regridInterval;
    Traffic traffic;
    auto const snapshot = [&]() {
        report(mesh, h, job.order, traffic);
        if (job.output) {
            auto const suffix = h.time < job.end ? "." + std::to_string(h.cycle) : "";
            writeCheckpoint(mesh, h, job.order, prefix + suffix + ".h5");
        }
    };
    if (h.time >= job.end || (!h.cycle && job.output && job.outputEvery)) {
        snapshot();
    }
    std::optional<LineStepper<Gas>> step;
    size_t remote = 0, seam = 0, mixed = 0, mixedSeam = 0;
    while (h.time < job.end) {
        if (!step) {
            step.emplace(mesh, job.order);
            if (air(mesh.problem) || acoustic(mesh.problem)) {
                size_t ghosts = 0, slots = 0;
                for (size_t p = 0; p < mesh.layout.size(); ++p) {
                    slots += mesh.cells[p].size();
                    if (!mesh.part.owns(p)) ghosts += mesh.cells[p].size();
                }
                traffic.peakGhosts = std::max(traffic.peakGhosts, ghosts);
                traffic.peakSlots = std::max(traffic.peakSlots, slots);
            }
            remote = seam = mixed = mixedSeam = 0;
            for (auto const& face : mesh.plan.interfaces) {
                if (!mesh.part.owns(face.left.patch)) continue;
                mixed += face.half >= 0;
                if (mesh.part.owns(face.right.patch)) continue;
                remote += face.half >= 0;
                auto const& left = mesh.layout[face.left.patch];
                // Count the intersection on the same owned +x interface,
                // once per accepted step irrespective of RK stage count.
                if (left.box.upperBound(0) == mesh.width * refinementPower(left.level)) {
                    ++seam;
                    mixedSeam += face.half >= 0;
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
        traffic.seam += seam;
        traffic.mixed += mixed;
        traffic.mixedSeam += mixedSeam;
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
            writeCheckpoint(mesh, h, job.order, prefix + "." + std::to_string(h.cycle) + ".chk.h5");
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

distributed::WorkerReply worker(Job job) {
    return air(job.problem) ? evolve<Air>(job) : evolve<State>(job);
}

}    // namespace amr::noh

HPX_PLAIN_ACTION(amr::noh::worker, amrNohWorker_action);

namespace problems {

namespace {

void runTube(Run const& run, amr::noh::Problem problem) {
    namespace d = amr::distributed;
    auto const& opts = getOptions().amr;
    bool const wall = problem == amr::noh::Problem::wall;
    using amr::noh::Problem;
    bool const inRange = wall ? run.finalTime * literature_hydro::nohWallSpeed() <= 1 :
        run.finalTime <= (amr::noh::acoustic(problem) ? 1. : problem == Problem::leblanc ? 6. : problem == Problem::rarefaction ? 0.15 :
            problem == Problem::blasts ? 0.038 : 1.8);
    if (run.name != amr::noh::name(problem) || run.srhd || run.integrator != "rk" ||
        (run.order != 1 && run.order != 2) || opts.subcycle || opts.regridByFineStep || opts.levels < 1 ||
        run.width < 4 || !amr::fitsHierarchy<1>(run.width, opts.levels) ||
        opts.blockSize < 2 || opts.blockSize % 2 || run.width % opts.blockSize ||
        opts.regridInterval < 0 || run.outputEvery < 0 || run.checkpointInterval < 0 ||
        !(run.finalTime > 0 && inRange)) {
        throw std::invalid_argument("Invalid synchronized 1D FV run");
    }
    amr::noh::Job job{problem, run.width, run.order, run.finalTime, run.output,
        run.outputEvery, run.checkpointInterval, run.restart};
    if (d::sites() == 1) {
        amr::noh::worker(std::move(job));
        return;
    }
    if (!opts.distributed) {
        throw std::invalid_argument("Multiple 1D FV localities require amr.distributed");
    }
    d::execute<amrNohWorker_action>(std::vector<amr::noh::Job>(d::sites(), job), amr::noh::worker);
}

}    // namespace

void runAmrNoh(Run const& run) {
    runTube(run, amr::noh::Problem::wall);
}

void runAmrLeBlanc(Run const& run) {
    runTube(run, amr::noh::Problem::leblanc);
}

void runAmrTube(Run const& run) {
    using amr::noh::Problem;
    for (auto problem : {Problem::rarefaction, Problem::blasts, Problem::shu}) {
        if (run.name == amr::noh::name(problem)) return runTube(run, problem);
    }
    throw std::invalid_argument("Unknown 1D air tube");
}

void runAmrAcoustic(Run const& run) {
    using amr::noh::Problem;
    for (auto problem : {Problem::left, Problem::right, Problem::standing}) {
        if (run.name == amr::noh::name(problem)) return runTube(run, problem);
    }
    throw std::invalid_argument("Unknown periodic 1D acoustic problem");
}

}    // namespace problems
