#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/string.hpp>

#include "amr_planar_fv.hpp"
#include "amr_planar_layout.hpp"
#include "amr_planar_report.hpp"
#include "amr_workers.hpp"
#include "literature_hydro_fv.hpp"

namespace amr::planar {

struct Job {
    std::string name;
    int width;
    double end;
    bool output;

    void serialize(auto& ar, unsigned) {
        ar & name & width & end & output;
    }
};

namespace {

namespace ref = problems::literature_hydro;
using physical::Domains;
using physical::localPhase;
using physical::Mesh;
using physical::Report;
using physical::Stepper;
using Index = PointD<2>;
using Packets = std::vector<std::vector<double>>;

struct Diagnostics {
    double kineticY = 0, maxVy = 0;
    double peak = 0, peakX = 0, symmetry = 0, px = 0, py = 0, rho = 0, velocity = 0, pressure = 0;
    std::size_t bytes = 0, buffers = 0;

    void maximum(double r, double x) {
        if (r > peak || (r == peak && x < peakX)) {
            peak = r;
            peakX = x;
        }
    }
};

// The seed commutes with x/y interchange. Compare each pair once, in
// patch order, including pairs crossing a locality boundary.
template <class State>
void pairs(Mesh<State> const& mesh, auto const& visit) {
    int const b = getOptions().amr.blockSize;
    Region<2> const tiles(2 * mesh.width / b);
    std::vector<int> ids(tiles.volume(), -1);
    auto const key = [&](int x, int y, int level) {
        return tiles.flatten(Index{(x / b) << (1 - level), (y / b) << (1 - level)});
    };
    for (int p = 0; p < int(mesh.layout.size()); ++p) {
        auto const& [l, box] = mesh.layout[p];
        ids[key(box.lowerBound(0), box.lowerBound(1), l)] = p;
    }
    for (int p = 0; p < int(mesh.layout.size()); ++p) {
        auto const& [l, box] = mesh.layout[p];
        int const q = ids[key(box.lowerBound(1), box.lowerBound(0), l)];
        if (q < 0 || mesh.layout[q].level != l) throw std::logic_error("Asymmetric implosion refinement");
        if (p > q) continue;
        int const n = mesh.width << l;
        forEach(box, [&](Index const& x) {
            if (p == q && x[0] >= x[1]) return;
            Cell const a{p, int(box.flatten(x))};
            Cell const other{q, int(mesh.layout[q].box.flatten(Index{x[1], x[0]}))};
            visit(a, other, 2. / (n * n));
        });
    }
}

// With CSV output, all remote fields have already arrived on the root.
// A silent run transmits only the densities needed for off-owner symmetry
// comparisons and a small diagnostics packet per remote locality.
template <class State>
Diagnostics diagnostics(Job const& job, Mesh<State> const& mesh, Domains const& domains, Report<State> const& r) {
    Diagnostics out;
    bool const implosion = job.name == "implosion";
    bool const rt = job.name == "rayleigh_taylor";
    bool const compact = job.name == "double_mach" || job.name == "keplerian_disk";
    auto const& part = mesh.part;
    auto const read = [&](Cell c) { return r.value(mesh, c); };
    auto const sample = [&] {
        for (int p = 0; p < int(mesh.layout.size()); ++p) {
            if (!job.output && !part.owns(p)) continue;
            auto const& [l, box] = mesh.layout[p];
            auto const& d = domains[l];
            double const weight = 1. / (d.nx * d.ny);
            forEach(box, [&](Index const& x) {
                auto const u = read({p, int(box.flatten(x))});
                double const rho = u.getDensity();
                out.maximum(rho, d.x(x[0]));
                if (rt) {
                    double const vy = u[1] / rho;
                    out.maxVy = std::max(out.maxVy, std::abs(vy));
                    out.kineticY += 0.5 * weight * u[1] * vy;
                } else if (implosion) {
                    // Same triangle and strict outward momentum cut as the
                    // native core_outflow_angle_deg, weighted by cell area.
                    if (d.x(x[0]) + d.y(x[1]) < 0.15 && u[0] > 0 && u[1] > 0) {
                        out.px += weight * u[0];
                        out.py += weight * u[1];
                    }
                } else if (!compact) {
                    auto const exact = physical::profile<State>(d, x, job.end);
                    double const den = exact.getDensity();
                    out.rho += weight * std::abs(rho - den);
                    out.velocity += weight * std::hypot(u[0] / rho - exact[0] / den, u[1] / rho - exact[1] / den);
                    out.pressure = std::max(out.pressure, std::abs(u.getPressure() - exact.getPressure()));
                }
            });
        }
    };
    if (job.output || distributed::sites() == 1) {
        if (distributed::rank()) return out;
        sample();
        if (implosion)
            pairs(mesh, [&](Cell a, Cell b, double weight) {
                out.symmetry += weight * std::abs(read(a).getDensity() - read(b).getDensity());
            });
        return out;
    }
    Packets send;
    localPhase([&] {
        sample();
        send.resize(distributed::sites());
        if (!implosion) return;
        pairs(mesh, [&](Cell a, Cell b, double weight) {
            if (!part.owns(a.patch)) return;
            double const rho = read(a).getDensity();
            if (part.owns(b.patch)) out.symmetry += weight * std::abs(rho - read(b).getDensity());
            else send[part.owner(b.patch)].push_back(rho);
        });
        for (auto const& packet : send) {
            out.bytes += packet.size() * sizeof(double);
            out.buffers += !packet.empty();
        }
    });
    if (implosion) {
        auto const incoming = distributed::exchange(std::move(send));
        localPhase([&] {
            std::vector<std::size_t> pos(incoming.size());
            pairs(mesh, [&](Cell a, Cell b, double weight) {
                if (part.owns(a.patch) || !part.owns(b.patch)) return;
                auto const peer = part.owner(a.patch);
                out.symmetry += weight * std::abs(incoming[peer].at(pos[peer]++) - read(b).getDensity());
            });
            for (std::size_t s = 0; s < pos.size(); ++s)
                if (pos[s] != incoming[s].size()) throw std::runtime_error("Missing symmetry comparison");
            send.clear();
            send.resize(incoming.size());
        });
    }
    localPhase([&] {
        if (!distributed::rank()) return;
        if (compact)
            send[0] = {out.peak, out.peakX};
        else if (rt)
            send[0] = {out.peak, out.peakX, out.kineticY, out.maxVy};
        else
            send[0] = {out.peak, out.peakX, out.symmetry, out.px, out.py, out.rho, out.velocity,
                out.pressure, double(out.bytes), double(out.buffers)};
    });
    for (auto const& row : distributed::exchange(std::move(send))) {
        if (row.empty()) continue;
        out.maximum(row.at(0), row.at(1));
        if (rt || compact) {
            if (rt) {
                out.kineticY += row.at(2);
                out.maxVy = std::max(out.maxVy, row.at(3));
            }
            out.bytes += row.size() * sizeof(double);
            ++out.buffers;
            continue;
        }
        out.symmetry += row.at(2);
        out.px += row.at(3);
        out.py += row.at(4);
        out.rho += row.at(5);
        out.velocity += row.at(6);
        out.pressure = std::max(out.pressure, row.at(7));
        out.bytes += std::size_t(row.at(8)) + row.size() * sizeof(double);
        out.buffers += std::size_t(row.at(9)) + 1;
    }
    return out;
}

template <class State>
void output(Job const& job, Mesh<State> const& mesh, Domains const& domains, Report<State> const& r) {
    std::ofstream csv;
    csv.exceptions(std::ios::badbit | std::ios::failbit);
    csv.open(job.name + ".csv");
    bool const noh = job.name == "noh";
    bool const disk = job.name == "keplerian_disk";
    csv << "time,x,y,rho,vx,vy,p,energy,tau,specific_internal_energy,using_tau";
    if (noh || disk) csv << ",rho_reference,vx_reference,vy_reference,p_reference";
    if (disk) csv << ",r,specific_angular_momentum,circular_velocity";
    csv << ",level,dx\n" << std::setprecision(17);
    for (int p = 0; p < int(mesh.layout.size()); ++p) {
        auto const& [level, box] = mesh.layout[p];
        auto const& d = domains[level];
        forEach(box, [&](Index const& x) {
            State const u = r.value(mesh, Cell{p, int(box.flatten(x))});
            double const rho = u.getDensity(), pressure = u.getPressure();
            csv << job.end << ',' << d.x(x[0]) << ',' << d.y(x[1]) << ','
                << rho << ',' << u[0] / rho << ',' << u[1] / rho << ','
                << pressure << ',' << u.getEnergy() << ',' << u.getTau() << ','
                << pressure / (State::kGammaMinusOne * rho) << ',' << u.useTau(u.energyResidual(1 / rho));
            if (noh || disk) {
                auto const q = physical::profile<State>(d, x, job.end);
                double const den = q.getDensity();
                csv << ',' << den << ',' << q[0] / den << ',' << q[1] / den
                    << ',' << q.getPressure();
            }
            if (disk) {
                double const xx = d.x(x[0]), yy = d.y(x[1]);
                double const radius = std::sqrt(xx * xx + yy * yy);
                csv << ',' << radius << ',' << (xx * u[1] - yy * u[0]) / rho
                    << ',' << radius * ref::omega(xx, yy);
            }
            csv << ',' << level << ',' << d.dx << '\n';
        });
    }
    csv.close();
}

template <class State>
void report(Job const& job, Mesh<State> const& mesh, Domains const& domains, Report<State> const& r,
    Diagnostics const& diag, int cycles, std::size_t retries) {
    bool const noh = job.name == "noh";
    bool const rt = job.name == "rayleigh_taylor";
    bool const mach = job.name == "double_mach";
    bool const disk = job.name == "keplerian_disk";
    std::array<double, 4> boundary{};
    for (int i = 0; i < 4; ++i) {
        auto const& f = r.flux[i];
        if (!std::ranges::all_of(f, [](double v) { return std::isfinite(v); }))
            throw std::runtime_error("Nonfinite planar FV boundary flux");
        if (!mach && !disk && (noh ? !(i % 2 ? f[2] < 0 && f[3] < 0 : f[2] > 0 && f[3] > 0) :
                f[2] != 0 || f[3] != 0))
            throw std::runtime_error("Invalid planar FV boundary flux");
        for (int k = 0; k < 4; ++k) boundary[k] += i % 2 ? -f[k] : f[k];
    }
    for (int k = 0; k < 4; ++k) {
        double const scale = std::max({1., std::abs(r.initial[k]), std::abs(r.final[k]), std::abs(boundary[k])});
        if (!(std::isfinite(scale) && std::abs(r.error[k]) <= 1.e-9 * scale))
            throw std::runtime_error("Planar FV budget mismatch");
    }
    if (rt && std::abs(r.impulse - job.end * problems::kRayleighTaylorGravity * r.initial[2]) > 1.e-9)
        throw std::runtime_error("Planar gravity impulse mismatch");
    if (disk && !(r.disk.annulus > 0)) throw std::runtime_error("Empty Keplerian diagnostic annulus");
    if (job.output) output(job, mesh, domains, r);
    std::printf("case=%s steps=%d t=%.17g nx=%d ny=%d order=1 gamma=%.12g mass=%.17g energy=%.17g"
                " boundary_mass=%.17g boundary_energy=%.17g work=%.17g mass_error=%.9g energy_error=%.9g"
                " rho_min=%.9g p_min=%.9g rho_max=%.9g rho_peak_x=%.9g tau_uses=%zu samples=%zu retries=%zu",
        job.name.c_str(), cycles, job.end, domains[0].nx, domains[0].ny, State::kGamma, r.final[2],
        r.final[3], boundary[2], boundary[3], r.work, r.error[2], r.error[3], r.minRho, r.minP, r.maxRho,
        diag.peakX, r.fallback, r.cells * cycles, retries);
    for (int d = 0; d < 2; ++d) {
        char const axis = "xy"[d];
        std::printf(" m%c=%.17g boundary_m%c=%.17g m%c_error=%.9g", axis, r.final[d],
            axis, boundary[d], axis, r.error[d]);
        for (int s : {0, 1}) {
            auto const& flux = r.flux[2 * d + s];
            std::printf(" %c%d_mass=%.17g %c%d_energy=%.17g %c%d_normal=%.17g",
                axis, s, flux[2], axis, s, flux[3], axis, s, flux[d]);
        }
    }
    if (mach)
        std::printf(" shock_top_x=%.17g", ref::machFront(1, job.end));
    else if (disk)
        std::printf(" gravity_impulse_x=%.17g gravity_impulse_y=%.17g angular_momentum=%.17g"
                    " angular_change=%.17g circular_speed_l1=%.17g rho_l1=%.17g velocity_l1=%.17g pressure_linf=%.17g",
            r.impulseX, r.impulse, r.disk.angular, r.disk.angular - r.disk.initial,
            r.disk.circular / r.disk.annulus, r.disk.rho, r.disk.velocity, r.disk.pressure);
    else if (rt)
        std::printf(" gravity_impulse=%.17g max_abs_vy=%.17g kinetic_y=%.17g",
            r.impulse, diag.maxVy, diag.kineticY);
    else if (noh)
        std::printf(" shock_radius_exact=%.9g rho_l1=%.9g velocity_l1=%.9g pressure_linf=%.9g",
            job.end / 3, diag.rho, diag.velocity, diag.pressure);
    else {
        std::printf(" symmetry_l1=%.9g", diag.symmetry);
        if (diag.px + diag.py > 0)
            std::printf(" core_outflow_angle_deg=%.9g", 180 / ref::pi * std::atan2(diag.py, diag.px));
    }
    std::printf(" localities=%zu cells=%zu fine_cells=%zu updates=%zu remote_cells=%zu remote_updates=%zu"
                " remote_faces=%zu remote_cf=%zu halo_bytes=%zu halo_buffers=%zu report_bytes=%zu report_buffers=%zu"
                " diagnostic_bytes=%zu diagnostic_buffers=%zu\n",
        distributed::sites(), r.cells, r.fine, r.cells * cycles, r.remote, r.remote * cycles, r.faces, r.cf,
        r.bytes, r.packets, r.reportBytes, r.reportPackets, diag.bytes, diag.buffers);
}

template <class State>
distributed::WorkerReply evolve(Job const& job, Domains const& domains) {
    std::optional<Mesh<State>> mesh;
    std::optional<Stepper<State>> step;
    localPhase([&] {
        mesh.emplace(job.width, layout(job.width, job.name),
            job.name == "rayleigh_taylor" ? physical::rtTopology<2> : physical::topology<2>,
            job.name == "double_mach" ? 4 : 1);
        for (int p = 0; p < int(mesh->layout.size()); ++p) {
            if (!mesh->part.owns(p)) continue;
            auto const& [l, box] = mesh->layout[p];
            forEach(box, [&](Index const& x) {
                auto const u = physical::profile<State>(domains[l], x);
                if (!u.sanityCheck() || !(u.getPressure() > 0))
                    throw std::runtime_error("Invalid initial planar state");
                mesh->cells[p][box.flatten(x)] = u;
            });
        }
        step.emplace(*mesh, domains);
    });
    int cycles = 0;
    double time = 0;
    while (time < job.end) {
        if (cycles == std::numeric_limits<int>::max())
            throw std::runtime_error("Planar FV cycle limit");
        double const left = job.end - time;
        double const dt = step->advance(time, left);
        time = dt >= left ? job.end : time + dt;
        ++cycles;
    }
    step->releaseScratch();
    Report<State> result;
    // Silent diagnostics need an exchange. Complete it before root-only
    // report decoding, so even a malformed final report cannot strand peers.
    Diagnostics diag;
    if (!job.output) diag = diagnostics(job, *mesh, domains, result);
    result.collect(*mesh, *step, domains, job.output);
    if (job.output) diag = diagnostics(job, *mesh, domains, result);
    if (!distributed::rank()) report(job, *mesh, domains, result, diag, cycles, step->retries);
    distributed::WorkerReply reply{};
    reply.result.time = time;
    reply.result.cycles = cycles;
    reply.result.updates = result.cells * cycles;
    return reply;
}

}    // namespace

distributed::WorkerReply worker(Job job) {
    std::optional<Domains> domains;
    localPhase([&] {
        domains.emplace(Domains{ref::Domain(job.name, job.width), ref::Domain(job.name, 2 * job.width)});
    });
    if (domains->front().monatomic()) return evolve<ref::Monatomic>(job, *domains);
    return evolve<ref::Air>(job, *domains);
}

}    // namespace amr::planar

HPX_PLAIN_ACTION(amr::planar::worker, amrPlanarFvWorker_action);

namespace problems {

void runAmrPlanarFv(Run const& run) {
    namespace d = amr::distributed;
    auto const& a = getOptions().amr;
    bool const noh = run.name == "noh";
    bool const rt = run.name == "rayleigh_taylor";
    bool const mach = run.name == "double_mach";
    bool const disk = run.name == "keplerian_disk";
    double const end = disk ? 6.3302505361864325 : mach ? 0.2 : rt ? 5 : noh ? 0.6 : 2.5;
    if ((!noh && !rt && !mach && !disk && run.name != "implosion") ||
        run.srhd || run.integrator != "rk" || run.order != 1 ||
        !run.restart.empty() || run.outputEvery || run.width < 4 || run.width > (rt || mach || disk ? 64 : 256) ||
        a.layout != "octree" || a.levels != 1 || a.ratio != 2 || a.subcycle || a.regridInterval ||
        a.regridByFineStep || a.batchCycles || a.partition != AmrPartition::level ||
        !(run.finalTime > 0 && run.finalTime <= end))
        throw std::invalid_argument("Invalid synchronized planar FV run");
    amr::planar::Job job{std::string(run.name), run.width, run.finalTime, run.output};
    if (d::sites() == 1) {
        amr::planar::worker(std::move(job));
        return;
    }
    if (!a.distributed) throw std::invalid_argument("Multiple planar FV localities require amr.distributed");
    d::execute<amrPlanarFvWorker_action>(
        std::vector<amr::planar::Job>(d::sites(), job), amr::planar::worker);
}

}    // namespace problems
