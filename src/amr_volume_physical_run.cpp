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

#include "amr_planar_report.hpp"
#include "amr_planar_step.hpp"
#include "amr_volume_physical_mesh.hpp"
#include "amr_volume_physical_run.hpp"
#include "amr_workers.hpp"
#include "literature_hydro_fv.hpp"

namespace amr::volume_physical {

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
using Index = PointD<3>;
using Packets = std::vector<std::vector<double>>;

struct Diagnostics {
    double peak = 0, peakX = 0, vz = 0, jump = 0, symmetry = 0, rho = 0, velocity = 0, pressure = 0;
    double vy = 0, kineticY = 0;
    std::size_t bytes = 0, buffers = 0;

    void merge(std::vector<double> const& row, bool rt, bool compact) {
        if (row.size() != (compact ? 6u : rt ? 8u : 10u)) throw std::runtime_error("Volume diagnostic size");
        if (row.at(0) > peak || (row[0] == peak && row[1] < peakX)) {
            peak = row[0];
            peakX = row[1];
        }
        vz = std::max(vz, row[2]);
        jump = std::max(jump, row[3]);
        if (rt) {
            vy = std::max(vy, row[4]);
            kineticY += row[5];
        } else if (!compact) {
            symmetry += row[4];
            rho += row[5];
            velocity += row[6];
            pressure = std::max(pressure, row[7]);
        }
        bytes += std::size_t(row[row.size() - 2]) + row.size() * sizeof(double);
        buffers += std::size_t(row.back()) + 1;
    }
};

// Compare each unordered pair once. A remote comparison needs one density,
// not a full state or the entire solution. Both peers derive the same order.
// For axis swaps the two blocks are at the same level by construction.
template <class State>
void pairs(Mesh<State> const& mesh, bool implosion, auto const& visit) {
    for (auto const& f : mesh.plan.interfaces)
        // The native z-jump diagnostic compares consecutive slices only.
        if (f.axis == 2 && mesh.layout[f.right.patch].box.lowerBound(2)) visit(f.left, f.right, 0.);
    if (!implosion) return;

    int const b = getOptions().amr.blockSize;
    Region<3> const tiles(2 * mesh.width / b);
    std::vector<int> ids(tiles.volume(), -1);
    auto const key = [&](Index x, int level) {
        for (int& v : x) v = (v / b) << (1 - level);
        return tiles.flatten(x);
    };
    int const n = int(mesh.layout.size());
    for (int p = 0; p < n; ++p) {
        auto const& [l, box] = mesh.layout[p];
        ids[key(Index{box.lowerBound(0), box.lowerBound(1), box.lowerBound(2)}, l)] = p;
    }
    for (int p = 0; p < n; ++p) {
        auto const& [l, box] = mesh.layout[p];
        int const width = mesh.width << l;
        double const weight = 2. / (3. * width * width * width);
        for (int d = 0; d < 3; ++d) {
            int const e = (d + 1) % 3;
            auto corner = Index{box.lowerBound(0), box.lowerBound(1), box.lowerBound(2)};
            std::swap(corner[d], corner[e]);
            int const q = ids[key(corner, l)];
            if (q < 0 || mesh.layout[q].level != l) throw std::logic_error("Asymmetric implosion mesh");
            if (p > q || (!mesh.part.owns(p) && !mesh.part.owns(q))) continue;
            forEach(box, [&](Index x) {
                if (p == q && x[d] >= x[e]) return;
                Cell const a{p, int(box.flatten(x))};
                std::swap(x[d], x[e]);
                visit(a, Cell{q, int(mesh.layout[q].box.flatten(x))}, weight);
            });
        }
    }
}

template <class State>
Diagnostics diagnostics(Job const& job, Mesh<State> const& mesh, Domains const& domains) {
    Diagnostics out;
    bool const implosion = job.name == "implosion_3d";
    bool const rt = job.name == "rayleigh_taylor_3d";
    // The disk equilibrium integrals are already part of the patch report.
    bool const compact = job.name == "double_mach_3d" || job.name == "keplerian_disk_3d";
    auto const& part = mesh.part;
    auto const density = [&](Cell c) { return mesh.cells[c.patch][c.index].getDensity(); };
    auto const compare = [&](double a, Cell b, double weight) {
        double const difference = std::abs(a - density(b));
        if (weight) out.symmetry += weight * difference;
        else out.jump = std::max(out.jump, difference);
    };
    Packets send;
    localPhase([&] {
        send.resize(distributed::sites());
        pairs(mesh, implosion, [&](Cell a, Cell b, double weight) {
            if (!part.owns(a.patch)) return;
            if (part.owns(b.patch)) compare(density(a), b, weight);
            else send[part.owner(b.patch)].push_back(density(a));
        });
        for (auto const& packet : send) {
            out.bytes += packet.size() * sizeof(double);
            out.buffers += !packet.empty();
        }
        for (int p = 0; p < int(mesh.layout.size()); ++p) {
            if (!part.owns(p)) continue;
            auto const& [l, box] = mesh.layout[p];
            auto const& d = domains[l];
            double const weight = 1. / (d.nx * d.ny * d.nz);
            forEach(box, [&](Index const& x) {
                auto const i = box.flatten(x);
                auto const& u = mesh.cells[p][i];
                double const rho = u.getDensity(), z = u[2] / rho;
                if (rho > out.peak || (rho == out.peak && d.x(x[0]) < out.peakX)) {
                    out.peak = rho;
                    out.peakX = d.x(x[0]);
                }
                out.vz = std::max(out.vz, std::abs(z));
                if (x[2] > box.lowerBound(2))
                    out.jump = std::max(out.jump, std::abs(rho - mesh.cells[p][i - 1].getDensity()));
                if (implosion || compact) return;
                if (rt) {
                    double const vy = u[1] / rho;
                    out.vy = std::max(out.vy, std::abs(vy));
                    out.kineticY += 0.5 * weight * u[1] * vy;
                    return;
                }
                auto const exact = ref::cellProfile<State>(d, x[0], x[1], x[2], job.end);
                double const r = exact.getDensity();
                out.rho += weight * std::abs(rho - r);
                out.velocity += weight * std::hypot(u[0] / rho - exact[0] / r,
                    u[1] / rho - exact[1] / r, z - exact[2] / r);
                out.pressure = std::max(out.pressure, std::abs(u.getPressure() - exact.getPressure()));
            });
        }
    });
    if (distributed::sites() == 1) return out;
    auto const incoming = distributed::exchange(std::move(send));
    localPhase([&] {
        std::vector<std::size_t> pos(incoming.size());
        pairs(mesh, implosion, [&](Cell a, Cell b, double weight) {
            if (!part.owns(a.patch) && part.owns(b.patch)) {
                auto const peer = part.owner(a.patch);
                compare(incoming[peer].at(pos[peer]++), b, weight);
            }
        });
        for (std::size_t p = 0; p < pos.size(); ++p)
            if (pos[p] != incoming[p].size()) throw std::runtime_error("Volume diagnostic count mismatch");
        send.clear();
        send.resize(incoming.size());
        if (!distributed::rank()) return;
        if (compact)
            send[0] = {out.peak, out.peakX, out.vz, out.jump, double(out.bytes), double(out.buffers)};
        else if (rt)
            send[0] = {out.peak, out.peakX, out.vz, out.jump, out.vy, out.kineticY,
                double(out.bytes), double(out.buffers)};
        else
            send[0] = {out.peak, out.peakX, out.vz, out.jump, out.symmetry, out.rho, out.velocity,
                out.pressure, double(out.bytes), double(out.buffers)};
    });
    for (auto const& row : distributed::exchange(std::move(send)))
        if (!row.empty()) out.merge(row, rt, compact);
    return out;
}

template <class State>
void output(Job const& job, Mesh<State> const& mesh, Domains const& domains, Report<State> const& r) {
    std::ofstream csv;
    csv.exceptions(std::ios::badbit | std::ios::failbit);
    csv.open(job.name + ".csv");
    bool const noh = job.name == "noh_3d";
    bool const disk = job.name == "keplerian_disk_3d";
    csv << "time,x,y,z,rho,vx,vy,vz,p,energy,tau,specific_internal_energy,using_tau";
    if (noh || disk) csv << ",rho_reference,vx_reference,vy_reference,vz_reference,p_reference";
    if (disk) csv << ",r,specific_angular_momentum,circular_velocity";
    csv << ",level,dx\n" << std::setprecision(17);
    for (int p = 0; p < int(mesh.layout.size()); ++p) {
        auto const& [level, box] = mesh.layout[p];
        auto const& d = domains[level];
        forEach(box, [&](Index const& x) {
            State const u = r.value(mesh, Cell{p, int(box.flatten(x))});
            double const rho = u.getDensity(), pressure = u.getPressure();
            csv << job.end << ',' << d.x(x[0]) << ',' << d.y(x[1]) << ',' << d.z(x[2]) << ','
                << rho << ',' << u[0] / rho << ',' << u[1] / rho << ',' << u[2] / rho << ','
                << pressure << ',' << u.getEnergy() << ',' << u.getTau() << ','
                << pressure / (State::kGammaMinusOne * rho) << ',' << u.useTau(u.energyResidual(1 / rho));
            if (noh || disk) {
                auto const q = ref::cellProfile<State>(d, x[0], x[1], x[2], job.end);
                double const den = q.getDensity();
                csv << ',' << den << ',' << q[0] / den << ',' << q[1] / den << ',' << q[2] / den
                    << ',' << q.getPressure();
            }
            if (disk) {
                double const xx = d.x(x[0]), yy = d.y(x[1]), radius = std::hypot(xx, yy);
                csv << ',' << radius << ',' << xx * (u[1] / rho) - yy * (u[0] / rho)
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
    bool const noh = job.name == "noh_3d";
    bool const disk = job.name == "keplerian_disk_3d";
    bool const rt = job.name == "rayleigh_taylor_3d";
    bool const mach = job.name == "double_mach_3d";
    std::array<double, 5> boundary{};
    for (int i = 0; i < 6; ++i) {
        auto const& f = r.flux[i];
        if (!mesh.faces.physical[i / 2]) {
            if (std::ranges::any_of(f, [](double v) { return v != 0; }))
                throw std::runtime_error("Flux through periodic volume boundary");
            continue;
        }
        // The moving shock and equilibrium exterior both allow signed
        // exchange with the box, including opposite flows on one side.
        if (!mach && !disk && (noh ? !(i % 2 ? f[3] < 0 && f[4] < 0 : f[3] > 0 && f[4] > 0) :
                             f[3] != 0 || f[4] != 0))
            throw std::runtime_error("Invalid physical volume boundary flux");
        for (int k = 0; k < 5; ++k) boundary[k] += i % 2 ? -f[k] : f[k];
    }
    for (int k = 0; k < 5; ++k) {
        double const scale = std::max({1., std::abs(r.initial[k]), std::abs(r.final[k]), std::abs(boundary[k])});
        if (!(std::isfinite(scale) && std::abs(r.error[k]) <= 1.e-9 * scale))
            throw std::runtime_error("Physical volume budget mismatch");
    }
    if (disk && !(r.disk.annulus > 0)) throw std::runtime_error("Empty Keplerian diagnostic annulus");
    if (job.output) output(job, mesh, domains, r);
    std::printf("case=%s steps=%d t=%.17g nx=%d ny=%d nz=%d order=1 gamma=%.12g mass=%.17g energy=%.17g"
                " boundary_mass=%.17g boundary_energy=%.17g work=%.17g mass_error=%.9g energy_error=%.9g"
                " rho_min=%.9g p_min=%.9g rho_max=%.9g rho_peak_x=%.9g tau_uses=%zu samples=%zu retries=%zu"
                " max_abs_vz=%.9g max_z_density_jump=%.9g",
        job.name.c_str(), cycles, job.end, domains[0].nx, domains[0].ny, domains[0].nz, State::kGamma,
        r.final[3], r.final[4], boundary[3], boundary[4], r.work, r.error[3], r.error[4], r.minRho, r.minP, r.maxRho,
        diag.peakX, r.fallback, r.cells * cycles, retries, diag.vz, diag.jump);
    for (int d = 0; d < 3; ++d) {
        char const axis = "xyz"[d];
        std::printf(" m%c=%.17g boundary_m%c=%.17g m%c_error=%.9g", axis, r.final[d],
            axis, boundary[d], axis, r.error[d]);
        for (int s : {0, 1}) {
            auto const& flux = r.flux[2 * d + s];
            std::printf(" %c%d_mass=%.17g %c%d_energy=%.17g %c%d_normal=%.17g",
                axis, s, flux[3], axis, s, flux[4], axis, s, flux[d]);
        }
    }
    if (noh)
        std::printf(" shock_radius_exact=%.9g rho_l1=%.9g velocity_l1=%.9g pressure_linf=%.9g",
            job.end / 3, diag.rho, diag.velocity, diag.pressure);
    else if (rt)
        std::printf(" gravity_impulse=%.17g max_abs_vy=%.17g kinetic_y=%.17g",
            r.impulse, diag.vy, diag.kineticY);
    else if (disk)
        std::printf(" gravity_impulse_x=%.17g gravity_impulse_y=%.17g angular_momentum=%.17g"
                    " angular_change=%.17g circular_speed_l1=%.17g rho_l1=%.17g velocity_l1=%.17g pressure_linf=%.17g",
            r.impulseX, r.impulse, r.disk.angular, r.disk.angular - r.disk.initial,
            r.disk.circular / r.disk.annulus, r.disk.rho, r.disk.velocity, r.disk.pressure);
    else if (mach) std::printf(" shock_top_x=%.17g", ref::machFront(1, job.end));
    else std::printf(" symmetry_l1=%.9g", diag.symmetry);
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
        mesh.emplace(job.width, layout(job.width, job.name), boundaries(job.name), aspect(job.name));
        for (int p = 0; p < int(mesh->layout.size()); ++p) {
            if (!mesh->part.owns(p)) continue;
            auto const& [l, box] = mesh->layout[p];
            forEach(box, [&](Index const& x) {
                auto const u = ref::cellProfile<State>(domains[l], x[0], x[1], x[2]);
                if (!u.sanityCheck() || !(u.getPressure() > 0))
                    throw std::runtime_error("Invalid initial volume state");
                mesh->cells[p][box.flatten(x)] = u;
            });
        }
        step.emplace(*mesh, domains);
    });
    int cycles = 0;
    double time = 0;
    while (time < job.end) {
        if (cycles == std::numeric_limits<int>::max())
            throw std::runtime_error("Physical volume cycle limit");
        double const left = job.end - time;
        double const dt = step->advance(time, left);
        time = dt >= left ? job.end : time + dt;
        ++cycles;
    }
    step->releaseScratch();
    auto const diag = diagnostics(job, *mesh, domains);
    Report<State> result;
    result.collect(*mesh, *step, domains, job.output);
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
    if (domains->front().monatomic()) return evolve<ref::VolumeMonatomic>(job, *domains);
    return evolve<ref::VolumeAir>(job, *domains);
}

}    // namespace amr::volume_physical

HPX_PLAIN_ACTION(amr::volume_physical::worker, amrVolumePhysicalWorker_action);

namespace problems {

void runAmrVolumePhysical(Run const& run) {
    namespace d = amr::distributed;
    auto const& a = getOptions().amr;
    bool const noh = run.name == "noh_3d";
    bool const rt = run.name == "rayleigh_taylor_3d";
    bool const mach = run.name == "double_mach_3d";
    bool const disk = run.name == "keplerian_disk_3d";
    double const end = disk ? 6.3302505361864325 : noh ? 0.6 : rt ? 5. : mach ? 0.2 : 2.5;
    if ((!noh && !rt && !mach && !disk && run.name != "implosion_3d") || run.srhd || run.integrator != "rk" ||
        run.order != 1 || !run.restart.empty() || run.outputEvery || run.width < 4 ||
        run.width > (mach || disk ? 32 : 64) ||
        a.layout != "octree" || a.levels != 1 || a.ratio != 2 || a.subcycle || a.regridInterval ||
        a.regridByFineStep || a.batchCycles || a.partition != AmrPartition::level ||
        !(run.finalTime > 0 && run.finalTime <= end))
        throw std::invalid_argument("Invalid synchronized physical volume run");
    amr::volume_physical::Job job{std::string(run.name), run.width, run.finalTime, run.output};
    if (d::sites() == 1) {
        amr::volume_physical::worker(std::move(job));
        return;
    }
    if (!a.distributed) throw std::invalid_argument("Multiple physical volume localities require amr.distributed");
    d::execute<amrVolumePhysicalWorker_action>(
        std::vector<amr::volume_physical::Job>(d::sites(), job), amr::volume_physical::worker);
}

}    // namespace problems
