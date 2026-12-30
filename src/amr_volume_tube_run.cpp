#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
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

#include "amr_volume_tube_fv.hpp"
#include "amr_volume_tube_run.hpp"
#include "amr_workers.hpp"
#include "options.hpp"

namespace amr::volume_tube {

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

template <class State>
struct Plane {
    State value{};
    int count = 0;

    bool add(State const& u, int size) {
        if (!count) value = u;
        count += size;
        for (int f = 0; f < State::fieldCount(); ++f)
            if (std::bit_cast<std::uint64_t>(value[f]) != std::bit_cast<std::uint64_t>(u[f])) return false;
        return true;
    }
};

// The numerical solve retains every 3D cell. Compress output only after
// checking all six fields on every y,z row, including across owners.
template <class State>
struct Report {
    std::vector<Plane<State>> planes;
    Integral low{}, high{};
    std::size_t cells = 0, remote = 0, faces = 0, cf = 0, bytes = 0, packets = 0, fallback = 0;
    std::size_t reportBytes = 0, reportPackets = 0;

    std::vector<double> pack(Mesh<State> const& mesh, Stepper<State> const& step) {
        int const n = mesh.width;
        planes.resize(3 * n);
        bool same = true;
        std::size_t count = 0, cross = 0, coarse = 0;
        for (int p = 0; p < int(mesh.layout.size()); ++p) {
            if (!mesh.part.owns(p)) continue;
            auto const& [level, box] = mesh.layout[p];
            auto const& field = mesh.cells[p];
            count += field.size();
            forEach(box, [&](auto const& x) {
                same &= planes[level * n + x[0]].add(field[box.flatten(x)], 1);
            });
        }
        for (auto const& f : mesh.plan.interfaces) {
            if (mesh.part.owns(f.left.patch) && !mesh.part.owns(f.right.patch)) {
                ++cross;
                coarse += f.half >= 0;
            }
        }
        if (!same) throw std::runtime_error("Volume tube lost transverse invariance");
        std::vector<double> out = {double(count), double(cross), double(coarse), double(mesh.part.bytes),
            double(mesh.part.packets), double(step.tauUses), 0.};
        for (int i = 0; i < int(planes.size()); ++i) {
            auto const& row = planes[i];
            if (!row.count) continue;
            ++out[6];
            out.push_back(i);
            out.push_back(row.count);
            out.insert(out.end(), row.value.begin(), row.value.end());
        }
        for (auto const& b : step.boundaries) {
            out.push_back(b.sign * (b.patch + 1));
            out.insert(out.end(), b.total.begin(), b.total.end());
        }
        return out;
    }

    void collect(Mesh<State> const& mesh, Stepper<State> const& step) {
        auto const sites = distributed::sites();
        std::vector<std::vector<double>> send;
        localPhase([&] {
            send.resize(sites);
            send[0] = pack(mesh, step);
        });
        auto const rows = distributed::exchange(std::move(send));
        if (distributed::rank()) return;
        std::fill(planes.begin(), planes.end(), Plane<State>{});
        std::vector<std::size_t> start(sites);
        for (std::size_t s = 0; s < sites; ++s) {
            auto const& row = rows[s];
            cells += std::size_t(row[0]);
            if (s) {
                remote += std::size_t(row[0]);
                reportBytes += row.size() * sizeof(double);
                ++reportPackets;
            }
            faces += std::size_t(row[1]);
            cf += std::size_t(row[2]);
            bytes += std::size_t(row[3]);
            packets += std::size_t(row[4]);
            fallback += std::size_t(row[5]);
            std::size_t pos = 7;
            for (int k = 0; k < int(row[6]); ++k) {
                int const i = int(row.at(pos++)), size = int(row.at(pos++));
                State u;
                for (auto& v : u) v = row.at(pos++);
                if (!planes.at(i).add(u, size))
                    throw std::runtime_error("Volume tube transverse mismatch between owners");
            }
            start[s] = pos;
        }
        // Sum boundary contributions in global patch order, independent of
        // the number of owners. No boundary data is gathered during a trial.
        for (int p = 0; p < int(mesh.layout.size()); ++p) {
            auto const s = mesh.part.owner(p);
            auto const& row = rows[s];
            auto& pos = start[s];
            while (pos < row.size() && std::abs(row[pos]) == p + 1) {
                auto& sum = row[pos++] < 0 ? low : high;
                for (auto& v : sum) v += row.at(pos++);
            }
        }
        for (std::size_t s = 0; s < sites; ++s)
            if (start[s] != rows[s].size()) throw std::runtime_error("Volume tube boundary ordering");
    }
};

template <class State>
struct Sample {
    int level, index;
    State u, exact;
};

template <class State>
void output(Job const& job, Domains const& d, std::vector<Sample<State>> const& line, bool exact) {
    std::ofstream csv;
    csv.exceptions(std::ios::badbit | std::ios::failbit);
    csv.open(job.name + ".csv");
    csv << "time,x,y,z,rho,vx,vy,vz,p,energy,tau,specific_internal_energy,using_tau";
    if (exact) csv << ",rho_reference,vx_reference,vy_reference,vz_reference,p_reference";
    csv << ",level,dx\n" << std::setprecision(17);
    for (int level : {0, 1}) {
        auto const& domain = d[level];
        for (int k = 0; k < domain.nz; ++k) {
            for (int j = 0; j < domain.ny; ++j) {
                for (auto const& l : line) {
                    if (l.level != level) continue;
                    auto const& u = l.u;
                    double const rho = u.getDensity(), p = u.getPressure();
                    csv << job.end << ',' << domain.x(l.index) << ',' << domain.y(j) << ',' << domain.z(k)
                        << ',' << rho << ',' << u[0] / rho << ',' << u[1] / rho << ',' << u[2] / rho
                        << ',' << p << ',' << u.getEnergy() << ',' << u.getTau() << ','
                        << p / (State::kGammaMinusOne * rho) << ',' << u.useTau(u.energyResidual(1 / rho));
                    if (exact) {
                        auto const& q = l.exact;
                        double const r = q.getDensity();
                        csv << ',' << r << ',' << q[0] / r << ',' << q[1] / r << ',' << q[2] / r
                            << ',' << q.getPressure();
                    }
                    csv << ',' << level << ',' << domain.dx << '\n';
                }
            }
        }
    }
    csv.close();
}

template <class State>
void features(Domains const& domain, std::vector<Sample<State>> const& line,
    std::optional<ref::Tube<State>> const& tube, double time) {
    auto const& name = domain[0].name;
    auto const x = [&](auto const& l) { return domain[l.level].x(l.index); };
    auto const pressureDrop = [](State const& left, State const& right) {
        return left.getPressure() - right.getPressure();
    };
    auto const locate = [&](double lo, double hi, auto const& jump) {
        double best = 0;
        std::optional<double> result;
        for (std::size_t i = 1; i < line.size(); ++i) {
            auto const& l = line[i];
            double const face = domain[l.level].x0 + l.index * domain[l.level].dx;
            if (face < lo || face > hi) continue;
            auto const& left = line[i - 1].u;
            double const score = jump(left, l.u);
            if (score > best) {
                best = score;
                result = face;
            }
        }
        return result;
    };
    if (name == "double_rarefaction") {
        auto const mid = std::find_if(line.begin(), line.end(), [&](auto const& l) { return x(l) >= 0.5; });
        auto const& u = mid->u;
        double symmetry = 0;
        for (std::size_t i = 0; i < line.size(); ++i) {
            auto const& l = line[i];
            symmetry += domain[l.level].dx * std::abs(l.u.getDensity() - line[line.size() - 1 - i].u.getDensity());
        }
        std::printf(" p_center=%.9g p_star=%.9g e_center=%.9g head_left=%.9g tail_left=%.9g symmetry_l1=%.9g",
            u.getPressure(), tube->pStar, u.getPressure() / (State::kGammaMinusOne * u.getDensity()),
            tube->x0 + (tube->u0 - tube->a0) * time, tube->x0 - tube->aStar * time, symmetry);
    } else if (name == "noh_wall") {
        auto const& wall = line.front().u;
        auto const post = ref::nohWallPost<State>();
        if (auto const front = locate(0, 1, pressureDrop)) std::printf(" shock_x=%.9g", *front);
        std::printf(" shock_exact=%.12g rho_post=%.12g p_post=%.12g rho_wall=%.12g p_wall=%.12g"
                    " e_wall=%.12g e_post=%.12g wall_impulse_exact=%.15g",
            time * ref::nohWallSpeed(), post.getDensity(), post.getPressure(), wall.getDensity(),
            wall.getPressure(), wall.getPressure() / (State::kGammaMinusOne * wall.getDensity()),
            post.getEnergy() / post.getDensity(), time * post.getPressure());
    } else if (name == "leblanc") {
        double const contact = tube->x0 + time * tube->uStar;
        double const shock = tube->x0 + time * tube->shock;
        double const mid = 0.5 * (contact + shock);
        if (auto const front = locate(mid, 9, pressureDrop)) std::printf(" shock_x=%.9g", *front);
        if (auto const jump = locate(tube->x0, mid, tube->contactJump())) std::printf(" contact_x=%.9g", *jump);
        double peak = 0;
        for (auto const& l : line)
            if (x(l) > tube->x0)
                peak = std::max(peak, l.u.getPressure() / (State::kGammaMinusOne * l.u.getDensity()));
        std::printf(" shock_exact=%.9g contact_exact=%.9g e_overshoot=%.9g", shock, contact,
            peak - tube->pStar / (State::kGammaMinusOne * tube->rhoShock));
    } else if (name == "shu_osher") {
        if (auto const front = locate(-5, 5, pressureDrop)) {
            std::printf(" shock_x=%.9g", *front);
            double lo = std::numeric_limits<double>::max(), hi = 0, peakX = 0;
            for (auto const& l : line) {
                if (x(l) <= *front - 2 || x(l) >= *front - 0.2) continue;
                lo = std::min(lo, l.u.getDensity());
                if (l.u.getDensity() > hi) {
                    hi = l.u.getDensity();
                    peakX = x(l);
                }
            }
            if (hi > 0) std::printf(" wave_range=%.9g wave_peak_x=%.9g", hi - lo, peakX);
        }
    }
}

template <class State>
void report(Job const& job, Domains const& domains, Report<State> const& r, int cycles, std::size_t retries) {
    auto const& d = domains[0];
    std::optional<ref::Tube<State>> tube;
    if (d.riemann()) tube.emplace(d.name == "double_rarefaction");
    bool const wall = d.name == "noh_wall", exact = wall || tube.has_value();
    std::vector<Sample<State>> line;
    std::array<long double, 5> initial{}, final{};
    double minP = std::numeric_limits<double>::max(), minRho = minP, peak = 0, peakX = 0;
    double rhoError = 0, velocityError = 0, pressureError = 0;
    double maxVz = 0, maxVy = 0;
    std::size_t count = 0, fine = 0;
    for (int x = 0; x < 2 * d.nx;) {
        bool const refined = r.planes[d.nx + x].count > 0;
        auto const& grid = domains[refined];
        int const i = refined ? x : x / 2;
        auto const& plane = r.planes[refined * d.nx + i];
        if ((!refined && x % 2) || plane.count != grid.ny * grid.nz)
            throw std::runtime_error("Incomplete transverse volume tube plane");
        count += plane.count;
        if (refined) fine += plane.count;
        auto const& u = plane.value;
        auto const input = ref::cellProfile<State>(grid, i, 0, 0);
        long double const dv = grid.volume() * plane.count;
        for (int f = 0; f < 5; ++f) {
            initial[f] += dv * input[f];
            final[f] += dv * u[f];
        }
        double const rho = u.getDensity(), p = u.getPressure();
        if (
#ifndef NDEBUG
            !std::isfinite(rho + p) ||
#endif
            !(rho > 0 && p > 0))
            throw std::runtime_error("Nonphysical volume tube solution");
        minRho = std::min(minRho, rho);
        minP = std::min(minP, p);
        maxVy = std::max(maxVy, std::abs(u[1] / rho));
        maxVz = std::max(maxVz, std::abs(u[2] / rho));
        if (rho > peak) {
            peak = rho;
            peakX = grid.x(i);
        }
        State reference{};
        if (exact) {
            reference = tube ? tube->cell(grid, i, job.end) : ref::cellProfile<State>(grid, i, 0, 0, job.end);
            double const weight = 1. / grid.nx, rr = reference.getDensity();
            rhoError += weight * std::abs(rho - rr);
            velocityError += weight * std::hypot(u[0] / rho - reference[0] / rr, u[1] / rho, u[2] / rho);
            pressureError = std::max(pressureError, std::abs(p - reference.getPressure()));
        }
        line.push_back({refined, i, u, reference});
        x += refined ? 1 : 2;
    }
    if (count != r.cells || maxVz || maxVy)
        throw std::runtime_error("Unexpected transverse motion or coverage in volume tube");
    Integral error{};
    for (int f = 0; f < 5; ++f) {
        error[f] = double(final[f] - initial[f]) - (r.low[f] - r.high[f]);
        double const scale = std::max({1., std::abs(double(initial[f])), std::abs(double(final[f])),
            std::abs(r.low[f]), std::abs(r.high[f])});
        if (!(std::abs(error[f]) <= 1.e-9 * scale))
            throw std::runtime_error("Volume tube flux budget failure");
    }
    if (job.output) output(job, domains, line, exact);
    std::printf("case=%s steps=%d t=%.17g nx=%d ny=%d nz=%d order=1 gamma=%.12g mass=%.17g energy=%.17g"
                " boundary_mass=%.17g boundary_energy=%.17g work=0 mass_error=%.9g energy_error=%.9g"
                " rho_min=%.9g p_min=%.9g rho_max=%.9g rho_peak_x=%.9g tau_uses=%zu samples=%zu retries=%zu"
                " max_abs_vz=%.9g max_abs_vy=%.9g max_z_density_jump=0 max_y_density_jump=0"
                " momentum=%.17g momentum_error=%.9g left_momentum=%.17g right_momentum=%.17g"
                " left_mass=%.17g right_mass=%.17g left_energy=%.17g right_energy=%.17g",
        job.name.c_str(), cycles, job.end, d.nx, d.ny, d.nz, State::kGamma, double(final[3]), double(final[4]),
        r.low[3] - r.high[3], r.low[4] - r.high[4], error[3], error[4], minRho, minP, peak, peakX,
        r.fallback, r.cells * cycles, retries, maxVz, maxVy, double(final[0]), error[0], r.low[0], r.high[0],
        r.low[3], r.high[3], r.low[4], r.high[4]);
    if (wall) std::printf(" wall_impulse=%.17g inlet_momentum=%.17g", r.low[0], r.high[0]);
    if (exact) std::printf(" rho_l1=%.9g velocity_l1=%.9g pressure_linf=%.9g", rhoError, velocityError, pressureError);
    features(domains, line, tube, job.end);
    std::printf(" localities=%zu cells=%zu fine_cells=%zu updates=%zu remote_cells=%zu remote_updates=%zu"
                " remote_faces=%zu remote_cf=%zu halo_bytes=%zu halo_buffers=%zu report_bytes=%zu report_buffers=%zu\n",
        distributed::sites(), r.cells, fine, r.cells * cycles, r.remote, r.remote * cycles, r.faces, r.cf,
        r.bytes, r.packets, r.reportBytes, r.reportPackets);
}

template <class State>
distributed::WorkerReply evolve(Job const& job, Domains const& domains) {
    std::optional<Mesh<State>> mesh;
    std::optional<Stepper<State>> step;
    localPhase([&] {
        mesh.emplace(job.width, layout(job.width, job.name));
        for (int p = 0; p < int(mesh->layout.size()); ++p) {
            if (!mesh->part.owns(p)) continue;
            auto const& [level, box] = mesh->layout[p];
            forEach(box, [&](auto const& x) {
                auto const u = ref::cellProfile<State>(domains[level], x[0], x[1], x[2]);
                if (!u.sanityCheck() || !(u.getPressure() > 0))
                    throw std::runtime_error("Invalid volume tube initial data");
                mesh->cells[p][box.flatten(x)] = u;
            });
        }
        step.emplace(*mesh, domains);
    });
    int cycles = 0;
    double time = 0;
    while (time < job.end) {
        if (cycles == std::numeric_limits<int>::max())
            throw std::runtime_error("Volume tube cycle limit");
        double const left = job.end - time;
        double const dt = step->advance(time, left);
        time = dt >= left ? job.end : time + dt;
        ++cycles;
    }
    Report<State> result;
    result.collect(*mesh, *step);
    if (!distributed::rank()) report(job, domains, result, cycles, step->retries);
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
    return domains->front().monatomic() ? evolve<ref::VolumeMonatomic>(job, *domains) :
                                         evolve<ref::VolumeAir>(job, *domains);
}

}    // namespace amr::volume_tube

HPX_PLAIN_ACTION(amr::volume_tube::worker, amrVolumeTubeWorker_action);

namespace problems {

void runAmrVolumeTube(Run const& run) {
    namespace d = amr::distributed;
    auto const& a = getOptions().amr;
    if (run.srhd || run.integrator != "rk" || run.order != 1 || !run.restart.empty() ||
        !run.name.ends_with("_3d") || a.layout != "octree" || a.ratio != 2 || a.subcycle ||
        a.regridInterval || a.regridByFineStep || a.batchCycles || !std::isfinite(run.finalTime) ||
        run.finalTime <= 0 || run.outputEvery || a.partition != AmrPartition::level)
        throw std::invalid_argument("Invalid synchronized 3D FV tube run");
    amr::volume_tube::Job job{std::string(run.name), run.width, run.finalTime, run.output};
    if (d::sites() == 1) {
        amr::volume_tube::worker(std::move(job));
        return;
    }
    if (!a.distributed) throw std::invalid_argument("Multiple volume tube localities require amr.distributed");
    d::execute<amrVolumeTubeWorker_action>(
        std::vector<amr::volume_tube::Job>(d::sites(), job), amr::volume_tube::worker);
}

}    // namespace problems
