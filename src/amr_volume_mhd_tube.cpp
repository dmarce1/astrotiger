#include <algorithm>
#include <array>
#include <bit>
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

#include "amr_volume_mhd_tube.hpp"
#include "amr_volume_mhd_tube_mesh.hpp"
#include "amr_workers.hpp"

namespace amr::volume_mhd_tube {

using Packets = std::vector<std::vector<double>>;

static void localPhase(auto const& operation) {
    bool failed = false;
    try {
        operation();
    } catch (...) {
        failed = true;
    }
    if (distributed::maximum({0, 0, 0, double(failed)})[3])
        throw std::runtime_error("3D MHD tube owner failed");
}

Grid::Grid(Shock shock, int w, bool refine) : width(w), kind(shock) {
    std::optional<Builder> plan;
    localPhase([&] { plan.emplace(*this, refine); });
    if (distributed::sites() > 1) plan->requests();
    plan.reset();
    localPhase([&] {
        cells.shrink_to_fit();
        for (int p = 0; p < owned; ++p) {
            auto& c = cells[p];
            c.u = ref::shockState(kind, center(coords[p]));
            c.b = {c.u[5], c.u[6], c.u[7], c.u[5]};
        }
        next.resize(owned);
        change.resize(owned);
        divergence.resize(owned);
        electric.resize(edges.size());
        emf.resize(faces.size());
    });
}

void Grid::exchange() {
    if (distributed::sites() == 1) return;
    Packets out;
    localPhase([&] {
        out.resize(send.size());
        for (std::size_t peer = 0; peer < send.size(); ++peer) {
            auto& row = out[peer];
            std::size_t size = 0;
            for (auto word : send[peer]) size += 8 + std::popcount(word & 15);
            row.reserve(size);
            for (auto word : send[peer]) {
                auto const& c = cells[word >> 4];
                row.insert(row.end(), c.u.begin(), c.u.begin() + 8);
                for (int i = 0; i < 4; ++i)
                    if (word & (1u << i)) row.push_back(c.b[i]);
            }
            bytes += size * sizeof(double);
            packets += !row.empty();
        }
    });
    auto const in = distributed::exchange(std::move(out));
    localPhase([&] {
        for (std::size_t peer = 0; peer < receive.size(); ++peer) {
            auto const& row = in.at(peer);
            std::size_t pos = 0;
            for (auto word : receive[peer]) {
                auto& c = cells[word >> 4];
                for (int i = 0; i < 8; ++i) c.u[i] = row.at(pos++);
                for (int i = 0; i < 4; ++i)
                    if (word & (1u << i)) c.b[i] = row.at(pos++);
            }
            if (pos != row.size()) throw std::logic_error("MHD donor count");
        }
    });
}

static State trace(State u, int d, double bn) {
    double& b = u[5 + d];
    u[4] += .5 * (bn - b) * (bn + b);
    b = bn;
    return u;
}

double Grid::fluxes() {
    std::fill(trialBoundary.begin(), trialBoundary.end(), Integral{});
    std::fill(change.begin(), change.end(), std::array<double, 5>{});
    double rate = 0;
    for (int id : order) {
        auto const& f = faces[id];
        int const l = f.left, r = f.right, d = f.axis;
        State flux;
        double speed = 0;
        double const bn = cells[f.donor()].b[f.field];
        if (l < 0 || r < 0) {
            bool const high = r < 0;
            auto const& u = cells[high ? l : r].u;
            flux = kind == Shock::brio ? u.flux(0, 0.) :
                ref::shockState(kind, {double(high), 0, 0}).flux(0, 0.);
            if (high) {
                // The native outlet also includes the wrapped low state
                // in its CFL maximum. That trace is already on face 1.
                auto const sl = trace(u, 0, bn).eigenvalues(0);
                speed = std::max(-sl.lower(), sl.upper());
            }
        } else {
            flux = State::ctFlux(trace(cells[l].u, d, bn), trace(cells[r].u, d, bn), d, speed);
        }
        emf[id] = {.5 * flux[5 + (d + 2) % 3], -.5 * flux[5 + (d + 1) % 3]};
        if (id >= int(curl.size())) continue;
        auto const n = layers[coords[l >= 0 && l < owned ? l : r][0]].n;
        rate = std::max(rate, (f.jump ? 2 : n / width) * speed);
        if (l < 0 || r < 0) {
            double const h = 1. / n;
            auto& net = trialBoundary[wall(coords[l < 0 ? r : l], r < 0)];
            for (int k = 0; k < 8; ++k) net[k] += h * h * flux[k];
        }
        for (int k = 0; k < 5; ++k) {
            if (l >= 0 && l < owned) change[l][k] -= f.leftWeight() * flux[k];
            if (r >= 0 && r < owned) change[r][k] += f.rightWeight() * flux[k];
        }
    }
    for (std::size_t i = 0; i < edges.size(); ++i) {
        auto const& edge = edges[i];
        int const a = (edge.axis + 1) % 3, b = (edge.axis + 2) % 3;
        double sum = 0;
        for (int j = 0; j < edge.count; ++j) {
            int const t = edge.terms[j];
            if (t < 0) {
                sum += emf[(-t - 1) / 2][(-t - 1) % 2];
            } else {
                auto const& u = cells[t].u;
                sum -= .25 * ((u[b] * u[5 + a] - u[a] * u[5 + b]) / u[3]);
            }
        }
        electric[i] = sum;
    }
    return rate;
}

// Advance each incident face by the circulation around its boundary.
// Restrict the four normal fluxes onto the coarse side. Coarse averages
// are never used as the input trace of a fine Riemann problem.
bool Grid::trial(double dt, double& div) {
    std::fill(divergence.begin(), divergence.end(), 0.);
    std::fill(next.begin(), next.end(), Zone{});
    for (std::size_t id = 0; id < curl.size(); ++id) {
        auto const& f = faces[id];
        int const d = f.axis, l = f.left, r = f.right;
        auto const& t = curl[id];
        auto const line = [&](int m) {
            double const first = electric[t[m]];
            if (d != 0 && ((d + 1 + m / 2) % 3 == 0) && t[4 + m % 2] >= 0)
                return .5 * (first + electric[t[4 + m % 2]]);
            return first;
        };
        double const da = line(0) - line(1), db = line(2) - line(3);
        int const n = f.jump ? 2 * width : layers[coords[l >= 0 && l < owned ? l : r][0]].n;
        double b = cells[f.donor()].b[f.field];
        if (l >= 0) b += (dt / (1. / n)) * (db - da);
        if (l >= 0 && l < owned) {
            next[l].b[d] += f.leftWeight() * b;
            next[l].u[5 + d] += f.leftWeight() * b;
            divergence[l] += f.leftWeight() * b;
        }
        if (r >= 0 && r < owned) {
            if (f.field == 3) next[r].b[3] = b;
            next[r].u[5 + d] += f.rightWeight() * b;
            divergence[r] -= f.rightWeight() * b;
        }
    }
    bool valid = true;
    for (int p = 0; p < owned; ++p) {
        auto& u = next[p].u;
        double const h = 1. / layers[coords[p][0]].n;
        for (int k = 0; k < 5; ++k) u[k] = cells[p].u[k] + (dt / h) * change[p][k];
        for (int k = 5; k < 8; ++k) u[k] *= .5;
        div = std::max(div, std::abs(divergence[p]) / h);
        valid &= u.sanityCheck();
    }
    return valid;
}

double Grid::advance(double remaining) {
    exchange();
    double rate = 0;
    bool failed = false;
    try {
        rate = fluxes();
    } catch (...) {
        failed = true;
    }
    auto const result = distributed::maximum({rate, 0, 0, double(failed)});
    if (result[3] || !(result[0] > 0)) throw std::runtime_error("3D MHD flux failure");
    double dt = std::min(remaining, .22 * (1. / width) / result[0]);
    for (int retry = 0; retry < 12 && dt > 0; ++retry, dt *= .5) {
        double div = 0;
        bool const valid = trial(dt, div);
        auto const status = distributed::maximum({div, 0, 0, double(!valid)});
        if (status[3]) {
            ++retries;
            continue;
        }
        if (!(status[0] < 1.e-9 * width)) throw std::runtime_error("3D MHD face divergence");
        divMax = std::max(divMax, status[0]);
        for (int p = 0; p < owned; ++p) cells[p] = next[p];
        for (std::size_t i = 0; i < boundary.size(); ++i)
            for (int k = 0; k < 8; ++k) boundary[i][k] += dt * trialBoundary[i][k];
        return dt;
    }
    throw std::runtime_error("3D MHD CT step has no admissible update");
}

void Grid::releaseScratch() {
    auto release = []<class T>(std::vector<T>& v) { std::vector<T>{}.swap(v); };
    release(next);
    release(trialBoundary);
    release(change);
    release(divergence);
    release(send);
    release(receive);
    release(faces);
    release(order);
    release(edges);
    release(curl);
    release(emf);
    release(electric);
}

struct Job {
    std::string name;
    double end;
    int width;
    bool output;

    void serialize(auto& ar, unsigned) {
        ar & name & end & width & output;
    }
};

namespace {

namespace lit = mhd::literature;
using Waves = std::array<lit::Tube, 8>;

State reference(Waves const& waves, double x, double h, double t) {
    State result{};
    auto const mean = lit::tubeMean(waves, x - .5 * h, x + .5 * h, t);
    std::copy(mean.begin(), mean.end(), result.begin());
    return result;
}

void visit(Grid const& grid, Index start, auto const& fn) {
    int const b = getOptions().amr.blockSize;
    for (int i = start[0]; i < start[0] + b; ++i) {
        auto const& layer = grid.layers[i];
        for (int j = start[1]; j < start[1] + b; ++j) {
            int const id = layer.id(j, start[2]);
            int const p = int(std::lower_bound(grid.local.begin(), grid.local.end(), id) - grid.local.begin());
            for (int k = 0; k < b; ++k) fn(p + k, Index{i, j, start[2] + k});
        }
    }
}

// Preserve tile reduction order across locality counts. Silent runs send
// no cell data. With output, keep local fields in place on the console.
std::vector<double> pack(Job const& job, Grid const& g, Waves const& waves) {
    int const b = getOptions().amr.blockSize;
    double const bx = ref::shockState(g.kind, {})[5];
    double rho = std::numeric_limits<double>::infinity(), pressure = rho, error = 0, psi = 0;
    std::vector<double> row{double(g.remote), double(g.mixed), double(g.transverse), double(g.bytes),
        double(g.packets), double(g.planBytes), double(g.planPackets), double(g.owned), 0, 0, 0, 0};
    for (auto const& start : g.tiles) {
        auto const& l = g.layers[start[0]];
        if (g.owner[l.id(start[1], start[2])] != int(distributed::rank())) continue;
        double const h = 1. / l.n, volume = h * h * h;
        std::array<double, 11> sums{};
        visit(g, start, [&](int p, Index q) {
            auto const& u = g.cells[p].u;
            if (!u.sanityCheck()) throw std::runtime_error("Invalid MHD tube state");
            rho = std::min(rho, u[3]);
            pressure = std::min(pressure, u.getPressure());
            error = std::max(error, std::abs(u[5] - bx));
            psi = std::max(psi, std::abs(u[8]));
            for (int k = 0; k < 8; ++k) sums[k] += u[k];
            sums[8] += .5 * u.magneticSquared();
            sums[9] += .5 * u.momentumSquared() / u[3];
            if (g.kind == Shock::ryu)
                sums[10] += std::abs(u[3] - reference(waves, g.center(q)[0], h, job.end)[3]);
            if (job.output && distributed::rank()) row.insert(row.end(), u.begin(), u.begin() + 8);
        });
        for (double val : sums) row.push_back(val * volume);
        if (l.x == 0 || l.x + b == l.n) {
            auto const& flow = g.boundary[g.wall(start, l.x != 0)];
            row.insert(row.end(), flow.begin(), flow.end());
        }
    }
    row[8] = rho;
    row[9] = pressure;
    row[10] = error;
    row[11] = psi;
    return row;
}

void report(Job const& job, Grid const& g, int steps, Waves const& waves, Packets const& rows) {
    std::array<std::size_t, 8> counts{};
    double rho = std::numeric_limits<double>::infinity(), pressure = rho, bx = 0, psi = 0;
    std::size_t bytes = 0, fine = 0;
    for (std::size_t site = 0; site < rows.size(); ++site) {
        auto const& row = rows[site];
        for (int k = 0; k < 8; ++k) counts[k] += std::size_t(row.at(k));
        rho = std::min(rho, row.at(8));
        pressure = std::min(pressure, row.at(9));
        bx = std::max(bx, row.at(10));
        psi = std::max(psi, row.at(11));
        if (site) bytes += row.size() * sizeof(double);
    }
    auto const [cross, cf, transverse, halo, buffers, setup, plans, count] = counts;
    if (count != g.owner.size() || !(rho > 0 && pressure > 0 && bx < 1.e-9 && psi == 0))
        throw std::runtime_error("MHD tube state or magnetic field mismatch");
    bool const ryu = g.kind == Shock::ryu;
    std::ofstream csv;
    if (job.output) {
        csv.exceptions(std::ios::badbit | std::ios::failbit);
        csv.open(job.name + ".csv");
        csv << std::setprecision(17) << "time,x,y,z,h,rho,vx,vy,vz,p,Bx,By,Bz,E";
        if (ryu) csv << ",rho_ref,vx_ref,vy_ref,vz_ref,p_ref,Bx_ref,By_ref,Bz_ref";
        csv << '\n';
    }
    auto const print = [&](State const& u) {
        auto const q = u.primitive();
        csv << ',' << q.rho;
        for (double v : q.velocity) csv << ',' << v;
        csv << ',' << q.pressure;
        for (double v : q.magnetic) csv << ',' << v;
    };
    std::vector<std::size_t> at(rows.size(), 12);
    int const b = getOptions().amr.blockSize;
    std::array<double, 11> sums{};
    Integral low{}, high{}, residual{};
    for (auto const& start : g.tiles) {
        auto const& l = g.layers[start[0]];
        int const s = g.owner[l.id(start[1], start[2])];
        auto const& row = rows[s];
        auto& pos = at[s];
        double const h = 1. / l.n;
        if (l.n > g.width) fine += b * b * b;
        if (job.output) visit(g, start, [&](int p, Index q) {
            State u{};
            if (s)
                for (int k = 0; k < 8; ++k) u[k] = row.at(pos++);
            else u = g.cells[p].u;
            auto const x = g.center(q);
            csv << job.end << ',' << x[0] << ',' << x[1] << ',' << x[2] << ',' << h;
            print(u);
            csv << ',' << u[4];
            if (ryu) print(reference(waves, x[0], h, job.end));
            csv << '\n';
        });
        for (auto& sum : sums) sum += row.at(pos++);
        if (l.x == 0 || l.x + b == l.n)
            for (auto& v : (l.x ? high : low)) v += row.at(pos++);
    }
    if (job.output) csv.close();
    for (std::size_t s = 0; s < rows.size(); ++s)
        if (at[s] != rows[s].size()) throw std::runtime_error("MHD tube report size");
    auto const left = ref::shockState(g.kind, {}), right = ref::shockState(g.kind, {1, 0, 0});
    for (int k = 0; k < 8; ++k) {
        residual[k] = sums[k] - .5 * (left[k] + right[k]) - (low[k] - high[k]);
        if (!(std::abs(residual[k]) <= 1.e-10 * std::max(1., std::abs(sums[k]))))
            throw std::runtime_error("MHD tube flux budget");
    }
    std::printf("case=%s steps=%d t=%.17g nx=%d ny=%d nz=%d gamma=%.17g order=1 dimensions=3"
                " localities=%zu cells=%zu fine_cells=%zu updates=%zu remote_cells=%zu remote_updates=%zu"
                " remote_faces=%zu remote_cf=%zu remote_transverse=%zu halo_bytes=%zu halo_buffers=%zu"
                " setup_bytes=%zu setup_buffers=%zu report_bytes=%zu report_buffers=%zu retries=%zu"
                " min_rho=%.17g min_p=%.17g divB_max=%.17g bx_error=%.17g psi_max=%.17g"
                " magnetic_energy=%.17g kinetic_energy=%.17g thermal_energy=%.17g",
        job.name.c_str(), steps, job.end, g.width, g.width, g.width, State::adiabaticIndex(),
        rows.size(), count, fine, count * steps, count - g.owned, (count - g.owned) * steps, cross, cf,
        transverse, halo, buffers, setup, plans, bytes, rows.size() - 1, g.retries, rho, pressure, g.divMax,
        bx, psi, sums[8], sums[9], sums[4] - sums[8] - sums[9]);
    if (ryu) std::printf(" rho_l1=%.17g", sums[10]);
    char const* names[] = {"mx", "my", "mz", "mass", "energy", "Bx", "By", "Bz"};
    for (int k = 0; k < 8; ++k)
        std::printf(" %s=%.17g x0_%s=%.17g x1_%s=%.17g %s_error=%.17g",
            names[k], sums[k], names[k], low[k], names[k], high[k], names[k], residual[k]);
    std::puts("");
}

}    // namespace

distributed::WorkerReply worker(Job job) {
    Grid grid(ref::identify(job.name), job.width, true);
    int steps = 0;
    double time = 0;
    while (time < job.end) {
        double const remaining = job.end - time, dt = grid.advance(remaining);
        if (!(time + dt > time) || steps == std::numeric_limits<int>::max())
            throw std::runtime_error("MHD volume step stalled");
        time = dt == remaining ? job.end : time + dt;
        ++steps;
    }
    grid.releaseScratch();
    Waves const waves = grid.kind == Shock::ryu ? lit::plateaus() : Waves{};
    Packets out;
    localPhase([&] {
        out.resize(distributed::sites());
        out[0] = pack(job, grid, waves);
    });
    auto const rows = distributed::exchange(std::move(out));
    if (!distributed::rank()) report(job, grid, steps, waves, rows);
    distributed::WorkerReply reply{};
    reply.result.time = time;
    reply.result.cycles = steps;
    reply.result.updates = grid.owned * std::size_t(steps);
    return reply;
}

}    // namespace amr::volume_mhd_tube

HPX_PLAIN_ACTION(amr::volume_mhd_tube::worker, amrVolumeMhdTube_action);

namespace problems {

void runAmrVolumeMhdTube(Run const& run) {
    namespace d = amr::distributed;
    namespace tube = amr::volume_mhd_tube;
    auto const& a = getOptions().amr;
    auto const& h = getOptions().hydro;
    bool const brio = run.name == "brio_wu_3d";
    if ((!brio && run.name != "ryu_jones_2a_3d") || !(run.finalTime > 0 && run.finalTime <= (brio ? .08 : .2)) ||
        (!brio && run.finalTime * mhd::literature::tubeSpeed.back() >= .5) || run.srhd || run.integrator != "rk" ||
        run.order != 1 || !run.restart.empty() || run.outputEvery || getOptions().grid.boxLength != 1 ||
        h.gamma != (brio ? 2. : 5. / 3.) || h.mhdCleaning != MhdCleaning::ct || h.mhdSolver != RiemannSolver::hlld ||
        h.reconstruction != "modal" || h.eos != "ideal" || h.integrator != "rk" || getOptions().reacting() ||
        a.layout != "octree" || a.levels != 1 || a.ratio != 2 || a.subcycle || a.regridInterval ||
        a.regridByFineStep || a.batchCycles || a.partition != AmrPartition::level || (d::sites() > 1 && !a.distributed))
        throw std::invalid_argument("Invalid synchronized 3D MHD tube run");
    tube::Job job{std::string(run.name), run.finalTime, run.width, run.output};
    if (d::sites() == 1) {
        tube::worker(std::move(job));
        return;
    }
    d::execute<amrVolumeMhdTube_action>(std::vector<tube::Job>(d::sites(), job), tube::worker);
}

}    // namespace problems
