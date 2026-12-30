// Owner-resident fixed FV1 transport for the native XY moment problems.
#pragma once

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
#include <tuple>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/string.hpp>

#include "amr_plane_step.hpp"
#include "amr_workers.hpp"

namespace problems::plane::adaptive {

struct Job {
    std::string name;
    int width;
    double end;
    bool output, oneBeam;

    void serialize(auto &ar, unsigned) {
        ar & name & width & end & output & oneBeam;
    }

    template <class State>
    Optics<State> optics() const {
        return Optics<State>(name, width, end, oneBeam ? "one_beam" : "");
    }

    std::size_t bytes() const {
        return name.size() + sizeof(width) + sizeof(end) + sizeof(output) + sizeof(oneBeam);
    }
};

// Only the final CSV projection travels to the console, never the volume
// at an intermediate step. For M1 send the four moments and form P there.
inline constexpr std::array columns{0, 1, 2, 4, 5, 7, 9, 10, 12, 14, 16, 17, 19, 21, 23};
template <class State>
inline constexpr int fields = std::tuple_size_v<State> == 4 ? 4 :
    std::tuple_size_v<State> == 9 ? 6 : std::tuple_size_v<State> == 16 ? 10 : 15;

struct Summary {
    long double initial = 0, energy = 0, error = 0, diagnostic = 0, measure = 0;
    Ledger balance;
    std::size_t mixed = 0, remote = 0, active = 0;
    static constexpr std::size_t size = 12;

    void pack(std::vector<double> &v) const {
        v.insert(v.end(), {double(initial), double(energy), double(error), double(diagnostic),
            double(measure), double(balance.incoming), double(balance.outgoing),
            double(balance.absorbed), double(balance.underflow), double(mixed), double(remote),
            double(active)});
    }

    void merge(std::vector<double> const &v) {
        if (v.size() < size) throw std::runtime_error("Truncated planar radiation summary");
        initial += v[0];
        energy += v[1];
        error += v[2];
        diagnostic += v[3];
        measure += v[4];
        balance.incoming += v[5];
        balance.outgoing += v[6];
        balance.absorbed += v[7];
        balance.underflow += v[8];
        mixed += std::size_t(v[9]);
        remote += std::size_t(v[10]);
        active += std::size_t(v[11]);
    }
};

template <class State>
void finish(Sweep<State> const &s, bool output, std::vector<double> &v) {
    Summary total;
    total.initial = s.initial;
    total.mixed = s.mixedFaces;
    total.remote = s.remoteMixed;
    total.active = s.activeMixed;
    auto const &o = s.data;
    for (int l : {0, 1}) {
        double const area = o.dx(l) * o.dy(l);
        total.balance.incoming += s.ledger[l].incoming * area;
        total.balance.outgoing += s.ledger[l].outgoing * area;
        total.balance.absorbed += s.ledger[l].absorbed * area;
        total.balance.underflow += s.ledger[l].underflow * area;
    }
    v.reserve(Summary::size + (output ? fields<State> * s.count() : 0));
    s.forOwned([&](int n, int i, int j, int l) {
        auto const &u = s.state(n);
        double const area = o.dx(l) * o.dy(l);
        total.energy += u[0] * area;
        if (o.line) {
            if (o.reference(i, j, l) > o.end) total.diagnostic += u[0] * area;
        } else if (o.crossing) {
            total.error += std::abs(u[0] - o.reference(i, j, l)) * area;
            if (j + 1 == (o.ny << l)) total.diagnostic += u[2] * o.dx(l);
        } else if (i + 1 == (o.nx << l) && std::abs(o.y(j, l)) <= std::max(.03, o.dy(l) / 2)) {
            total.diagnostic += u[0] * o.dy(l);
            total.measure += o.dy(l);
        }
    });
    total.pack(v);
    if (output) {
        s.forOwned([&](int n, int, int, int) {
            auto const &u = s.state(n);
            if constexpr (fields<State> == 4)
                v.insert(v.end(), u.begin(), u.end());
            else
                for (int k = 0; k < fields<State>; ++k) v.push_back(u[columns[k]]);
        });
    }
}

template <class State>
d::WorkerReply solve(Job const &job) {
    std::optional<Optics<State>> optics;
    std::optional<Grid> grid;
    std::optional<Sweep<State>> sweep;
    vote([&] {
        auto const &o = optics.emplace(job.optics<State>());
        grid.emplace(o.nx, o.ny, o.line, o.crossing);
        sweep.emplace(o, *grid, interfaces(*grid, o.nx, o.ny, o.crossing));
    });
    int const l = grid->finest;
    double const limit = .85 / (1 / optics->dx(l) + 1 / optics->dy(l));
    d::WorkerReply reply{};
    auto &r = reply.result;
    while (r.time < job.end) {
        double const dt = std::min(job.end - r.time, limit);
        if (!(r.time + dt > r.time) || r.cycles == std::numeric_limits<int>::max())
            throw std::runtime_error("Planar radiation timestep stalled");
        sweep->step(dt);
        r.time += dt;
        ++r.cycles;
    }
    r.bytes = sweep->part.bytes;
    r.packets = sweep->part.packets;
    r.updates = sweep->count() * r.cycles;
    finish(*sweep, job.output, reply.values);
    return reply;
}

inline d::WorkerReply worker(Job job) {
    switch (job.name.back()) {
    case '1': return solve<M1>(job);
    case '2': return solve<radiation::M2>(job);
    case '3': return solve<radiation::M3>(job);
    case '4': return solve<radiation::M4>(job);
    default: throw std::invalid_argument("Unknown planar closure");
    }
}

}    // namespace problems::plane::adaptive

HPX_PLAIN_ACTION(problems::plane::adaptive::worker, amrPlaneRadiation_action);

namespace problems::plane::adaptive {

template <class State>
void write(Job const &job, Optics<State> const &o, Grid const &grid,
    std::vector<d::WorkerReply> const &replies) {
    std::ofstream csv;
    csv.exceptions(std::ios::badbit | std::ios::failbit);
    csv.open(job.name + ".csv");
    csv << "x,y,E,Fx,Fy,Pxx,Pxy,Pyy";
    if constexpr (fields<State> >= 10) csv << ",Qxxx,Qxxy,Qxyy,Qyyy";
    if constexpr (fields<State> == 15) csv << ",Rxxxx,Rxxxy,Rxxyy,Rxyyy,Ryyyy";
    csv << (o.crossing ? ",E_rays" : o.shadow ? ",chi" : ",r")
        << ",level,dx,dy\n" << std::setprecision(17);
    std::vector<std::size_t> pos(replies.size(), Summary::size);
    for (std::size_t p = 0; p < grid.layout.size(); ++p) {
        auto const &[l, box] = grid.layout[p];
        auto const site = grid.owners[p];
        auto const &v = replies[site].values;
        auto &at = pos[site];
        if (fields<State> * std::size_t(box.volume()) > v.size() - at)
            throw std::runtime_error("Short planar radiation output");
        for (int j = box.lowerBound(1); j < box.upperBound(1); ++j) {
            for (int i = box.lowerBound(0); i < box.upperBound(0); ++i) {
                csv << o.x(i, l) << ',' << o.y(j, l);
                if constexpr (fields<State> == 4) {
                    M1 const u{v[at], v[at + 1], v[at + 2], v[at + 3]};
                    at += 4;
                    auto const f = fluxes(u);
                    csv << ',' << u[0] << ',' << u[1] << ',' << u[2] << ',' << f[0][1]
                        << ',' << f[0][2] << ',' << f[1][2];
                } else {
                    for (int k = 0; k < fields<State>; ++k) csv << ',' << v[at++];
                }
                csv << ',' << o.reference(i, j, l) << ',' << l << ',' << o.dx(l) << ',' << o.dy(l) << '\n';
            }
        }
    }
    for (std::size_t rank = 0; rank < pos.size(); ++rank)
        if (pos[rank] != replies[rank].values.size())
            throw std::runtime_error("Excess planar radiation output");
    csv.close();
}

template <class State>
void run(Run const &request) {
    auto const &a = getOptions().amr;
    Optics<State> const optics(request);
    Job const job{std::string(request.name), request.width, optics.end, request.output,
        getOptions().run.mode == "one_beam"};
    if (request.order != 1 || a.levels != 1 || a.ratio != 2 || a.subcycle ||
        a.regridInterval || a.regridByFineStep || a.batchCycles || !request.restart.empty() ||
        !(job.end > 0 && std::isfinite(job.end)) || (!a.distributed && d::sites() > 1))
        throw std::invalid_argument("Invalid fixed planar radiation AMR request");
    auto const sites = d::sites();
    std::vector<d::WorkerReply> replies;
    if (sites == 1)
        replies.push_back(worker(job));
    else
        replies = d::execute<amrPlaneRadiation_action>(std::vector<Job>(sites, job), worker);

    Grid const grid(optics.nx, optics.ny, optics.line, optics.crossing);
    Summary total;
    auto const steps = replies.front().result.cycles;
    std::size_t bytes = 0, packets = 0, transfer = 0, remote = 0;
    for (std::size_t rank = 0; rank < sites; ++rank) {
        auto const &reply = replies[rank];
        auto const &r = reply.result;
        if (r.cycles != steps || r.time != job.end || !steps)
            throw std::runtime_error("Inconsistent planar radiation clocks");
        total.merge(reply.values);
        bytes += r.bytes;
        packets += r.packets;
        if (rank) {
            remote += r.updates / steps;
            transfer += job.bytes() + d::WorkerReply::headerBytes + reply.values.size() * sizeof(double);
        }
    }
    auto const &b = total.balance;
    auto const budget = total.initial + b.incoming;
    auto const residual = std::abs(total.energy + b.outgoing + b.absorbed + b.underflow - budget) / budget;
    if (!(residual < 1.e-9L && std::abs(total.initial - double(optics.line)) < 1.e-12L))
        throw std::runtime_error("Planar radiation AMR energy budget failed");
    if (job.output) write(job, optics, grid, replies);
    std::printf("steps=%d angular_degree=%c nx=%d ny=%d initial_energy=%.17Lg energy=%.17Lg "
                "incoming=%.17Lg outgoing=%.17Lg absorbed=%.17Lg underflow_energy=%.17Lg "
                "energy_residual=%.17Lg ", steps, job.name.back(), optics.nx, optics.ny, total.initial,
        total.energy, b.incoming, b.outgoing, b.absorbed, b.underflow, residual);
    if (optics.crossing)
        std::printf("outgoing_flux=%.17Lg ray_L1=%.17Lg\n", total.diagnostic, total.error / 4);
    else if (optics.shadow)
        std::printf("downstream_center_E=%.17Lg\n", total.measure ? total.diagnostic / total.measure : 0.L);
    else
        std::printf("outside_front=%.17Lg\n", total.diagnostic);
    std::printf("amr dimensions=2 layout=%s patches=%zu cells=%zu finest_level=%d "
                "layout_changes=0 stepping=synchronized fine_steps=%d cell_updates=%zu\n",
        a.layout.c_str(), grid.layout.size(), grid.cells, grid.finest, steps, grid.cells * steps);
    std::printf("localities=%zu halo_bytes=%zu halo_buffers=%zu transfer_bytes=%zu transfer_buffers=%zu "
                "remote_cells=%zu remote_updates=%zu mixed_faces=%zu remote_mixed_faces=%zu "
                "remote_active_mixed_faces=%zu validation_reductions=%zu\n", sites, bytes, packets,
        transfer, 2 * (sites - 1), remote, remote * steps, total.mixed, total.remote, total.active,
        sites > 1 ? std::size_t(steps) + 1 : 0);
}

}    // namespace problems::plane::adaptive
