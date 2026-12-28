// Only pn_run.cpp owns this HPX action.
#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>

#include "amr_pn_cartesian.hpp"
#include "amr_pn_cube.hpp"
#include "gaussian_pulse.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems::cartesian_p1 {

struct Job {
    int width;
    double end;
    bool output;
    static constexpr std::size_t bytes = sizeof(int) + sizeof(double) + sizeof(bool);
    void serialize(auto& ar, unsigned) { ar & width & end & output; }
};

inline monopole::Reply solve(Job job) {
    auto const ratio = getOptions().radiation.clightRsla;
    // setOptions broadcasts the mesh and RSLA controls and waits for all
    // localities before dispatch. Job supplies the same run data to each.
    Layout layout;
    try {
        layout = pn_cube::layout(job.width, false);
    } catch (...) {
        if (d::sites() == 1) throw;
        // Empty input takes the same Grid setup vote as successful peers.
        layout.clear();
    }
    Grid grid(job.width, std::move(layout), ratio);
    std::array const initial{GaussianPulse(0, 1. / job.width), GaussianPulse(0, .5 / job.width)};
    if (!grid.initialize([&](int l, Index const& x) {
            double const dx = 1. / (job.width << l);
            return State{initial[l]((x[0] + .5) * dx)[0], 0., 0., 0.};
        }))
        throw std::runtime_error("Invalid Cartesian P1 initial state");
    while (grid.time() < job.end) {
        if (!grid.step(std::min(job.end - grid.time(), grid.limit())))
            throw std::runtime_error("Invalid Cartesian P1 update");
    }

    // Compress only the final diagnostic. Every transverse cell must
    // agree before its owner can discard the duplicate profile sample.
    monopole::Reply reply;
    reply.steps = grid.steps();
    auto const& t = grid.traffic();
    auto& data = reply.values;
    // active counts remote mixed subfaces with a jump at the first
    // accepted step. The two cumulative counters occupy opaque 64-bit
    // slots in the binary reply, even if the halo format changes.
    data = {double(t.faces), double(t.mixed), double(t.active),
        std::bit_cast<double>(std::uint64_t(t.bytes)), std::bit_cast<double>(std::uint64_t(t.packets))};
    pn_cube::Planes planes;
    std::array<std::array<double, 2>, 2 * pn_cube::maxWidth> samples;
    grid.visit([&](int level, Index const& x, State const& u) {
        int const prior = planes.used;
        int const s = planes.slot(job.width << level, x[0]);
        std::array const sample{u[0], u[3]};
        if (u[1] != 0 || u[2] != 0 || (s < prior && samples[s] != sample))
            throw std::runtime_error("Cartesian P1 transverse symmetry lost");
        if (s == prior) samples[s] = sample;
        ++reply.cells;
    });
    for (int i = 0; i < planes.used; ++i) {
        data.push_back(samples[i][0]);
        if (job.output) data.push_back(samples[i][1]);
    }
    return reply;
}

}    // namespace problems::cartesian_p1

HPX_PLAIN_ACTION(problems::cartesian_p1::solve, amrCartesianP1_action);

namespace problems::cartesian_p1 {

inline void adaptive(Run const& run, std::ofstream (*profile)(Run const&)) {
    auto const& a = getOptions().amr;
    auto const sites = d::sites();
    if (run.name != "gaussian_pulse_3d_p1" || run.order != 1 || a.levels > 1 || a.ratio != 2 ||
        a.subcycle || a.regridByFineStep || a.regridInterval || a.batchCycles ||
        a.partition != AmrPartition::level || (sites > 1 && !a.distributed))
        throw std::invalid_argument("Cartesian P1 requires fixed synchronous FV1 octree or patch leaves");

    std::vector<Job> jobs(sites, {run.width, run.finalTime, run.output});
    auto const replies = monopole::launch<amrCartesianP1_action>(std::move(jobs), solve);
    int const steps = replies.front().steps;
    Traffic traffic;
    std::size_t bytes = 0;
    for (std::size_t s = 0; s < sites; ++s) {
        auto const& r = replies[s];
        if (steps < 1 || r.steps != steps) throw std::runtime_error("Cartesian P1 clock mismatch");
        if (s) bytes += Job::bytes + r.bytes();
        auto const& v = r.values;
        traffic.faces += std::size_t(v.at(0));
        traffic.mixed += std::size_t(v.at(1));
        traffic.active += std::size_t(v.at(2));
        traffic.bytes += std::bit_cast<std::uint64_t>(v.at(3));
        traffic.packets += std::bit_cast<std::uint64_t>(v.at(4));
    }

    auto const leaves = pn_cube::layout(run.width, false);
    int finest = 0;
    for (auto const& patch : leaves) finest = std::max(finest, patch.level);
    auto const owners = d::partition(leaves, finest, sites, false);
    std::vector<int> counts(sites);
    std::vector<pn_cube::Planes> positions(sites);
    pn_cube::Planes planes;
    std::array<std::array<double, 2>, 2 * pn_cube::maxWidth> values;
    std::size_t cells = 0, fine = 0;
    int const fields = run.output ? 2 : 1;
    long double total = 0;
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        auto const& [l, box] = leaves[p];
        auto const s = owners[p];
        int const n = run.width << l;
        double const dx = 1. / n;
        auto const& data = replies[s].values;
        counts[s] += int(box.volume());
        cells += box.volume();
        if (l) fine += box.volume();
        for (int i = box.lowerBound(0); i < box.upperBound(0); ++i) {
            int const pos = 5 + fields * positions[s].slot(n, i);
            int const prior = planes.used, key = planes.slot(n, i);
            std::array const sample{data.at(pos), run.output ? data.at(pos + 1) : 0.};
            if (key < prior && sample != values[key])
                throw std::runtime_error("Inconsistent Cartesian P1 owner profiles");
            values[key] = sample;
            total += (dx * dx * dx * box.span(1) * box.span(2)) * sample[0];
        }
    }
    for (std::size_t s = 0; s < sites; ++s) {
        if (counts[s] != replies[s].cells ||
            std::size_t(5 + fields * positions[s].used) != replies[s].values.size())
            throw std::runtime_error("Incomplete Cartesian P1 owner results");
    }
    double const mean = GaussianPulse(0., 1.)(.5)[0];
    if (!(std::abs(total - mean) <= 1.e-10 * mean))
        throw std::runtime_error("Cartesian P1 volume budget failed");
    if (run.output) {
        auto file = profile(run);
        file << "x,y,z,E,Fx,Fy,Fz,level,dx\n";
        for (auto const& [l, box] : leaves) {
            int const n = run.width << l;
            double const dx = 1. / n;
            for (int k = box.lowerBound(2); k < box.upperBound(2); ++k)
                for (int j = box.lowerBound(1); j < box.upperBound(1); ++j)
                    for (int i = box.lowerBound(0); i < box.upperBound(0); ++i) {
                        auto const& u = values[planes.index[n + i]];
                        file << (i + .5) * dx << ',' << (j + .5) * dx << ',' << (k + .5) * dx << ','
                             << u[0] << ',' << u[1] / std::numbers::sqrt3 << ",0,0," << l << ',' << dx << '\n';
                    }
        }
        file.close();
    }
    if (a.distributed)
        std::printf("localities=%zu halo_bytes=%zu halo_buffers=%zu transfer_bytes=%zu "
                    "transfer_buffers=%zu remote_cells=%zu remote_faces=%zu remote_mixed_faces=%zu "
                    "active_mixed_faces=%zu validation_reductions=%zu\n", sites, traffic.bytes,
            traffic.packets, bytes, 2 * (sites - 1), cells - counts[0], traffic.faces, traffic.mixed,
            traffic.active, sites > 1 ? 3 + 2 * std::size_t(steps) : 0);
    std::printf("amr dimensions=3 layout=%s patches=%zu cells=%zu fine_cells=%zu finest_level=%d "
                "layout_changes=0 stepping=synchronized fine_steps=%d cell_updates=%zu\n",
        a.layout.c_str(), leaves.size(), cells, fine, finest, steps, cells * steps);
    std::printf("steps=%d energy=%.15Lg\n", steps, total);
}

}    // namespace problems::cartesian_p1
