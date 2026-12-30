// Cartesian stationary P0 and M0. Only pn_run.cpp owns this HPX action.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_layout.hpp"
#include "amr_partition.hpp"
#include "amr_pn_zero.hpp"
#include "constants.hpp"
#include "gaussian_pulse.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems::pn_cube {

constexpr int maxWidth = 128;
using Layout = std::vector<amr::PatchBox<3>>;

inline Layout layout(int width, bool coupled) {
    auto const& a = getOptions().amr;
    int const block = a.blockSize;
    if (width < 2 || !amr::fitsHierarchy<3>(width, a.levels, maxWidth) ||
        block < 2 || block % 2 || width % block) {
        throw std::invalid_argument("Invalid Cartesian monopole hierarchy");
    }
    // The analytic jump is constant across the y-z plane. Supply one tag
    // per touched 3D tile, including both sides of a periodic face.
    double const threshold = a.threshold * (coupled ? monopole::perturbation : 1.);
    std::vector<std::vector<amr::PointD<3>>> tags(a.levels);
    for (int l = 0; l < a.levels; ++l) {
        int const n = width * amr::refinementPower(l);
        double const dx = 1. / n;
        monopole::Initial const initial(coupled, dx);
        std::array<bool, maxWidth / 2> marked{};
        double prev = initial((n - .5) * dx);
        for (int i = 0; i < n; ++i) {
            double const next = initial((i + .5) * dx);
            if (std::abs(next - prev) >= threshold) {
                marked[(i ? i - 1 : n - 1) / block] = true;
                marked[i / block] = true;
            }
            prev = next;
        }
        for (int i = 0; i < n; i += block) {
            if (!marked[i / block]) continue;
            for (int j = 0; j < n; j += block)
                for (int k = 0; k < n; k += block)
                    tags[l].push_back({i, j, k});
        }
    }
    auto const mode = a.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
    return amr::makeLayout<3>(width, std::move(tags), mode, block);
}

// The native 128-cell cap includes every exclusive upper bound. Fixed
// octree blocks need only a level and origin. No field data travel out.
struct Job {
    int width, finest;
    double end;
    bool coupled, output;
    std::vector<std::uint8_t> boxes;

    void append(amr::PatchBox<3> const& patch, bool tree) {
        boxes.push_back(patch.level);
        for (int d = 0; d < 3; ++d) boxes.push_back(patch.box.lowerBound(d));
        if (!tree)
            for (int d = 0; d < 3; ++d) boxes.push_back(patch.box.upperBound(d));
    }
    std::size_t bytes() const {
        return 2 * sizeof(int) + sizeof(double) + 2 * sizeof(bool) + boxes.size();
    }
    void serialize(auto& ar, unsigned) {
        ar & width & finest & end & coupled & output & boxes;
    }
};

// For refinement ratio >= 2 the intervals [n,2n) of different levels
// are disjoint. Each owner packs in first-visit order within its boxes.
struct Planes {
    std::array<int, 2 * maxWidth> index{};
    int used = 0;
    Planes() { index.fill(-1); }

    int slot(int n, int i) {
        int& entry = index[n + i];
        if (entry < 0) entry = used++;
        return entry;
    }
};

inline monopole::Reply solve(Job job) {
    auto const& a = getOptions().amr;
    bool const tree = a.layout == "octree";
    std::size_t const stride = tree ? 4 : 7;
    if (job.boxes.empty() || job.boxes.size() % stride) {
        throw std::runtime_error("Invalid Cartesian monopole box list");
    }
    auto const c = getCodeConstants();
    double const ratio = getOptions().radiation.clightRsla;
    double const mu = std::sqrt(std::sqrt(monopole::background / c.aR)) * c.kB /
        ((monopole::gamma - 1) * c.amu * monopole::heat);
    double const limit = .6 * (1. / (job.width * amr::refinementPower(job.finest))) * ratio / c.c;
    monopole::Reply reply;
    Planes planes;
    auto& values = reply.values;
    int const fields = job.output && job.coupled ? 2 : 1;
    std::optional<monopole::Initial> initial;
    int previous = -1;
    for (std::size_t p = 0; p < job.boxes.size(); p += stride) {
        int const level = job.boxes[p];
        if (level > job.finest) throw std::runtime_error("Unknown Cartesian monopole level");
        int const n = job.width * amr::refinementPower(level);
        amr::PointD<3> lo, hi;
        for (int d = 0; d < 3; ++d) {
            lo[d] = job.boxes[p + 1 + d];
            hi[d] = tree ? lo[d] + a.blockSize : job.boxes[p + 4 + d];
        }
        amr::Region<3> const box(lo, hi);
        if (n > maxWidth || box.empty() || !amr::Region<3>(n).contains(box))
            throw std::runtime_error("Invalid Cartesian monopole owner box");
        double const dx = 1. / n;
        if (level != previous) {
            initial.emplace(job.coupled, dx);
            previous = level;
        }
        // Solve each physical cell on its owner. Only the *reply* uses
        // plane symmetry: repeated transverse results must agree exactly.
        forEach(box, [&](auto const& i) {
            double e = (*initial)((i[0] + .5) * dx), gas = 0;
            reply.steps = job.coupled ?
                monopole::exchange(e, gas, job.end, limit, mu, ratio) : 1;
#ifndef NDEBUG
            if (!(e > 0 && std::isfinite(e) && std::isfinite(gas)))
                throw std::runtime_error("Invalid Cartesian monopole cell");
#endif
            ++reply.cells;
            double const value = !job.output && job.coupled ? gas + ratio * e : e;
            std::size_t const offset = fields * planes.slot(n, i[0]);
            if (offset == values.size()) {
                values.push_back(value);
                if (fields == 2) values.push_back(gas);
            } else if (values[offset] != value || (fields == 2 && values[offset + 1] != gas)) {
                throw std::runtime_error("Nonuniform transverse monopole profile");
            }
        });
    }
    return reply;
}

}    // namespace problems::pn_cube

HPX_PLAIN_ACTION(problems::pn_cube::solve, amrCartesianMonopole_action);

namespace problems::pn_cube {

inline void adaptive(Run const& run, std::ofstream (*profile)(Run const&)) {
    namespace d = amr::distributed;
    auto const& a = getOptions().amr;
    if (run.order != 1 || a.subcycle || a.regridInterval || a.batchCycles) {
        throw std::invalid_argument("Stationary Cartesian monopoles require fixed synchronized FV leaves");
    }
    bool const coupled = run.name.starts_with("radiation_");
    auto const leaves = layout(run.width, coupled);
    amr::validateLayout(leaves, run.width, a.levels);
    std::size_t const sites = a.distributed ? d::sites() : 1;
    auto const active = std::min(sites, leaves.size());
    auto const owners = d::partition<3>(leaves, a.levels, active, false);
    int finest = 0;
    for (auto const& patch : leaves) finest = std::max(finest, patch.level);
    std::vector<Job> jobs(active, {run.width, finest, run.finalTime, coupled, run.output, {}});
    std::vector<int> counts(active);
    std::size_t bytes = 0, remotePatches = 0;
    bool const tree = a.layout == "octree";
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        auto const s = owners[p];
        jobs[s].append(leaves[p], tree);
        counts[s] += leaves[p].box.volume();
        if (s) ++remotePatches;
    }
    for (std::size_t s = 1; s < active; ++s) bytes += jobs[s].bytes();
    auto const replies = monopole::launch<amrCartesianMonopole_action>(std::move(jobs), solve);
    int const steps = replies.front().steps;
    std::size_t cells = 0;
    for (std::size_t s = 0; s < active; ++s) {
        auto const& reply = replies[s];
        if (steps < 1 || reply.steps != steps || reply.cells != counts[s])
            throw std::runtime_error("Incomplete Cartesian monopole solve");
        if (s) bytes += reply.bytes();
        cells += reply.cells;
    }

    std::ofstream file;
    if (run.output) {
        file = profile(run);
        file << (coupled ? "x,y,z,E,Hx,Hy,Hz,rho,vx,vy,vz,gas_energy,level,dx\n" :
                           "x,y,z,E,Fx,Fy,Fz,level,dx\n");
    }
    double const ratio = getOptions().radiation.clightRsla;
    int const fields = run.output && coupled ? 2 : 1;
    long double total = 0;
    std::vector<Planes> planes(active);
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        auto const& [level, box] = leaves[p];
        int const n = run.width * amr::refinementPower(level);
        double const dx = 1. / n;
        double const weight = dx * dx * dx * box.span(1) * box.span(2);
        auto const s = owners[p];
        auto const& data = replies[s].values;
        // Integrate in fixed patch order, independent of the Morton cuts.
        for (int i = box.lowerBound(0); i < box.upperBound(0); ++i) {
            int const offset = fields * planes[s].slot(n, i);
            double const e = data.at(offset);
            total += weight * (fields == 2 ? data.at(offset + 1) + ratio * e : e);
        }
        if (run.output) {
            for (int k = box.lowerBound(2); k < box.upperBound(2); ++k)
                for (int j = box.lowerBound(1); j < box.upperBound(1); ++j)
                    for (int i = box.lowerBound(0); i < box.upperBound(0); ++i) {
                        int const offset = fields * planes[s].index[n + i];
                        file << (i + .5) * dx << ',' << (j + .5) * dx << ',' << (k + .5) * dx
                             << ',' << data[offset] << ",0,0,0";
                        if (coupled) file << ",1,0,0,0," << data[offset + 1];
                        file << ',' << level << ',' << dx << '\n';
                    }
        }
    }
    if (run.output) file.close();
    for (std::size_t s = 0; s < active; ++s) {
        if (std::size_t(planes[s].used * fields) != replies[s].values.size())
            throw std::runtime_error("Excess Cartesian monopole data");
    }
    double const expected = coupled ? monopole::heat + ratio * monopole::background :
        GaussianPulse(0., 1.)(.5)[0];
    if (!(std::abs(total - expected) <= 1.e-10 * expected))
        throw std::runtime_error("Cartesian monopole volume budget failed");
    if (a.distributed) {
        std::printf("localities=%zu halo_bytes=0 halo_buffers=0 transfer_bytes=%zu "
                    "transfer_buffers=%zu remote_cells=%zu remote_patches=%zu\n",
            sites, bytes, 2 * (active - 1), cells - replies.front().cells, remotePatches);
    }
    std::printf("amr dimensions=3 layout=%s patches=%zu cells=%zu finest_level=%d "
                "layout_changes=0 stepping=synchronized fine_steps=%d cell_updates=%zu\n",
        a.layout.c_str(), leaves.size(), cells, finest, steps, coupled ? cells * steps : 0);
    if (coupled)
        std::printf("steps=%d radiation.clightRsla=%g energy=%.15Lg momentum=0\n", steps, ratio, total);
    else
        std::printf("steps=%d energy=%.15Lg\n", steps, total);
}

}    // namespace problems::pn_cube
