// Synchronized FV1 on a fixed periodic slab. Only pn_run.cpp owns the action.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_collectives.hpp"
#include "amr_partition.hpp"
#include "amr_pn_zero.hpp"
#include "amr_workers.hpp"
#include "gaussian_pulse.hpp"
#include "opacities.hpp"
#include "options.hpp"
#include "pn_slab.hpp"
#include "problems.hpp"

namespace problems::pn_pulse {

namespace d = amr::distributed;
using State = std::array<double, 2>;    // Legendre integrals E, F/c
using Reply = monopole::Reply;

struct Job {
    int width, finest, active;
    double end;
    bool output;
    std::vector<std::uint16_t> boxes;

    std::size_t bytes() const {
        return 3 * sizeof(int) + sizeof(double) + sizeof(bool) + boxes.size() * sizeof(std::uint16_t);
    }
    void serialize(auto& ar, unsigned) {
        ar & width & finest & active & end & output & boxes;
    }
};

struct Sums {
    double energy = 0, e2 = 0, f2 = 0;

    void sample(double dx, State const& u, State const& exact) {
        double const de = exact[0] - u[0], df = exact[1] - u[1];
        energy += dx * u[0];
        e2 += dx * (de * de);
        f2 += dx * (df * df);
    }
};

// Each Morton interval is one contiguous line. At two sites both ends
// share one peer packet, low endpoint first. Empty ranks participate in
// the HPX collective without sending data.
struct Line {
    std::size_t const rank = d::rank(), sites = d::sites();
    radiation::PnSlab const angular{1};
    std::vector<State> cells;
    std::size_t bytes = 0, packets = 0;

    std::array<State, 2> endpoints(std::size_t active) {
        if (active == 1) {
            if (cells.empty()) return {};
            return {cells.back(), cells.front()};
        }
        std::vector<std::vector<double>> send(sites);
        auto const prev = (rank + active - 1) % active, next = (rank + 1) % active;
        auto const append = [&](std::size_t peer, State const& u) {
            auto& packet = send[peer];
            packets += packet.empty();
            packet.insert(packet.end(), u.begin(), u.end());
            bytes += 2 * sizeof(double);
        };
        if (!cells.empty()) {
            append(prev, cells.front());
            append(next, cells.back());
        }
        auto received = d::exchange(std::move(send));
        if (cells.empty()) return {};
        auto const& a = received[prev];
        auto const& b = received[next];
        return {State{a.at(a.size() - 2), a.at(a.size() - 1)}, State{b.at(0), b.at(1)}};
    }

    // PnDG<1>::scatter: upwind on the original traces, half-weight
    // lifts with the receiving cell's dx, then implicit isotropic damping.
    // Retain the high flux for the next cell before overwriting this one.
    bool step(Job const& job, monopole::Layout const& owned, double h) {
        auto const [left, right] = endpoints(job.active);
        if (cells.empty()) return true;
        State low, high;
        angular.upwind(left, cells.front(), low);
        double const damping = 1 / (1 + h * kGaussianOpacities.chi);
        bool valid = true;
        std::size_t j = 0;
        for (auto const& [level, box] : owned) {
            double const dx = 1. / (job.width * amr::refinementPower(level));
            double const scale = 2 * h / dx;
            auto const end = j + box.volume();
            for (; j < end; ++j) {
                auto& u = cells[j];
                angular.upwind(u, j + 1 == cells.size() ? right : cells[j + 1], high);
                for (int l = 0; l < 2; ++l)
                    u[l] += .5 * (scale * low[l]) - .5 * (scale * high[l]);
                u[1] *= damping;
                valid &= std::isfinite(u[0]) && u[0] > 0 && std::abs(u[1]) <= u[0];
                low = high;
            }
        }
        return valid;
    }
};

inline Reply solve(Job job) {
    Line line;
    monopole::Layout owned;
    Reply reply;
    double const ratio = getOptions().radiation.clightRsla;
    double const limit = .6 * (1. / (job.width * amr::refinementPower(job.finest))) * ratio;
    bool valid = true;
    try {
        if (!job.boxes.empty())
            owned = d::unpackLayout<1>(std::move(job.boxes), job.finest);
        int count = 0;
        for (auto const& p : owned) count += p.box.volume();
        line.cells.reserve(count);
        for (auto const& [level, box] : owned) {
            double const dx = 1. / (job.width * amr::refinementPower(level));
            GaussianPulse const pulse(0., dx);
            forEach(box, [&](auto const& i) {
                double const e = pulse((i[0] + .5) * dx)[0];
#ifndef NDEBUG
                valid &= std::isfinite(e) && e > 0;
#endif
                line.cells.push_back({e, 0.});
                ++reply.cells;
            });
        }
        valid &= (line.rank < std::size_t(job.active)) == !line.cells.empty();
    } catch (...) {
        valid = false;
    }
    // The entire owner interval is provisional. Never expose a partial
    // profile, and never let one solver leave its peers in the next halo.
    auto const check = [&](bool ok) {
        if (line.sites > 1) ok = !d::maximum({double(!ok), 0, 0, 0})[0];
        if (!ok) throw std::runtime_error("Invalid P1 owner state");
    };
    check(valid);
    for (double time = 0; time < job.end; ++reply.steps) {
        double const dt = std::min(job.end - time, limit);
        if (!(time + dt > time) || reply.steps == std::numeric_limits<int>::max())
            throw std::runtime_error("P1 pulse clock stalled");
        try {
            valid = line.step(job, owned, dt / ratio);
        } catch (...) {
            valid = false;
        }
        check(valid);
        time += dt;
    }
    std::size_t const exchanges = reply.cells && job.active > 1 ? reply.steps : 0;
    if (line.bytes != 4 * sizeof(double) * exchanges ||
        line.packets != (job.active == 2 ? 1 : 2) * exchanges)
        throw std::runtime_error("Incomplete P1 endpoint exchange");
    auto& data = reply.values;
    if (job.output) {
        data.reserve(2 * line.cells.size());
        for (auto const& u : line.cells) data.insert(data.end(), u.begin(), u.end());
    } else {
        // Keep patch reduction order identical to CSV mode and independent
        // of the owner cut, without gathering a profile on the console.
        data.reserve(3 * owned.size());
        std::size_t j = 0;
        for (auto const& [level, box] : owned) {
            double const dx = 1. / (job.width * amr::refinementPower(level));
            GaussianPulse const exact(job.end / ratio, dx);
            Sums sum;
            forEach(box, [&](auto const& i) {
                sum.sample(dx, line.cells[j++], exact((i[0] + .5) * dx));
            });
            data.insert(data.end(), {sum.energy, sum.e2, sum.f2});
        }
    }
    return reply;
}

}    // namespace problems::pn_pulse

HPX_PLAIN_ACTION(problems::pn_pulse::solve, amrPnPulse_action);

namespace problems::pn_pulse {

inline void adaptive(Run const& run, std::ofstream (*profile)(Run const&)) {
    auto const& a = getOptions().amr;
    if (run.name != "gaussian_pulse_p1" || run.order != 1 || a.subcycle || a.regridInterval ||
        a.regridByFineStep || a.batchCycles || a.partition != AmrPartition::level)
        throw std::invalid_argument("P1 pulse AMR requires synchronized fixed FV1 leaves");
    auto leaves = monopole::layout(run.width, false);
    amr::validateLayout(leaves, run.width, a.levels);
    auto const start = [&](auto const& p) {
        return p.box.lowerBound(0) * amr::refinementPower(a.levels - p.level);
    };
    std::ranges::sort(leaves, {}, start);
    auto const sites = d::sites();
    if (sites > 1 && !a.distributed)
        throw std::invalid_argument("Multiple P1 owners require distributed AMR");
    auto const active = std::min(sites, leaves.size());
    auto const owner = d::partition<1>(leaves, a.levels, active, false);
    int finest = 0;
    for (auto const& p : leaves) finest = std::max(finest, p.level);
    std::vector<Job> jobs(sites, {run.width, finest, int(active), run.finalTime, run.output, {}});
    std::vector<int> counts(sites);
    std::size_t mixed = 0, remoteMixed = 0, bytes = 0;
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        auto const& [level, box] = leaves[p];
        auto const s = owner[p];
        auto const q = (p + 1) % leaves.size();
        if (level != leaves[q].level) {
            ++mixed;
            remoteMixed += s != owner[q];
        }
        if (q && (owner[q] < s || owner[q] > s + 1))
            throw std::runtime_error("Noncontiguous P1 owner interval");
        auto& boxes = jobs[s].boxes;
        boxes.push_back(level);
        boxes.push_back(box.lowerBound(0));
        boxes.push_back(box.upperBound(0));
        counts[s] += box.volume();
    }
    for (std::size_t s = 1; s < sites; ++s) bytes += jobs[s].bytes();
    auto const replies = monopole::launch<amrPnPulse_action>(std::move(jobs), solve);
    int const steps = replies.front().steps;
    std::size_t cells = 0;
    for (std::size_t s = 0; s < sites; ++s) {
        auto const& r = replies[s];
        if (steps < 1 || r.steps != steps || r.cells != counts[s])
            throw std::runtime_error("Incomplete P1 owner work");
        if (s) bytes += r.bytes();
        cells += r.cells;
    }
    std::ofstream file;
    if (run.output) {
        file = profile(run);
        file << "x,E,F,E_telegraph,F_telegraph,level,dx\n";
    }
    auto const ratio = getOptions().radiation.clightRsla;
    Sums total;
    std::vector<std::size_t> pos(sites);
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        auto const s = owner[p];
        auto const read = [&] { return replies[s].values.at(pos[s]++); };
        Sums patch;
        if (run.output) {
            auto const& [level, box] = leaves[p];
            double const dx = 1. / (run.width * amr::refinementPower(level));
            GaussianPulse const exact(run.finalTime / ratio, dx);
            forEach(box, [&](auto const& i) {
                double const x = (i[0] + .5) * dx;
                State const u{read(), read()}, ref = exact(x);
                patch.sample(dx, u, ref);
                file << x << ',' << u[0] << ',' << u[1] << ',' << ref[0] << ',' << ref[1]
                     << ',' << level << ',' << dx << '\n';
            });
        } else {
            patch = {read(), read(), read()};
        }
        total.energy += patch.energy;
        total.e2 += patch.e2;
        total.f2 += patch.f2;
    }
    if (run.output) file.close();
    for (std::size_t s = 0; s < sites; ++s)
        if (pos[s] != replies[s].values.size()) throw std::runtime_error("Excess P1 owner data");
    double const mean = GaussianPulse(0., 1.)(.5)[0];
    if (!(std::abs(total.energy - mean) <= 1.e-10 * mean))
        throw std::runtime_error("P1 pulse energy budget failed");
    if (a.distributed) {
        std::size_t const exchanges = active > 1 ? active * steps : 0;
        std::printf("localities=%zu halo_bytes=%zu halo_buffers=%zu transfer_bytes=%zu "
                    "transfer_buffers=%zu remote_cells=%zu mixed_faces=%zu remote_mixed_faces=%zu "
                    "validation_reductions=%zu\n", sites, exchanges * 4 * sizeof(double),
            exchanges * (active == 2 ? 1 : 2), bytes, 2 * (sites - 1), cells - replies.front().cells,
            mixed, remoteMixed, sites > 1 ? std::size_t(steps) + 1 : 0);
    }
    std::printf("amr dimensions=1 layout=%s patches=%zu cells=%zu finest_level=%d "
                "layout_changes=0 stepping=synchronized fine_steps=%d cell_updates=%zu\n",
        a.layout.c_str(), leaves.size(), cells, finest, steps, cells * steps);
    std::printf("steps=%d energy=%.15g telegraph_l2_E=%.12g telegraph_l2_F=%.12g\n", steps,
        total.energy, std::sqrt(total.e2), std::sqrt(total.f2));
}

}    // namespace problems::pn_pulse
