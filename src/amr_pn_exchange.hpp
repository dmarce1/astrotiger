// Fixed, synchronous P1 slab with moving material. Included only from pn_run.cpp.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <fstream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>

#include "amr_collectives.hpp"
#include "amr_layout.hpp"
#include "amr_partition.hpp"
#include "amr_pn_pulse.hpp"
#include "amr_pn_zero.hpp"
#include "amr_workers.hpp"
#include "constants.hpp"
#include "options.hpp"
#include "pn_exchange.hpp"
#include "problems.hpp"

namespace problems::pn_exchange {

namespace d = amr::distributed;
using pn_pulse::Job;
using pn_pulse::Line;
using pn_pulse::Reply;
using pn_pulse::State;
using monopole::background;
using monopole::heat;
constexpr double velocity = .01, gasEnergy = heat + .5 * velocity * velocity;

inline monopole::Layout layout(int width) {
    auto const &a = getOptions().amr;
    std::vector<std::vector<amr::PointD<1>>> tags(a.levels);
    // Tag the front streaming along the gas motion. The initial radiation
    // force from transport is proportional to -dPxx/dx, normalized here by
    // its peak. The opposite front is a coarse control on the same period.
    if (a.levels) {
        double const phase = 2 * std::numbers::pi / width;
        for (int i = 0; i < width; ++i)
            if (std::sin((i + .5) * phase) >= a.threshold) tags.front().push_back({i});
    }
    auto const mode = a.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
    auto leaves = amr::makeLayout<1>(width, std::move(tags), mode, a.blockSize);
    amr::validateLayout(leaves, width, a.levels);
    std::ranges::sort(leaves, {}, [&](auto const &p) {
        return p.box.lowerBound(0) * amr::refinementPower(a.levels - p.level);
    });
    return leaves;
}

struct Sums {
    double energy = 0, momentum = 0;

    void add(double dx, State const &u, State const &gas, double ratio, double momentumScale) {
        energy += dx * (gas[0] + ratio * u[0]);
        momentum += dx * (gas[1] + momentumScale * u[1]);
    }
};

// Only E,H travel. Material (Eg,mx) is resident, with the two zero
// transverse components materialized only for the local implicit solve.
inline Reply solve(Job job) {
    Line line;
    monopole::Layout owned;
    std::vector<State> gas;
    Reply reply;
    auto &data = reply.values;
    auto const c = getCodeConstants();
    double const ratio = getOptions().radiation.clightRsla;
    double const limit = .6 * (1. / (job.width * amr::refinementPower(job.finest))) * ratio / c.c;
    double const temperature = std::sqrt(std::sqrt(background / c.aR));
    double const mu = temperature * c.kB / ((monopole::gamma - 1) * c.amu * heat);
    auto const check = [&](bool ok) {
        if (line.sites > 1) ok = !d::maximum({double(!ok), 0, 0, 0})[0];
        if (!ok) throw std::runtime_error("Invalid moving P1 owner state");
    };
    bool valid = true;
    try {
        if (!job.boxes.empty())
            owned = d::unpackLayout<1>(std::move(job.boxes), job.finest);
        for (auto const &p : owned) reply.cells += p.box.volume();
        line.cells.reserve(reply.cells);
        gas.resize(reply.cells, {gasEnergy, velocity});
        // The native slab samples midpoints. Keep the actual starting
        // quadrature per patch even when the mixed mesh breaks symmetry.
        data.reserve(owned.size() + (job.output ? 4 * gas.size() : 2 * owned.size()) + 1);
        for (auto const &[level, box] : owned) {
            double const dx = 1. / (job.width * amr::refinementPower(level));
            double initial = 0;
            forEach(box, [&](auto const &i) {
                double const x = (i[0] + .5) * dx;
                double const e = background * (1 + .25 * std::cos(2 * std::numbers::pi * x));
                line.cells.push_back({e, 0.});
                initial += e * dx;
            });
            data.push_back(initial);
        }
        valid = (line.rank < std::size_t(job.active)) == !line.cells.empty();
    } catch (...) {
        valid = false;
    }
    check(valid);
    bool crossing = false;
    for (double time = 0; time < job.end; ++reply.steps) {
        double const dt = std::min(job.end - time, limit);
        if (!(time + dt > time) || reply.steps == std::numeric_limits<int>::max())
            throw std::runtime_error("Moving P1 clock stalled");
        try {
            auto const [left, right] = line.endpoints(job.active);
            State low{}, high{}, rate{};
            if (reply.cells) line.angular.upwind(left, line.cells.front(), low);
            double const h = dt * c.c / ratio;
            std::size_t j = 0;
            for (auto const &[level, box] : owned) {
                double const dx = 1. / (job.width * amr::refinementPower(level));
                double const scale = 2 * h / dx;
                auto const end = j + box.volume();
                for (; j < end; ++j) {
                    auto &u = line.cells[j];
                    // PnDG<1> uses the same oriented traces on both sides.
                    // Save the high flux before replacing the old cell.
                    line.angular.upwind(u, j + 1 == gas.size() ? right : line.cells[j + 1], high);
                    for (int l = 0; l < 2; ++l)
                        u[l] += .5 * (scale * low[l]) - .5 * (scale * high[l]);
                    low = high;
                    std::array material{gas[j][1], 0., 0., gas[j][0]};
                    radiation::pnStage(u, rate, material, 1., mu, {10, 40, 30}, monopole::gamma, dt, ratio);
                    gas[j] = {material[3], material[0]};
                    valid &= u[0] > 0 && std::abs(u[1]) <= u[0] && material[3] > .5 * material[0] * material[0];
                }
            }
            crossing |= high[0] != 0;
        } catch (...) {
            valid = false;
        }
        // No owner publishes a partial state or starts a halo after a failed solve.
        check(valid);
        time += dt;
    }
    std::size_t const exchanges = reply.cells && job.active > 1 ? reply.steps : 0;
    if (line.bytes != 4 * sizeof(double) * exchanges ||
        line.packets != (job.active == 2 ? 1 : 2) * exchanges)
        throw std::runtime_error("Incomplete moving P1 endpoint exchange");
    if (exchanges) data.push_back(double(crossing));
    if (job.output) {
        for (std::size_t j = 0; j < gas.size(); ++j) {
            auto const &u = line.cells[j];
            data.insert(data.end(), {u[0], u[1], gas[j][0], gas[j][1]});
        }
    } else {
        std::size_t j = 0;
        for (auto const &[level, box] : owned) {
            double const dx = 1. / (job.width * amr::refinementPower(level));
            Sums patch;
            auto const end = j + box.volume();
            for (; j < end; ++j) patch.add(dx, line.cells[j], gas[j], ratio, ratio / c.c);
            data.insert(data.end(), {patch.energy, patch.momentum});
        }
    }
    return reply;
}

}    // namespace problems::pn_exchange

HPX_PLAIN_ACTION(problems::pn_exchange::solve, amrPnExchange_action);

namespace problems::pn_exchange {

inline void adaptive(Run const &run, std::ofstream (*profile)(Run const &)) {
    auto const &a = getOptions().amr;
    auto const sites = d::sites();
    if (run.name != "radiation_p1" || run.order != 1 || a.subcycle || a.regridInterval ||
        a.regridByFineStep || a.batchCycles || a.partition != AmrPartition::level ||
        a.levels > 1 || a.ratio != 2 || (sites > 1 && !a.distributed))
        throw std::invalid_argument("Moving P1 AMR requires synchronized fixed 2:1 FV1 leaves");
    auto const leaves = layout(run.width);
    auto const active = std::min(sites, leaves.size());
    auto const owner = d::partition<1>(leaves, a.levels, active, false);
    int finest = 0;
    for (auto const &p : leaves) finest = std::max(finest, p.level);
    std::vector<Job> jobs(sites, {run.width, finest, int(active), run.finalTime, run.output, {}});
    std::vector<int> counts(sites);
    std::vector<std::size_t> pos(sites);
    std::size_t mixed = 0, remote = 0, bytes = 0;
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        auto const &[level, box] = leaves[p];
        auto const s = owner[p], q = (p + 1) % leaves.size();
        if (q && (owner[q] < s || owner[q] > s + 1))
            throw std::runtime_error("Noncontiguous moving P1 owner interval");
        if (level != leaves[q].level) {
            ++mixed;
            remote += s != owner[q];
        }
        auto &boxes = jobs[s].boxes;
        boxes.push_back(level);
        boxes.push_back(box.lowerBound(0));
        boxes.push_back(box.upperBound(0));
        counts[s] += box.volume();
    }
    for (std::size_t s = 1; s < sites; ++s) bytes += jobs[s].bytes();
    auto const replies = monopole::launch<amrPnExchange_action>(std::move(jobs), solve);
    int const steps = replies.front().steps;
    std::size_t cells = 0;
    for (std::size_t s = 0; s < sites; ++s) {
        auto const &r = replies[s];
        if (steps < 1 || r.steps != steps || r.cells != counts[s])
            throw std::runtime_error("Incomplete moving P1 owner work");
        cells += r.cells;
        if (s) bytes += r.bytes();
    }

    double initial = 0;
    std::size_t streaming = 0;
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        auto const s = owner[p], q = (p + 1) % leaves.size();
        auto const &data = replies[s].values;
        initial += data.at(pos[s]++);
        if (s != owner[q]) {
            bool const crossing = data.at(pos[s]++) != 0;
            streaming += crossing && leaves[p].level != leaves[q].level;
        }
    }
    std::ofstream file;
    if (run.output) {
        file = profile(run);
        file << "x,E,F,Pxx,gas_energy,gas_momentum,level,dx\n";
    }
    double const ratio = getOptions().radiation.clightRsla;
    double const momentumScale = ratio / getCodeConstants().c;
    Sums total;
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        auto const s = owner[p];
        auto const read = [&] { return replies[s].values.at(pos[s]++); };
        Sums patch;
        if (run.output) {
            auto const &[level, box] = leaves[p];
            double const dx = 1. / (run.width * amr::refinementPower(level));
            forEach(box, [&](auto const &i) {
                State const u{read(), read()}, gas{read(), read()};
                patch.add(dx, u, gas, ratio, momentumScale);
                file << (i[0] + .5) * dx << ',' << u[0] << ',' << u[1] << ',' << (1. / 3) * u[0]
                     << ',' << gas[0] << ',' << gas[1] << ',' << level << ',' << dx << '\n';
            });
        } else {
            patch = {read(), read()};
        }
        total.energy += patch.energy;
        total.momentum += patch.momentum;
    }
    if (run.output) file.close();
    for (std::size_t s = 0; s < sites; ++s)
        if (pos[s] != replies[s].values.size()) throw std::runtime_error("Excess moving P1 owner data");
    double const start = gasEnergy + ratio * initial;
    double const de = total.energy - start, dm = total.momentum - velocity;
    if (!(std::abs(de) <= 1.e-10 * start && std::abs(dm) <= 1.e-10 * velocity))
        throw std::runtime_error("Moving P1 conservation check failed");
    if (a.distributed) {
        std::size_t const exchanges = active > 1 ? active * steps : 0;
        std::printf("localities=%zu halo_bytes=%zu halo_buffers=%zu transfer_bytes=%zu "
                    "transfer_buffers=%zu remote_cells=%zu mixed_faces=%zu remote_mixed_faces=%zu "
                    "remote_active_mixed_faces=%zu validation_reductions=%zu\n",
            sites, exchanges * 4 * sizeof(double), exchanges * (active == 2 ? 1 : 2),
            bytes, 2 * (sites - 1), cells - replies.front().cells, mixed, remote, streaming,
            sites > 1 ? std::size_t(steps) + 1 : 0);
    }
    std::printf("amr dimensions=1 layout=%s patches=%zu cells=%zu finest_level=%d "
                "layout_changes=0 stepping=synchronized fine_steps=%d cell_updates=%zu\n",
        a.layout.c_str(), leaves.size(), cells, finest, steps, cells * steps);
    std::printf("steps=%d radiation.clightRsla=%g energy=%.17g momentum=%.17g "
                "initial_energy=%.17g initial_momentum=%.17g energy_residual=%.17g momentum_residual=%.17g\n",
        steps, ratio, total.energy, total.momentum, start, velocity, de, dm);
}

}    // namespace problems::pn_exchange
