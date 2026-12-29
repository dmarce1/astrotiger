// Moving material in a periodic gray slab, using the native FV1 radiation
// step. The gas belongs to its cell and participates only in local exchange.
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
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>

#include "amr_gaussian_moments.hpp"
#include "amr_pn_zero.hpp"
#include "amr_workers.hpp"
#include "constants.hpp"
#ifdef OCTOII_CUDA
#include "cuda_radiation_exchange.hpp"
#endif
#include "gray_state.hpp"
#include "m2_transport.hpp"
#include "m3_transport.hpp"
#include "m4_transport.hpp"
#include "opacities.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "radiation.hpp"
#include "radiation_state.hpp"

namespace problems::gray_slab {

using moment_pulse::Job;
using monopole::Layout;
using monopole::Reply;
using monopole::background;
using monopole::gamma;
using monopole::heat;

constexpr double velocity = .01, gasEnergy = heat + .5 * (velocity * velocity);
constexpr Opacities opacity{10, 40, 30};
constexpr int fields[]{0, 2, 4, 6, 9};
using M1 = RadiationState<double, 3>;

struct Budget {
    double energy = 0, momentum = 0;

    void add(double dx, double ratio, double c, double e, double f, double gas, double mx) {
        energy += dx * (gas + ratio * e);
        momentum += dx * (mx + ratio * f / c);
    }
};

// Reflection about y=0 and z=0 eliminates the odd transverse powers.
// Preserve independently rounded yy, xyy, xxyy and yyyy, even though
// axial symmetry would determine their values in exact arithmetic.
template <int n>
struct Line : moment_pulse::Ring {
    using State = std::array<double, fields[n]>;
    using Traces = moment_pulse::Endpoints<State>;
    struct HostCell {
        State u{};
        double gas = gasEnergy, mx = velocity;
    };
#ifdef OCTOII_CUDA
    struct NoWorkspace {};
    using Cell = std::conditional_t<n == 1, astro_cuda::SlabCell, HostCell>;
    [[no_unique_address]] std::conditional_t<n == 1, astro_cuda::SlabWorkspace, NoWorkspace> work;
#else
    using Cell = HostCell;
#endif
    static constexpr int index[]{0, 1, 4, 7, 9, 12, 16, 19, 23};
    std::vector<Cell> cells;
    Constants const constants = getCodeConstants();
    double const ratio = getOptions().radiation.clightRsla;
    double const mu = std::sqrt(std::sqrt(background / constants.aR)) * constants.kB /
        ((gamma - 1) * constants.amu * heat);

    void append(double e) {
        auto &u = cells.emplace_back(Cell{{}, gasEnergy, velocity}).u;
        u[0] = e;
        if constexpr (n >= 2) u[2] = u[3] = e / 3;
        if constexpr (n == 4) {
            u[6] = u[8] = e / 5;
            u[7] = e / 15;
        }
    }

    static auto expand(State const& u) {
        if constexpr (n == 1) {
            return M1({u[1], 0., 0., u[0]});
        } else {
            GrayState<double, 1, n> full{};
            for (int j = 0; j < fields[n]; ++j) full[index[j]] = u[j];
            return full;
        }
    }

    static State compact(auto const& u) {
        State result;
        int j = 0;
        for (int f = 0; f < int(u.size()); ++f) {
            if (j < fields[n] && f == index[j]) {
                result[j++] = u[f];
            } else if (u[f] != 0) {
                throw std::runtime_error("Broken transverse reflection in gray slab");
            }
        }
        return result;
    }

    // All permitted cells have chi*dx <= 1. The M1 HLL solve needs
    // the adjacent means. Higher moments send their half fluxes directly.
    static Traces traces(State const& u) {
        if constexpr (n == 1) {
            return {u, u};
        } else {
            auto const full = expand(u);
            auto const q = full.close();
            return {compact(full.template splitFlux<true>(0, -1, q)),
                compact(full.template splitFlux<true>(0, 1, q))};
        }
    }

    static State face(State const& left, State const& right) {
        if constexpr (n == 1) {
            auto const flux = solveRiemannProblem(expand(left), expand(right), 0);
            return {flux[3], flux[0]};
        } else {
            State flux;
            for (int j = 0; j < fields[n]; ++j) flux[j] = left[j] + right[j];
            return flux;
        }
    }

    bool exchange(Cell& cell, double dt) const {
        auto u = expand(cell.u);
        std::array<double, 4> gas{cell.mx, 0., 0., cell.gas};
        if constexpr (n == 1) {
            solveImplicitRadiation(u, gas, 1., mu, opacity, gamma, dt, nullptr, ratio);
            cell.u = {u[3], u[0]};
            if (u[1] != 0 || u[2] != 0) return false;
        } else {
            if constexpr (n == 2)
                radiation::solveImplicitM2(u, gas, 1., mu, opacity, gamma, dt, nullptr, ratio, true);
            if constexpr (n == 3)
                radiation::solveImplicitM3(u, gas, 1., mu, opacity, gamma, dt, nullptr, ratio, true);
            if constexpr (n == 4)
                radiation::solveImplicitM4(u, gas, 1., mu, opacity, gamma, dt, nullptr, ratio, true);
            cell.u = compact(u);
        }
        cell.mx = gas[0];
        cell.gas = gas[3];
        return gas[1] == 0 && gas[2] == 0 && std::isfinite(cell.gas) &&
            std::abs(cell.mx) < constants.c && cell.gas > .5 * cell.mx * cell.mx &&
            cell.u[0] > 0 && u.sanityCheck();
    }

    bool step(Job const& job, Layout const& owned, double dt) {
        Traces first, last;
        bool valid = true;
        try {
            if (!cells.empty()) {
                first = traces(cells.front().u);
                last = cells.size() == 1 ? first : traces(cells.back().u);
            }
        } catch (...) {
            // Every participant completes this halo and the failure vote
            // before any result can be published.
            valid = false;
        }
        auto const outside = halo(job.active, first, last);
        if (!valid || cells.empty()) return valid;
        bool batch = false;
#ifdef OCTOII_CUDA
        if constexpr (n == 1) batch = astro_cuda::enabled(cells.size());
#endif
        State low = face(outside.plus, first.minus), plus = first.plus;
        std::size_t j = 0;
        for (auto const& [level, box] : owned) {
            double const dx = 1. / (job.width * amr::refinementPower(level));
            double const scale = n == 1 ? dt / (ratio * dx) : 2 * (constants.c * dt / ratio) / dx;
            auto const end = j + box.volume();
            for (; j < end; ++j) {
                auto const right = j + 1 == cells.size() ? outside :
                    j + 2 == cells.size() ? last : traces(cells[j + 1].u);
                State const high = face(plus, right.minus);
                auto& cell = cells[j];
                for (int f = 0; f < fields[n]; ++f) {
                    if constexpr (n == 1)
                        cell.u[f] += scale * (low[f] - high[f]);
                    else
                        cell.u[f] -= scale * (.5 * high[f] - .5 * low[f]);
                }
                if (!batch && !exchange(cell, dt)) return false;
                low = high;
                plus = right.plus;
            }
        }
#ifdef OCTOII_CUDA
        if constexpr (n == 1) {
            if (batch && !work.exchange(cells, {constants.c, constants.amu, constants.kB,
                    constants.aR, mu, gamma, ratio, dt, opacity})) {
                for (auto &cell : cells)
                    if (!exchange(cell, dt)) return false;
            }
        }
#endif
        return true;
    }
};

template <int n>
Reply evolve(Job job) {
    Line<n> line;
    Layout owned;
    Reply reply;
    bool valid = true;
    try {
        if (!job.boxes.empty())
            owned = amr::distributed::unpackLayout<1>(std::move(job.boxes), job.finest);
        int count = 0;
        for (auto const& p : owned) count += p.box.volume();
        line.cells.reserve(count);
        for (auto const& [level, box] : owned) {
            double const dx = 1. / (job.width * amr::refinementPower(level));
            monopole::Initial const average(true, dx);
            forEach(box, [&](auto const& i) {
                double const x = (i[0] + .5) * dx;
                // Match the native one-point quadrature on a uniform grid.
                line.append(job.finest ? average(x) :
                    background * (1 + .25 * std::cos(2 * std::numbers::pi * x)));
                ++reply.cells;
            });
        }
        valid &= (line.rank < std::size_t(job.active)) == !line.cells.empty();
    } catch (...) {
        valid = false;
    }
    line.check(valid);
    double const dxMin = 1. / (job.width * amr::refinementPower(job.finest));
    double const limit = (n == 1 ? .8 : .6) * dxMin * line.ratio;
    for (double time = 0; time < job.end; ++reply.steps) {
        double const dt = std::min(job.end - time, limit);
        if (!(time + dt > time) || reply.steps == std::numeric_limits<int>::max())
            throw std::runtime_error("Gray slab clock stalled");
        try {
            valid = line.step(job, owned, dt);
        } catch (...) {
            valid = false;
        }
        line.check(valid);
        time += dt;
    }
    line.verify(job, reply, fields[n]);
    auto& data = reply.values;
    if (job.output) {
        // M1 pressure is reconstructed from E and H at the console.
        data.reserve((n + 3) * line.cells.size());
        for (auto const& cell : line.cells) {
            auto const& u = cell.u;
            data.push_back(u[0]);
            data.push_back(u[1]);
            if constexpr (n >= 2) data.push_back(u[2]);
            if constexpr (n >= 3) data.push_back(u[4]);
            if constexpr (n == 4) data.push_back(u[6]);
            data.push_back(cell.gas);
            data.push_back(cell.mx);
        }
    } else {
        data.reserve(2 * owned.size());
        std::size_t j = 0;
        for (auto const& [level, box] : owned) {
            double const dx = 1. / (job.width * amr::refinementPower(level));
            Budget patch;
            forEach(box, [&](auto const&) {
                auto const& cell = line.cells[j++];
                patch.add(dx, line.ratio, line.constants.c, cell.u[0], cell.u[1], cell.gas, cell.mx);
            });
            data.insert(data.end(), {patch.energy, patch.momentum});
        }
    }
    return reply;
}

inline Reply solve(Job job) {
    switch (job.degree) {
    case 1: return gray_slab::evolve<1>(std::move(job));
    case 2: return gray_slab::evolve<2>(std::move(job));
    case 3: return gray_slab::evolve<3>(std::move(job));
    case 4: return gray_slab::evolve<4>(std::move(job));
    default: throw std::invalid_argument("Unsupported gray slab degree");
    }
}

}    // namespace problems::gray_slab

HPX_PLAIN_ACTION(problems::gray_slab::solve, amrGraySlab_action);

namespace problems::gray_slab {

inline void adaptive(Run const& run, int n, std::ofstream (*profile)(Run const&, std::string const&)) {
    auto const& r = getOptions().radiation;
    if (r.grouped() || r.compton != radiation::Compton::none || r.gasTemperature != 0 || r.pairs)
        throw std::invalid_argument("Moving AMR slab requires gray exchange");
    auto const [leaves, owner, replies, finest, steps] =
        moment_pulse::distribute<amrGraySlab_action>(run, n, true, fields[n], solve);
    std::ofstream file;
    if (run.output) {
        std::string const columns = n == 4 ? ",Pxx,Qxxx,Rxxxx" : n == 3 ? ",Pxx,Qxxx" : ",Pxx";
        file = profile(run, columns + ",gas_energy,gas_momentum,level,dx");
    }
    double const c = getCodeConstants().c;
    Budget total;
    std::vector<std::size_t> pos(replies.size());
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        auto const s = owner[p];
        auto const read = [&] { return replies[s].values.at(pos[s]++); };
        Budget patch;
        if (run.output) {
            auto const& [level, box] = leaves[p];
            double const dx = 1. / (run.width * amr::refinementPower(level));
            forEach(box, [&](auto const& i) {
                double const e = read(), f = read();
                file << (i[0] + .5) * dx << ',' << e << ',' << f;
                if (n == 1) file << ',' << M1({f, 0., 0., e}).flux(0)[0];
                for (int k = 2; k <= n; ++k) file << ',' << read();
                double const eg = read(), mx = read();
                file << ',' << eg << ',' << mx << ',' << level << ',' << dx << '\n';
                patch.add(dx, r.clightRsla, c, e, f, eg, mx);
            });
        } else {
            patch = {read(), read()};
        }
        total.energy += patch.energy;
        total.momentum += patch.momentum;
    }
    if (run.output) file.close();
    for (std::size_t s = 0; s < replies.size(); ++s)
        if (pos[s] != replies[s].values.size()) throw std::runtime_error("Excess gray slab owner data");
    double const initial = gasEnergy + r.clightRsla * background;
    if (!(std::abs(total.energy - initial) <= 1.e-10 * initial &&
            std::abs(total.momentum - velocity) <= 1.e-10 * velocity))
        throw std::runtime_error("Moving gray slab budget failed");
    std::printf("steps=%d radiation.clightRsla=%g energy=%.15g momentum=%.15g\n",
        steps, r.clightRsla, total.energy, total.momentum);
}

}    // namespace problems::gray_slab
