// Axial gray moments on fixed, synchronous FV leaves. Only radiation_run.cpp
// owns the HPX action. Layout and owner launch are shared with the slab P_N runs.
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
#include <string>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_collectives.hpp"
#include "amr_partition.hpp"
#include "amr_pn_zero.hpp"
#include "amr_workers.hpp"
#include "gaussian_pulse.hpp"
#include "gray_scattering.hpp"
#include "gray_state.hpp"
#include "opacities.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems::moment_pulse {

namespace d = amr::distributed;
using monopole::Layout;
using monopole::Reply;
constexpr double chi = kGaussianOpacities.chi;

struct Job {
    int width, finest, active, degree;
    double end;
    bool output;
    std::vector<std::uint16_t> boxes;

    std::size_t bytes() const {
        return 4 * sizeof(int) + sizeof(double) + sizeof(bool) + boxes.size() * sizeof(std::uint16_t);
    }
    void serialize(auto& ar, unsigned) {
        ar & width & finest & active & degree & end & output & boxes;
    }
};

struct Sums {
    double energy = 0, flux = 0, e2 = 0, f2 = 0;

    void sample(double dx, double e, double f, std::array<double, 2> const& ref) {
        double const de = e - ref[0], df = f - ref[1];
        energy += dx * e;
        flux += dx * f;
        e2 += dx * (de * de);
        f2 += dx * (df * df);
    }
};

template <class State>
struct Endpoints {
    State minus{}, plus{};
};

struct Ring {
    std::size_t const rank = d::rank(), sites = d::sites();
    std::size_t bytes = 0, packets = 0;

    // A two-owner ring packs both faces in one buffer per direction.
    // Low endpoint first, including when the payload holds HLL states.
    template <class State>
    Endpoints<State> halo(std::size_t active, Endpoints<State> const& first,
        Endpoints<State> const& last) {
        auto const count = first.minus.size();
        if (active == 1) return {first.minus, last.plus};
        auto const prev = (rank + active - 1) % active, next = (rank + 1) % active;
        std::vector<std::vector<double>> send(sites);
        auto const append = [&](std::size_t peer, State const& u) {
            auto& packet = send[peer];
            packets += packet.empty();
            packet.insert(packet.end(), u.begin(), u.end());
            bytes += u.size() * sizeof(double);
        };
        if (rank < active) {
            append(prev, first.minus);
            append(next, last.plus);
        }
        auto const received = d::exchange(std::move(send));
        if (rank >= active) return {};
        auto const& a = received[prev];
        auto const& b = received[next];
        if (a.size() != (prev == next ? 2 : 1) * count || b.size() != a.size())
            throw std::runtime_error("Incomplete slab trace");
        Endpoints<State> result;
        std::copy_n(a.end() - count, count, result.plus.begin());
        std::copy_n(b.begin(), count, result.minus.begin());
        return result;
    }

    void check(bool ok) const {
        if (sites > 1) ok = !d::maximum({double(!ok), 0, 0, 0})[0];
        if (!ok) throw std::runtime_error("Invalid slab moment owner state");
    }

    void verify(Job const& job, Reply const& reply, std::size_t fields) const {
        std::size_t const exchanges = reply.cells && job.active > 1 ? reply.steps : 0;
        if (bytes != 2 * fields * sizeof(double) * exchanges ||
            packets != (job.active == 2 ? 1 : 2) * exchanges)
            throw std::runtime_error("Incomplete slab endpoint exchange");
    }
};

template <int n>
struct Line : Ring {
    using State = GrayState<double, 1, n, true>;
    using Traces = Endpoints<State>;
    std::vector<State> cells;

    // W >= 8 implies chi*dx < 1 on both sides of every face. The native
    // split has unit jump coefficient throughout this optical-depth range.
    static Traces traces(State const& u) {
        auto const q = u.close();
        return {u.template splitFlux<true>(0, -1, q), u.template splitFlux<true>(0, 1, q)};
    }

    bool step(Job const& job, Layout const& owned, double h) {
        Traces first, last;
        bool valid = true;
        try {
            if (!cells.empty()) {
                first = traces(cells.front());
                last = cells.size() == 1 ? first : traces(cells.back());
            }
        } catch (...) {
            // Complete the same exchange even on closure failure. No peer
            // may publish results or enter another step before the vote.
            valid = false;
        }
        auto const outside = halo(job.active, first, last);
        if (!valid || cells.empty()) return valid;
        auto const factors = radiation::scatteringFactors(chi * h);
        State low;
        for (int f = 0; f <= n; ++f) low[f] = outside.plus[f] + first.minus[f];
        State plus = first.plus;
        std::size_t j = 0;
        for (auto const& [level, box] : owned) {
            double const dx = 1. / (job.width * amr::refinementPower(level));
            double const scale = 2 * h / dx;
            auto const end = j + box.volume();
            for (; j < end; ++j) {
                auto const right = j + 1 == cells.size() ? outside :
                    j + 2 == cells.size() ? last : traces(cells[j + 1]);
                // Match HyperSubgrid::addFluxDifference on the line, with
                // a scale set by the receiving cell width. Retaining the
                // next trace lets us overwrite each cell after one closure.
                auto& u = cells[j];
                for (int f = 0; f <= n; ++f) {
                    double const high = plus[f] + right.minus[f];
                    u[f] -= scale * (.5 * high - .5 * low[f]);
                    low[f] = high;
                }
                plus = right.plus;
                // Scattering<1,1,n,true>: implicit relaxation at fixed E.
                for (int f = 1; f <= n; ++f) {
                    u[f] *= factors.damping;
                    if (f % 2 == 0) {
                        double const a = factors.fraction;
                        u[f] += a > 0 && a < (f + 1) * std::numeric_limits<double>::min() ?
                            a * u[0] / (f + 1) : (a / (f + 1)) * u[0];
                    }
                }
                valid &= u.sanityCheck();
            }
        }
        return valid;
    }
};

template <int n>
Reply evolve(Job job) {
    Line<n> line;
    Layout owned;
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
                double const x = (i[0] + .5) * dx;
                // Native order one uses one Gauss point. On a mixed mesh
                // integrate the pulse so refinement cannot change its mass.
                double const e = job.finest ? pulse(x)[0] : GaussianPulse::energy(x);
                auto& u = line.cells.emplace_back();
                u[1] = 0;
                if constexpr (n >= 3) u[3] = 0;
                u[0] = e;
                u[2] = e / 3;
                if constexpr (n == 4) u[4] = e / 5;
#ifndef NDEBUG
                valid &= std::isfinite(e) && e > 0;
#endif
                ++reply.cells;
            });
        }
        valid &= (line.rank < std::size_t(job.active)) == !line.cells.empty();
    } catch (...) {
        valid = false;
    }
    line.check(valid);
    for (double time = 0; time < job.end; ++reply.steps) {
        double const dt = std::min(job.end - time, limit);
        if (!(time + dt > time) || reply.steps == std::numeric_limits<int>::max())
            throw std::runtime_error("Gaussian pulse clock stalled");
        try {
            valid = line.step(job, owned, dt / ratio);
        } catch (...) {
            valid = false;
        }
        line.check(valid);
        time += dt;
    }
    line.verify(job, reply, n + 1);
    auto& data = reply.values;
    if (job.output) {
        data.reserve((n + 1) * line.cells.size());
        for (auto const& u : line.cells) data.insert(data.end(), u.begin(), u.end());
    } else {
        // One partial per patch, in the same order as the CSV path.
        data.reserve(4 * owned.size());
        std::size_t j = 0;
        for (auto const& [level, box] : owned) {
            double const dx = 1. / (job.width * amr::refinementPower(level));
            GaussianPulse const exact(job.end / ratio, dx);
            Sums sum;
            forEach(box, [&](auto const& i) {
                auto const& u = line.cells[j++];
                sum.sample(dx, u[0], u[1], exact((i[0] + .5) * dx));
            });
            data.insert(data.end(), {sum.energy, sum.flux, sum.e2, sum.f2});
        }
    }
    return reply;
}

inline Reply solve(Job job) {
    switch (job.degree) {
    case 2: return evolve<2>(std::move(job));
    case 3: return evolve<3>(std::move(job));
    case 4: return evolve<4>(std::move(job));
    default: throw std::invalid_argument("Unsupported Gaussian moment degree");
    }
}

}    // namespace problems::moment_pulse

HPX_PLAIN_ACTION(problems::moment_pulse::solve, amrMomentPulse_action);

namespace problems::moment_pulse {

struct Solution {
    Layout leaves;
    std::vector<std::size_t> owner;
    std::vector<Reply> replies;
    int finest, steps;
};

template <class Action>
Solution distribute(Run const& run, int degree, bool coupled, std::size_t fields, Reply (*worker)(Job)) {
    auto const& a = getOptions().amr;
    if (run.width < (coupled ? 40 : 8) || run.order != 1 || a.subcycle || a.regridInterval || a.regridByFineStep ||
        a.batchCycles || a.partition != AmrPartition::level || getOptions().hydro.weno())
        throw std::invalid_argument("Slab moments require thin fixed synchronized FV1 leaves");
    auto leaves = monopole::layout(run.width, coupled);
    amr::validateLayout(leaves, run.width, a.levels);
    auto const start = [&](auto const& p) {
        return p.box.lowerBound(0) * amr::refinementPower(a.levels - p.level);
    };
    std::ranges::sort(leaves, {}, start);
    auto const sites = d::sites();
    if (sites > 1 && !a.distributed)
        throw std::invalid_argument("Multiple moment owners require distributed AMR");
    auto const active = std::min(sites, leaves.size());
    auto owner = d::partition<1>(leaves, a.levels, active, false);
    int finest = 0;
    for (auto const& p : leaves) finest = std::max(finest, p.level);
    std::vector<Job> jobs(sites, {run.width, finest, int(active), degree, run.finalTime, run.output, {}});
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
            throw std::runtime_error("Noncontiguous slab owner interval");
        auto& boxes = jobs[s].boxes;
        boxes.push_back(level);
        boxes.push_back(box.lowerBound(0));
        boxes.push_back(box.upperBound(0));
        counts[s] += box.volume();
    }
    for (std::size_t s = 1; s < sites; ++s) bytes += jobs[s].bytes();
    auto replies = monopole::launch<Action>(std::move(jobs), worker);
    int const steps = replies.front().steps;
    std::size_t cells = 0;
    for (std::size_t s = 0; s < sites; ++s) {
        auto const& r = replies[s];
        if (steps < 1 || r.steps != steps || r.cells != counts[s])
            throw std::runtime_error("Incomplete slab owner work");
        if (s) bytes += r.bytes();
        cells += r.cells;
    }
    if (a.distributed) {
        std::size_t const exchanges = active > 1 ? active * steps : 0;
        std::printf("localities=%zu halo_bytes=%zu halo_buffers=%zu transfer_bytes=%zu "
                    "transfer_buffers=%zu remote_cells=%zu mixed_faces=%zu remote_mixed_faces=%zu "
                    "validation_reductions=%zu\n", sites, exchanges * 2 * fields * sizeof(double),
            exchanges * (active == 2 ? 1 : 2), bytes, 2 * (sites - 1), cells - replies.front().cells,
            mixed, remoteMixed, sites > 1 ? std::size_t(steps) + 1 : 0);
    }
    std::printf("amr dimensions=1 layout=%s patches=%zu cells=%zu finest_level=%d "
                "layout_changes=0 stepping=synchronized fine_steps=%d cell_updates=%zu\n",
        a.layout.c_str(), leaves.size(), cells, finest, steps, cells * steps);
    std::printf("angular_degree=%d\n", degree);
    return {std::move(leaves), std::move(owner), std::move(replies), finest, steps};
}

inline void adaptive(Run const& run, int degree, std::ofstream (*profile)(Run const&, std::string const&)) {
    auto const [leaves, owner, replies, finest, steps] =
        distribute<amrMomentPulse_action>(run, degree, false, degree + 1, solve);
    auto const sites = replies.size();
    std::ofstream file;
    if (run.output) {
        std::string const fields = degree == 2 ? ",Pxx" : degree == 3 ? ",Pxx,Qxxx" : ",Pxx,Qxxx,Rxxxx";
        file = profile(run, fields + ",E_telegraph,F_telegraph,level,dx");
    }
    double const ratio = getOptions().radiation.clightRsla;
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
                double const e = read(), f = read();
                auto const ref = exact(x);
                patch.sample(dx, e, f, ref);
                file << x << ',' << e << ',' << f;
                for (int j = 2; j <= degree; ++j) file << ',' << read();
                file << ',' << ref[0] << ',' << ref[1] << ',' << level << ',' << dx << '\n';
            });
        } else {
            patch = {read(), read(), read(), read()};
        }
        total.energy += patch.energy;
        total.flux += patch.flux;
        total.e2 += patch.e2;
        total.f2 += patch.f2;
    }
    if (run.output) file.close();
    for (std::size_t s = 0; s < sites; ++s)
        if (pos[s] != replies[s].values.size()) throw std::runtime_error("Excess Gaussian owner data");
    double initial = 0;
    if (finest) {
        initial = GaussianPulse(0., 1.)(.5)[0];
    } else {
        double const dx = 1. / run.width;
        for (int j = 0; j < run.width; ++j)
            initial += dx * GaussianPulse::energy((j + .5) * dx);
    }
    if (!(std::abs(total.energy - initial) <= 1.e-10 * initial && std::abs(total.flux) <= 1.e-10 * initial))
        throw std::runtime_error("Gaussian pulse energy or flux budget failed");
    std::printf("steps=%d energy=%.15g flux=%.15g telegraph_l2_E=%.12g telegraph_l2_F=%.12g\n",
        steps, total.energy, total.flux, std::sqrt(total.e2), std::sqrt(total.f2));
}

}    // namespace problems::moment_pulse
