// Fixed FV1 Su-Olson slab. The action belongs to literature_radiation.cpp.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iomanip>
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
#include "benchmark_slab.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems::su_olson {

namespace d = amr::distributed;
using monopole::Layout;
using monopole::Reply;
constexpr double length = 30., cold = 1.e-10, cutoff = 10.;

struct Job {
    int width, finest, active, degree;
    double end;
    bool output;
    std::uint8_t prev = 0, next = 0;
    std::vector<std::uint16_t> boxes;

    std::size_t bytes() const {
        return 4 * sizeof(int) + sizeof(double) + sizeof(bool) + 2 + boxes.size() * sizeof(std::uint16_t);
    }
    void serialize(auto& ar, unsigned) {
        ar & width & finest & active & degree & end & output & prev & next & boxes;
    }
    double dx(int level) const {
        return length / (width * amr::refinementPower(level));
    }
};

// Su & Olson (1997), Annals of Nuclear Energy 24, 1035–1055.
// The symmetric half slab has a unit source on [0,1/2) until t=10.
// Evaluate the fractional overlap in integer sixtieths of a cell.
inline double fraction(int index, int width) {
    return std::clamp(width - 60 * index, 0, 60) / 60.;
}

struct Sums {
    double energy = 0, heat = 0, factor = 1;
    void add(double dx, double e, double p, double gas) {
        energy += dx * e;
        heat += dx * gas;
        factor = std::min(factor, p / e);
    }
};

// Store only the evolved moments followed by material energy. Expand a
// pair of cells at a time for the native closure and guarded planar flux.
template <int N>
struct Line {
    using State = std::array<double, N + 2>;
    std::size_t const rank = d::rank(), sites = d::sites();
    double const ratio = getOptions().radiation.clightRsla;
    std::vector<State> data;
    std::size_t packets = 0;

    static slab::Cell cell(State const& v) {
        slab::Cell a{};
        a.chi = 1.;
        a.u.e = v[0];
        a.u.h = v[1];
        if constexpr (N > 1) a.u.p = v[2];
        if constexpr (N == 3) a.u.q = v[3];
        return a;
    }

    static slab::Moment face(slab::Cell const& a, slab::Cell const& b,
        double r, double rr, double dx) {
        return slab::face<N>(a, b, r, rr, dx, false, true).rad;
    }

    bool step(Job const& job, Layout const& owned, double dt, double duration) {
        auto const active = std::size_t(job.active);
        State prev{}, next{};
        if (active > 1) {
            std::vector<std::vector<double>> send(sites);
            auto const pack = [&](std::size_t peer, State const& v) {
                send[peer].assign(v.begin(), v.end() - 1);
                ++packets;
            };
            if (!data.empty()) {
                if (rank) pack(rank - 1, data.front());
                if (rank + 1 < active) pack(rank + 1, data.back());
            }
            auto const received = d::exchange(std::move(send));
            if (data.empty()) return true;
            auto const unpack = [&](std::size_t peer, State& v) {
                auto const& packet = received.at(peer);
                if (packet.size() != N + 1) throw std::runtime_error("Incomplete Su-Olson halo");
                std::copy(packet.begin(), packet.end(), v.begin());
            };
            if (rank) unpack(rank - 1, prev);
            if (rank + 1 < active) unpack(rank + 1, next);
        }
        if (data.empty()) return true;
        auto a = cell(data.front());
        double r = slab::close<N>(a);
        double const first = job.dx(owned.front().level);
        slab::Moment left;
        if (rank) {
            auto b = cell(prev);
            double const rb = slab::close<N>(b);
            left = face(b, a, rb, r, .5 * (job.dx(job.prev) + first));
        } else {
            auto wall = a;
            wall.u.mirror();
            left = face(wall, a, r, r, first);
            if (left.e != 0) return false;
        }

        double const depth = dt / ratio;
        std::size_t i = 0;
        for (std::size_t p = 0; p < owned.size(); ++p) {
            auto const& [level, box] = owned[p];
            int const width = job.width * amr::refinementPower(level);
            double const dx = length / width, weight = (dt / dx) / ratio;
            for (int j = box.lowerBound(0); j < box.upperBound(0); ++j, ++i) {
                slab::Cell b{};
                slab::Moment right;
                double rr = 0;
                if (i + 1 == data.size() && rank + 1 == active) {
                    b = a;
                    b.u.mirror();
                    right = face(a, b, r, r, dx);
                    if (right.e != 0) return false;
                } else {
                    b = cell(i + 1 == data.size() ? next : data[i + 1]);
                    rr = slab::close<N>(b);
                    // The two owners use the same optical depth between cell centers.
                    double const h = j + 1 < box.upperBound(0) ? dx :
                        job.dx(p + 1 < owned.size() ? owned[p + 1].level : job.next);
                    right = face(a, b, r, rr, .5 * (dx + h));
                }

                auto& v = data[i];
                v[0] += weight * (left.e - right.e);
                v[1] += weight * (left.h - right.h);
                if constexpr (N > 1) v[2] += weight * (left.p - right.p);
                if constexpr (N == 3) v[3] += weight * (left.q - right.q);
                double const source = duration * (job.finest ? fraction(j, width) :
                    std::clamp(.5 / dx - j, 0., 1.));
                v[0] += source / ratio;
                if constexpr (N > 1) v[2] += source / (3 * ratio);
                double const budget = ratio * v[0] + v.back();
                auto m = slab::M1({v[1], v[0]});
                stationaryExchange(m, v.back(), {1, 1, 0, true}, depth, ratio);
                if constexpr (N > 1) v[2] = m[1] / 3 + (v[2] - v[0] / 3) / (1 + depth);
                if constexpr (N == 3) v[3] /= 1 + depth;
                v[0] = m[1];
                v[1] = m[0];
                if (!(v[0] > 0 && std::abs(v[1]) <= v[0] && v.back() > 0 &&
                        std::abs(ratio * v[0] + v.back() - budget) <= 1.e-13 * budget)) return false;
                if constexpr (N == 2) {
                    if (!(v[1] * v[1] <= v[0] * v[2] && v[2] <= v[0])) return false;
                }
                if constexpr (N == 3) {
                    if (!radiation::m3Realizable(cell(v).u.cubic(), true)) return false;
                }
                a = b;
                r = rr;
                left = right;
            }
        }
        return true;
    }
};

template <int N>
Reply evolve(Job job) {
    Line<N> line;
    Reply r;
    Layout owned;
    bool ok = true;
    auto const check = [&] {
        if (line.sites > 1) ok = !d::maximum({double(!ok), 0, 0, 0})[0];
        if (!ok) throw std::runtime_error("Invalid Su-Olson owner state");
    };
    try {
        if (!job.boxes.empty()) owned = d::unpackLayout<1>(std::move(job.boxes), job.finest);
        for (auto const& p : owned) r.cells += p.box.volume();
        typename Line<N>::State initial{cold};
        if constexpr (N > 1) initial[2] = cold / 3;
        initial.back() = cold;
        line.data.assign(r.cells, initial);
        ok = (line.rank < std::size_t(job.active)) == (r.cells > 0);
    } catch (...) {
        ok = false;
    }
    check();
    double const limit = .48 * job.dx(job.finest) / (1. / line.ratio);
    for (double time = 0; time < job.end; ++r.steps) {
        double const dt = std::min(job.end - time, limit);
        if (!(time + dt > time) || r.steps == std::numeric_limits<int>::max())
            throw std::runtime_error("Su-Olson clock stalled");
        try {
            ok = line.step(job, owned, dt, std::clamp(cutoff - time, 0., dt));
        } catch (...) {
            ok = false;
        }
        check();
        time += dt;
    }
    if (!r.cells) return r;
    std::size_t const peers = (line.rank != 0) + (line.rank + 1 < std::size_t(job.active));
    if (line.packets != peers * r.steps) throw std::runtime_error("Incomplete Su-Olson transfer");
    if (job.output) {
        r.values.reserve((N + 2) * line.data.size());
        for (auto const& v : line.data) r.values.insert(r.values.end(), v.begin(), v.end());
    } else {
        r.values.reserve(3 * owned.size());
        std::size_t i = 0;
        for (auto const& [level, box] : owned) {
            Sums sums;
            double const dx = job.dx(level);
            auto const end = i + box.volume();
            for (; i < end; ++i) {
                auto const& v = line.data[i];
                double const p = N == 1 ? slab::M1({v[1], v[0]}).flux(0)[0] : v[2];
                sums.add(dx, v[0], p, v.back());
            }
            r.values.insert(r.values.end(), {sums.energy, sums.heat, sums.factor});
        }
    }
    return r;
}

inline Reply solve(Job job) {
    switch (job.degree) {
    case 1: return evolve<1>(std::move(job));
    case 2: return evolve<2>(std::move(job));
    case 3: return evolve<3>(std::move(job));
    default: throw std::invalid_argument("Invalid Su-Olson degree");
    }
}

}    // namespace problems::su_olson

HPX_PLAIN_ACTION(problems::su_olson::solve, amrSuOlson_action);

namespace problems::su_olson {

inline Layout layout(int width) {
    auto const& a = getOptions().amr;
    if (width < 4 || a.blockSize < 2 || !amr::fitsHierarchy<1>(width, a.levels) || a.levels > 14)
        throw std::invalid_argument("Invalid Su-Olson mesh");
    std::vector<std::vector<amr::PointD<1>>> tags(a.levels);
    // A tile's first cell has its largest illuminated fraction.
    for (int l = 0; l < a.levels; ++l) {
        int const n = width * amr::refinementPower(l);
        for (int i = 0; i < n && fraction(i, n) >= a.threshold; i += a.blockSize)
            tags[l].push_back({i});
    }
    auto const mode = a.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
    amr::Topology<1> const ends{{true}};
    auto leaves = amr::makeLayout<1>(width, std::move(tags), mode, a.blockSize, ends);
    amr::validateLayout(leaves, width, a.levels, ends);
    std::ranges::sort(leaves, {}, [&](auto const& p) {
        return p.box.lowerBound(0) * amr::refinementPower(a.levels - p.level);
    });
    return leaves;
}

inline void adaptive(Run const& run, int degree) {
    auto const& a = getOptions().amr;
    auto const sites = d::sites();
    if (run.order != 1 || a.subcycle || a.regridInterval || a.regridByFineStep || a.batchCycles ||
        a.partition != AmrPartition::level || getOptions().hydro.weno() || (sites > 1 && !a.distributed))
        throw std::invalid_argument("Su-Olson requires fixed synchronized FV1 leaves");
    auto const leaves = layout(run.width);
    auto const active = std::min(sites, leaves.size());
    auto const owner = d::partition<1>(leaves, a.levels, active, false);
    int finest = 0;
    for (auto const& p : leaves) finest = std::max(finest, p.level);
    std::vector<Job> jobs(sites, {run.width, finest, int(active), degree, run.finalTime, run.output, 0, 0, {}});
    std::vector<int> counts(sites);
    std::size_t mixed = 0, remoteMixed = 0, bytes = 0;
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        auto const& [level, box] = leaves[p];
        auto const s = owner[p];
        if (p && level != leaves[p - 1].level) {
            ++mixed;
            remoteMixed += s != owner[p - 1];
        }
        if (p && s != owner[p - 1]) {
            if (s != owner[p - 1] + 1) throw std::runtime_error("Noncontiguous Su-Olson owners");
            jobs[s - 1].next = level;
            jobs[s].prev = leaves[p - 1].level;
        }
        auto& boxes = jobs[s].boxes;
        boxes.push_back(level);
        boxes.push_back(box.lowerBound(0));
        boxes.push_back(box.upperBound(0));
        counts[s] += box.volume();
    }
    for (std::size_t s = 1; s < sites; ++s) bytes += jobs[s].bytes();
    auto const replies = monopole::launch<amrSuOlson_action>(std::move(jobs), solve);
    int const steps = replies.front().steps;
    std::size_t cells = 0;
    for (std::size_t s = 0; s < sites; ++s) {
        auto const& r = replies[s];
        if (steps < 1 || r.steps != steps || r.cells != counts[s])
            throw std::runtime_error("Incomplete Su-Olson owner work");
        if (s) bytes += r.bytes();
        cells += r.cells;
    }
    double const ratio = getOptions().radiation.clightRsla;
    std::vector<std::size_t> pos(sites);
    auto const read = [&](std::size_t s) { return replies[s].values.at(pos[s]++); };
    Sums total;
    std::ofstream file;
    if (run.output) {
        file.exceptions(std::ios::badbit | std::ios::failbit);
        file.open(std::string(run.name) + ".csv");
        file << "x,E,F_over_c,P" << (degree == 3 ? ",Q" : "")
             << ",material_energy,level,dx\n" << std::setprecision(17);
    }
    // Use identical patch sums in physical order, regardless of owner
    // count and whether the full profile was requested.
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        auto const s = owner[p];
        Sums patch;
        if (run.output) {
            auto const& [level, box] = leaves[p];
            double const dx = length / (run.width * amr::refinementPower(level));
            forEach(box, [&](auto const& i) {
                double const e = read(s), h = read(s);
                double const pressure = degree == 1 ? slab::M1({h, e}).flux(0)[0] : read(s);
                file << (i[0] + .5) * dx << ',' << e << ',' << h << ',' << pressure;
                if (degree == 3) file << ',' << read(s);
                double const gas = read(s);
                patch.add(dx, e, pressure, gas);
                file << ',' << gas << ',' << level << ',' << dx << '\n';
            });
        } else {
            patch = {read(s), read(s), read(s)};
        }
        total.energy += patch.energy;
        total.heat += patch.heat;
        total.factor = std::min(total.factor, patch.factor);
    }
    if (run.output) file.close();
    for (std::size_t s = 0; s < sites; ++s)
        if (pos[s] != replies[s].values.size()) throw std::runtime_error("Excess Su-Olson data");
    double const deposited = .5 * std::min(run.finalTime, cutoff);
    double const initial = length * (1 + ratio) * cold;
    double const final = ratio * total.energy + total.heat;
    double const residual = std::abs(final - initial - deposited) / std::max(initial, final);
    if (!(residual < 1.e-8 && total.factor >= 0 && total.factor <= 1))
        throw std::runtime_error("Su-Olson energy budget or Eddington factor failed");
    if (a.distributed) {
        std::size_t const packets = 2 * (active - 1) * steps;
        std::printf("localities=%zu halo_bytes=%zu halo_buffers=%zu transfer_bytes=%zu "
                    "transfer_buffers=%zu remote_cells=%zu mixed_faces=%zu remote_mixed_faces=%zu "
                    "validation_reductions=%zu\n", sites, packets * (degree + 1) * sizeof(double),
            packets, bytes, 2 * (sites - 1), cells - replies.front().cells, mixed, remoteMixed,
            sites > 1 ? std::size_t(steps) + 1 : 0);
    }
    std::printf("amr dimensions=1 layout=%s patches=%zu cells=%zu finest_level=%d "
                "layout_changes=0 stepping=synchronized fine_steps=%d cell_updates=%zu\n",
        a.layout.c_str(), leaves.size(), cells, finest, steps, cells * steps);
    std::printf("angular_degree=%d\n", degree);
    std::printf("steps=%d energy_residual=%.9g c_over_chat=%.9g integral_E=%.17g "
                "integral_material=%.17g min_P_over_E=%.17g deposited=%.17g\n",
        steps, residual, ratio, total.energy, total.heat, total.factor, deposited);
}

}    // namespace problems::su_olson
