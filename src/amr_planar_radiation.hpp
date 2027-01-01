// Synchronous 1D FV1. One common face flux on either side of a cut
// (Teyssier 2002, section 2.3.2). Boundary data follow the native pressure
// tube (Wibking & Krumholz 2022, section 3.3.1) and Ensman (1994) shocks.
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
#include "amr_ensman.hpp"
#include "amr_partition.hpp"
#include "amr_pn_zero.hpp"
#include "amr_radiating_blast.hpp"
#include "amr_workers.hpp"
#include "benchmark_slab.hpp"
#include "literature_initial.hpp"
#include "opacities.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems::planar {

namespace d = amr::distributed;
using monopole::Layout;
using monopole::Reply;
using slab::Cell;
using slab::Face;
using slab::Gas;

enum class Model : std::uint8_t { tube, subcritical, supercritical, blast };

struct Job {
    int width, active;
    double end;
    bool output;
    Model model;
    std::uint8_t degree, finest, prev = 0, next = 0;
    std::vector<std::uint16_t> boxes;

    std::size_t bytes() const {
        return 2 * sizeof(int) + sizeof(double) + sizeof(bool) + 5 + boxes.size() * sizeof(std::uint16_t);
    }
    void serialize(auto& ar, unsigned) {
        ar & width & active & end & output & model & degree & finest & prev & next & boxes;
    }
};

struct Profile {
    bool tube, blast;
    ensman::Case problem;
    radial_ensman::Scale scale{false};
    radtest::Setup tubeData{radtest::Test::tube, {}};
    radtest::Tube balance{tubeData.c.aR, tubeData.gasConstant};
    // Preserve the two native roundings of gamma. Euler uses 5*(1/3)
    // while the Ensman source and timestep use the single division 5/3.
    double const gamma = tube ? radtest::gammaGas : ensman::kGamma;
    double const ratio = tubeData.ratio;
    double const distance = tube ? 1 : scale.distance;
    double const length = tube ? tubeData.length : ensman::length(problem) * distance;
    double const energy = tube ? tubeData.energy : scale.energy;
    double const density = tube ? tubeData.density : scale.density;
    double const time = tube ? tubeData.time : scale.time;
    int position = 0;
    double e = tubeData.c.aR * std::pow(balance.t0, 4);

    explicit Profile(Model model)
      : tube(model == Model::tube)
      , blast(model == Model::blast)
      , problem(blast ? ensman::Case::blast :
            model == Model::supercritical ? ensman::Case::supercritical : ensman::Case::subcritical) {}

    // Walk the native IVP in finest half-steps. Every centre and both
    // endpoints lie on this lattice, even for odd refinement ratios.
    Cell reservoir(int target, int n) {
        double const half = (length / n) / 2;
        while (position < target) {
            e = balance.advance(e, half);
            ++position;
        }
        return tubeData.fluid(balance.density(e), 0, balance.total - e / 3, e, -balance.slope / (3 * tubeData.opacity));
    }

    Cell material(int i, int n, int degree) const {
        auto const state = ensman::initial(problem, i, n);
        auto cell = scale.cell(state, shockOpacities(state.rho * density).chi);
        if (blast && degree >= 2) radial_blast::margin(cell);
        return cell;
    }

    Opacities opacity(double rho) const {
        if (!tube) return shockOpacities(rho);
        double const chi = tubeData.opacity * rho / density;
        return {chi, chi, 0};
    }

    double temperature(Gas const& g) const {
        return tube ? (g.getPressure() / energy) / (tubeData.gasConstant * (g[1] / density)) :
            g.getPressure() / ((ensman::kGamma - 1) * g[1] * scale.cv);
    }
};

struct Budget {
    double mass = 0, momentum = 0, energy = 0;

    void add(Profile const& p, double dx, Gas const& gas, double h, double e) {
        mass += dx * (gas[1] / p.density);
        if (!p.blast) momentum += dx * ((gas[0] + h) * p.tubeData.c.c / p.density);
        energy += dx * ((gas[2] + e) / p.energy);
    }
    void cell(Profile const& p, int i, double h, Cell const& a) {
        double const dr = h / p.distance;
        add(p, p.blast ? radial_blast::volume(i, dr) : dr, a.gas, p.ratio * a.u.h, p.ratio * a.u.e);
    }
    void boundary(Profile const& p, double dt, Face const& f) {
        double const ds = dt / p.distance;
        add(p, p.blast ? ds * radial_blast::surface(ensman::length(p.problem)) : ds, f.gas, f.rad.h, f.rad.e);
    }
    // Radial momentum is not a conserved scalar. The origin contributes
    // no boundary integral and the only remote totals are mass and energy.
    void pack(std::vector<double>& dest, bool radial) const {
        dest.push_back(mass);
        if (!radial) dest.push_back(momentum);
        dest.push_back(energy);
    }
    void read(double const*& src, bool radial) {
        mass += *src++;
        if (!radial) momentum += *src++;
        energy += *src++;
    }
    void merge(Budget const& b) {
        mass += b.mass;
        momentum += b.momentum;
        energy += b.energy;
    }
};

static_assert(Gas::kFields == 4);

inline Cell unpack(double const* v, int n) {
    Cell a{};
    for (int k = 0; k < Gas::kFields; ++k) a.gas[k] = v[k];
    a.u = {v[4], v[5], n >= 2 ? v[6] : 0., n == 3 ? v[7] : 0.};
    return a;
}

struct Summary {
    Budget after;
    double peak = 0, velocity = 0, drift = 0;

    void sample(Profile const& p, int i, double h, Cell const& a) {
        after.cell(p, i, h, a);
        peak = std::max(peak, p.temperature(a.gas));
        if (p.tube) {
            double const pressure = a.gas.getPressure() / p.energy + a.u.p / p.energy;
            drift = std::max(drift, std::abs(pressure / p.balance.total - 1));
            velocity = std::max(velocity, std::abs(a.gas[0] * p.tubeData.c.c / a.gas[1]));
        }
    }
};

template <int N>
struct Line {
    static constexpr int fields = N + 5;
    Profile p;
    explicit Line(Job const& job) : p(job.model) {}
    Cell lower{}, upper{};
    Budget incoming, outgoing;
    std::size_t const rank = d::rank(), sites = d::sites();
    std::vector<double> data;
    std::size_t packets = 0;
    bool activeCut = false;
    double speed = 1 / p.ratio;

    double dx(Job const& job, int level) const {
        return p.length / (job.width * amr::refinementPower(level));
    }

    void store(double* v, Cell const& a) {
        auto const& g = a.gas;
        auto const& u = a.u;
        double const pressure = g.getPressure();
        if (
#ifndef NDEBUG
            !std::isfinite(g[1]) || !std::isfinite(pressure) || !std::isfinite(g[0]) ||
            !std::isfinite(g[2]) || !std::isfinite(g[3]) || !std::isfinite(u.e) ||
#endif
            !(g[1] > 0 && pressure > 0 && u.e > 0 && std::abs(u.h) <= u.e))
            throw std::runtime_error("Invalid planar radiation slab state");
        if constexpr (N == 2)
            if (!(std::abs(u.h) * (std::abs(u.h) / u.e) <= u.p && u.p <= u.e))
                throw std::runtime_error("Invalid planar M2 moments");
        if constexpr (N == 3)
            if (!radiation::m3Realizable(u.cubic(), true))
                throw std::runtime_error("Invalid planar M3 moments");
        double const velocity = p.tube ? std::abs(g[0] / g[1]) : std::abs(g[0]) / g[1];
        speed = std::max(speed, velocity + std::sqrt(p.gamma * pressure / g[1]));
        for (int k = 0; k < Gas::kFields; ++k) v[k] = g[k];
        v[4] = u.e;
        v[5] = u.h;
        if constexpr (N > 1) v[6] = u.p;
        if constexpr (N == 3) v[7] = u.q;
    }

    static void seed(Cell& a) {
        if constexpr (N == 3) a.u.q = radiation::closeM2Slab(a.u.tensor()).q[0];
    }

    void initialize(Job const& job, Layout const& owned, Reply& out) {
        int const stride = fields + int(p.tube);
        int const finest = job.width * amr::refinementPower(job.finest);
        int const totals = int(owned.size()) * (p.blast ? 2 : 3);
        data.reserve(std::max(out.cells * stride, out.cells * fields + totals + (p.blast ? 4 : 8)));
        data.resize(out.cells * stride);
        auto* v = data.data();
        if (!rank && p.tube) {
            lower = p.reservoir(0, finest);
            seed(lower);
        }
        out.values.reserve(totals);
        for (auto const& [level, box] : owned) {
            Budget before;
            int const n = job.width * amr::refinementPower(level);
            forEach(box, [&](auto const& i) {
                auto a = p.tube ? p.reservoir((2 * i[0] + 1) * (finest / n), finest) : p.material(i[0], n, N);
                seed(a);
                store(v, a);
                before.cell(p, i[0], p.length / n, a);
                if (p.tube) v[fields] = a.chi;
                v += stride;
            });
            before.pack(out.values, p.blast);
        }
        if (!p.blast && rank + 1 == std::size_t(job.active)) {
            upper = p.tube ? p.reservoir(2 * finest, finest) : p.material(finest, finest, N);
            seed(upper);
        }
    }

    void step(Job const& job, Layout const& owned, double dt, bool first) {
        speed = 1 / p.ratio;
        auto const active = std::size_t(job.active);
        int const stride = fields + int(first);
        auto const cell = [&](double const* v) {
            Cell a = unpack(v, N);
            a.chi = first ? v[fields] : p.opacity(a.gas[1]).chi;
            return a;
        };
        Cell prev = lower, next = upper;
        if (active > 1) {
            std::vector<std::vector<double>> send(sites);
            if (!data.empty()) {
                if (rank) send[rank - 1].assign(data.begin(), data.begin() + stride);
                if (rank + 1 < active) send[rank + 1].assign(data.end() - stride, data.end());
            }
            auto const received = d::exchange(std::move(send));
            if (data.empty()) return;
            auto const trace = [&](std::size_t peer) {
                auto const& values = received.at(peer);
                if (values.size() != std::size_t(stride))
                    throw std::runtime_error("Incomplete planar radiation halo");
                ++packets;
                return cell(values.data());
            };
            if (rank) prev = trace(rank - 1);
            if (rank + 1 < active) next = trace(rank + 1);
        }
        if (data.empty()) return;
        slab::GrayStage const stage(p.tube ? p.tubeData.mu : p.scale.mu, p.gamma, dt, p.ratio);
        auto a = cell(data.data());
        double r = slab::close<N>(a);
        bool const wall = !rank && !p.tube && !p.blast;
        if (wall) {
            prev = a;
            prev.gas[0] *= -1;
            prev.u.mirror();
        }
        // Both owners use the same centre spacing and the stricter
        // radiation Courant number for the slab realizability limiter.
        auto const flux = [&](Cell const& l, Cell const& u, double rl, double ru, double hl, double hu) {
            double const courant = p.tube ? .5 : (dt / std::min(hl, hu)) / p.ratio;
            return slab::face<N>(l, u, rl, ru, .5 * (hl + hu), true, !p.blast, courant);
        };
        double const h0 = dx(job, owned.front().level);
        Face left{};
        if (rank || !p.blast) {
            left = flux(prev, a, wall ? r : slab::close<N>(prev), r, rank ? dx(job, job.prev) : h0, h0);
            if (!rank) incoming.boundary(p, dt, left);
        }
        activeCut |= rank && job.prev != owned.front().level && prev.u.e != a.u.e &&
            (left.rad.e != 0 || left.gas[1] != 0);
        std::size_t i = 0;
        for (std::size_t k = 0; k < owned.size(); ++k) {
            auto const& [level, box] = owned[k];
            double const h = dx(job, level), step = dt / h, w = step / p.ratio;
            for (int j = box.lowerBound(0); j < box.upperBound(0); ++j, ++i) {
                bool const last = (i + 1) * stride == data.size();
                Cell b = last ? next : cell(data.data() + (i + 1) * stride);
                if (p.blast && last && rank + 1 == active) {
                    b = a;
                    if (b.u.h < 0) b.u.mirror();
                }
                double const rr = slab::close<N>(b);
                double const hb = j + 1 < box.upperBound(0) || (last && rank + 1 == active) ?
                    h : dx(job, last ? job.next : owned[k + 1].level);
                auto const right = flux(a, b, r, rr, h, hb);
                if (p.blast) {
                    radial_blast::advance<N>(a, left, right, r, j, step, p.ratio);
                } else {
                    auto& u = a.u;
                    u.e += w * (left.rad.e - right.rad.e);
                    u.h += w * (left.rad.h - right.rad.h);
                    if constexpr (N > 1) u.p += w * (left.rad.p - right.rad.p);
                    if constexpr (N == 3) u.q += w * (left.rad.q - right.rad.q);
                    for (int f = 0; f < Gas::kFields; ++f)
                        a.gas[f] += step * (left.gas[f] - right.gas[f]);
                }
                slab::exchange<N>(a, p.opacity(a.gas[1]), stage);
                store(data.data() + i * fields, a);
                left = right;
                a = b;
                r = rr;
            }
        }
        if (rank + 1 == active) outgoing.boundary(p, -dt, left);
        if (first) data.resize(i * fields);
    }
};

template <int N>
Reply evolve(Job job) {
    Line<N> line(job);
    Reply out;
    Layout owned;
    bool ok = true;
    auto const vote = [&] {
        if (line.sites > 1) {
            auto const result = d::maximum({line.speed, double(!ok), 0, 0});
            line.speed = result[0];
            ok = !result[1];
        }
        if (!ok) throw std::runtime_error("Invalid planar radiation slab owner state");
    };
    try {
        if (!job.boxes.empty()) owned = d::unpackLayout<1>(std::move(job.boxes), job.finest);
        for (auto const& leaf : owned) out.cells += leaf.box.volume();
        ok = (line.rank < std::size_t(job.active)) == (out.cells > 0);
        if (ok && out.cells) line.initialize(job, owned, out);
    } catch (...) {
        ok = false;
    }
    vote();
    double const end = job.end * line.p.time;
    double const limit = (line.p.blast ? .25 : line.p.tube ? .48 : .75) * line.dx(job, job.finest);
    for (double t = 0; t < end; ++out.steps) {
        double const dt = std::min(end - t, limit / line.speed);
        if (!(t + dt > t) || out.steps == std::numeric_limits<int>::max())
            throw std::runtime_error("Planar radiation slab timestep stalled");
        try {
            line.step(job, owned, dt, line.p.tube && !out.steps);
        } catch (...) {
            ok = false;
        }
        vote();
        t += dt;
    }
    if (!out.cells) return out;
    auto const peers = std::size_t(line.rank != 0) + (line.rank + 1 < std::size_t(job.active));
    if (line.packets != peers * out.steps) throw std::runtime_error("Incomplete planar radiation exchange");
    // Only a profile request returns evolved cell arrays. Initial sums
    // are always reduced in physical patch order, independent of ownership.
    double const density = line.data[1] / line.p.density;
    if (!job.output) {
        auto const* v = line.data.data();
        auto* w = line.data.data();
        for (auto const& [level, box] : owned) {
            Summary patch;
            double const h = line.dx(job, level);
            forEach(box, [&](auto const& i) {
                Cell a = unpack(v, N);
                if constexpr (N == 1) slab::close<1>(a);
                patch.sample(line.p, i[0], h, a);
                v += line.fields;
            });
            *w++ = patch.after.mass;
            if (!line.p.blast) *w++ = patch.after.momentum;
            *w++ = patch.after.energy;
            *w++ = patch.peak;
            if (!line.p.blast) {
                *w++ = patch.velocity;
                *w++ = patch.drift;
            }
        }
        line.data.resize(w - line.data.data());
    }
    line.data.insert(line.data.end(), out.values.begin(), out.values.end());
    out.values = std::move(line.data);
    if (!line.rank) {
        if (!line.p.blast) line.incoming.pack(out.values, false);
        out.values.push_back(density);
    }
    if (line.rank + 1 == std::size_t(job.active)) line.outgoing.pack(out.values, line.p.blast);
    if (line.rank && job.prev != owned.front().level) out.values.push_back(line.activeCut);
    return out;
}

inline Reply solve(Job job) {
    switch (job.degree) {
    case 1: return planar::evolve<1>(std::move(job));
    case 2: return planar::evolve<2>(std::move(job));
    case 3: return planar::evolve<3>(std::move(job));
    default: throw std::invalid_argument("Invalid planar radiation slab degree");
    }
}

}    // namespace problems::planar

HPX_PLAIN_ACTION(problems::planar::solve, amrPlanarRadiation_action);

namespace problems::planar {

inline Layout layout(int width, bool blast) {
    auto const& a = getOptions().amr;
    if (width < 4 || a.blockSize < 2 || !amr::fitsHierarchy<1>(width, a.levels) || a.levels > 14)
        throw std::invalid_argument("Invalid planar radiation slab mesh");
    std::vector<std::vector<amr::PointD<1>>> tags(a.levels);
    // Tag the normalized Gaussian heat density for the blast. The
    // planar tests use normalized distance from the cold end.
    for (int l = 0; l < a.levels; ++l) {
        int const n = width * amr::refinementPower(l);
        for (int j = 0; j < n; ++j) {
            double const x = (j + .5) / n;
            double const r = 10 * x;
            if ((blast ? std::exp(-r * r) : 1 - x) < a.threshold) break;
            tags[l].push_back({j});
        }
    }
    auto const mode = a.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
    amr::Topology<1> const physical{{true}};
    auto leaves = amr::makeLayout<1>(width, std::move(tags), mode, a.blockSize, physical);
    amr::validateLayout(leaves, width, a.levels, physical);
    std::ranges::sort(leaves, {}, [&](auto const& leaf) {
        return leaf.box.lowerBound(0) * amr::refinementPower(a.levels - leaf.level);
    });
    return leaves;
}

inline void writeCell(std::ostream& file, Profile const& p, Cell const& a, int degree, int i, int n,
    int level, double h) {
    auto const& u = a.u;
    auto const& g = a.gas;
    if (p.tube) {
        file << (i + .5) * h << ',' << u.e / p.energy << ',' << u.h / p.energy << ',' << u.p / p.energy;
        if (degree == 3) file << ',' << u.q / p.energy;
        file << ',' << g[1] / p.density << ',' << g[0] * p.tubeData.c.c / g[1] << ',' << g.getPressure() / p.energy
             << ',' << p.temperature(g) << ',' << std::pow(u.e / (p.energy * p.tubeData.c.aR), .25);
    } else {
        auto ref = p.material(i, n, degree);
        auto const& s = p.scale;
        double const x = (i + .5 - (p.blast ? 0 : .5 * n)) * h / s.distance;
        file << x << ',' << u.e / s.energy << ','
             << u.h * s.speed / s.energy << ',' << u.p / s.energy << ',' << g[1] / s.density << ','
             << s.speed * g[0] / g[1] << ',' << g[2] / s.energy << ',' << p.temperature(g) << ','
             << std::sqrt(std::sqrt(u.e / s.aR)) << ',';
        if (p.blast) file << radial_blast::surface(x) * (u.h * s.speed / s.energy) << ',';
        file << ref.u.e / s.energy << ','
             << ref.u.h * s.speed / s.energy << ',' << p.temperature(ref.gas);
        if (degree == 3) {
            Line<3>::seed(ref);
            file << ',' << u.q / s.energy << ',' << ref.u.q / s.energy;
        }
    }
    file << ',' << level << ',' << h / p.distance << '\n';
}

inline void adaptive(Run const& run, Model model) {
    int const degree = run.name.ends_with("_m3") ? 3 : run.name.ends_with("_m2") ? 2 : 1;
    Profile const p(model);
    auto const& a = getOptions().amr;
    auto const sites = d::sites();
    if (run.order != 1 || a.subcycle || a.regridInterval || a.regridByFineStep || a.batchCycles ||
        a.partition != AmrPartition::level || getOptions().hydro.weno() || (sites > 1 && !a.distributed))
        throw std::invalid_argument("Planar radiation slab requires fixed synchronized FV1 leaves");
    if (!run.restart.empty() || (run.checkpointInterval && run.checkpointInterval != Options::Checkpoint{}.interval))
        throw std::invalid_argument(std::string(run.name) + " AMR does not support --checkpoint.interval");
    if (!(run.finalTime > 0 && std::isfinite(run.finalTime * p.time)))
        throw std::invalid_argument("Invalid planar radiation slab duration");
    auto const leaves = layout(run.width, p.blast);
    auto const n = leaves.size(), active = std::min(sites, n);
    auto const owner = d::partition<1>(leaves, a.levels, active, false);
    int finest = 0;
    for (auto const& leaf : leaves) finest = std::max(finest, leaf.level);
    std::vector<Job> jobs(sites, Job{run.width, int(active), run.finalTime, run.output, model,
        std::uint8_t(degree), std::uint8_t(finest), 0, 0, {}});
    std::size_t mixed = 0, remoteMixed = 0, bytes = 0;
    std::vector<int> counts(sites);
    std::vector<std::size_t> sizes(sites), blocks(sites);
    for (std::size_t i = 0; i < n; ++i) {
        auto const& [level, box] = leaves[i];
        auto const s = owner[i];
        if (i && level != leaves[i - 1].level) ++mixed;
        if (i && s != owner[i - 1]) {
            jobs[owner[i - 1]].next = level;
            jobs[s].prev = leaves[i - 1].level;
            remoteMixed += jobs[s].prev != level;
        }
        auto& boxes = jobs[s].boxes;
        boxes.push_back(level);
        boxes.push_back(box.lowerBound(0));
        boxes.push_back(box.upperBound(0));
        counts[s] += box.volume();
        ++blocks[s];
        sizes[s] += run.output ? (degree + 5) * box.volume() : (p.blast ? 3 : 6);
    }
    for (std::size_t s = 1; s < sites; ++s) bytes += jobs[s].bytes();
    auto const replies = monopole::launch<amrPlanarRadiation_action>(std::move(jobs), solve);
    int const steps = replies.front().steps;
    std::size_t cells = 0, activeMixed = 0, at = 0;
    Budget before, net;
    Summary total;
    double rhoLeft = 0;
    std::ofstream file;
    if (run.output) {
        file.exceptions(std::ios::badbit | std::ios::failbit);
        file.open(std::string(run.name) + ".csv");
        if (p.tube) {
            file << "x,E,F_over_c,P" << (degree == 3 ? ",Q" : "") << ",rho,v,p,Tgas,Trad";
        } else {
            file << (p.blast ? "r" : "x") << ",E,F,P,rho,v,gas_energy,Tgas,Trad,"
                 << (p.blast ? "luminosity," : "") << "E_initial,F_initial,Tgas_initial"
                 << (degree == 3 ? ",Q,Q_initial" : "");
        }
        file << (p.blast ? ",level,dr\n" : ",level,dx\n") << std::setprecision(17);
    }
    for (std::size_t s = 0; s < sites; ++s) {
        auto const& r = replies[s];
        bool const cut = s && s < active && leaves[at - 1].level != leaves[at].level;
        auto const expected = sizes[s] + (p.blast ? 2 : 3) * (blocks[s] + (s + 1 == active)) +
            (s == 0 ? (p.blast ? 1 : 4) : 0) + cut;
        if (steps < 1 || r.steps != steps || r.cells != counts[s] || r.values.size() != expected)
            throw std::runtime_error("Incomplete planar radiation owner work");
        if (s) bytes += r.bytes();
        cells += r.cells;
        if (!r.cells) continue;
        auto const* v = r.values.data();
        auto const* b = v + sizes[s];
        for (std::size_t k = 0; k < blocks[s]; ++k, ++at) {
            auto const& [level, box] = leaves[at];
            int const width = run.width * amr::refinementPower(level);
            double const h = p.length / width;
            before.read(b, p.blast);
            Summary patch;
            if (run.output) {
                forEach(box, [&](auto const& i) {
                    Cell a = unpack(v, degree);
                    if (degree == 1) slab::close<1>(a);
                    patch.sample(p, i[0], h, a);
                    writeCell(file, p, a, degree, i[0], width, level, h);
                    v += degree + 5;
                });
            } else if (p.blast) {
                patch = {{v[0], 0, v[1]}, v[2]};
                v += 3;
            } else {
                patch = {{v[0], v[1], v[2]}, v[3], v[4], v[5]};
                v += 6;
            }
            total.after.merge(patch.after);
            total.peak = std::max(total.peak, patch.peak);
            total.velocity = std::max(total.velocity, patch.velocity);
            total.drift = std::max(total.drift, patch.drift);
        }
        if (!s) {
            if (!p.blast) net.read(b, false);
            rhoLeft = *b++;
        }
        if (s + 1 == active) net.read(b, p.blast);
        if (cut) activeMixed += *b != 0;
    }
    if (run.output) file.close();
    auto const& after = total.after;
    double const residual = std::abs(after.energy - before.energy - net.energy) /
        std::max(before.energy, after.energy);
    if (!(residual < 1e-8 && std::abs(after.mass - before.mass - net.mass) < 1e-10 * before.mass &&
          (p.blast || std::abs(after.momentum - before.momentum - net.momentum) <
              1e-8 * std::max(std::abs(before.momentum), before.energy / p.tubeData.c.c))))
        throw std::runtime_error("Planar radiation slab conservation failed");
    if (a.distributed) {
        std::size_t const packets = 2 * (active - 1) * steps;
        std::size_t const traces = std::size_t(steps) * (degree + 5) + p.tube;
        std::size_t const halo = 2 * (active - 1) * traces * sizeof(double);
        std::printf("localities=%zu halo_bytes=%zu halo_buffers=%zu transfer_bytes=%zu "
                    "transfer_buffers=%zu remote_cells=%zu mixed_faces=%zu remote_mixed_faces=%zu "
                    "remote_active_mixed_faces=%zu validation_reductions=%zu\n", sites, halo, packets, bytes,
            2 * (sites - 1), cells - replies.front().cells, mixed, remoteMixed, activeMixed,
            sites > 1 ? std::size_t(steps) + 1 : 0);
    }
    std::printf("amr dimensions=1 layout=%s patches=%zu cells=%zu finest_level=%d "
                "layout_changes=0 stepping=synchronized fine_steps=%d cell_updates=%zu\n",
        a.layout.c_str(), n, cells, finest, steps, cells * steps);
    std::printf("angular_degree=%d\n", degree);
    if (p.blast) {
        std::printf("steps=%d energy_residual=%.17g max_Tgas=%.17g c_over_chat=%.17g "
                    "initial_mass=%.17g mass=%.17g initial_energy=%.17g energy=%.17g "
                    "boundary_mass=%.17g boundary_energy=%.17g rho_left=%.17g\n", steps,
            residual, total.peak, p.ratio, before.mass, after.mass, before.energy, after.energy,
            net.mass, net.energy, rhoLeft);
        return;
    }
    std::printf("steps=%d energy_residual=%.17g max_Tgas=%.17g c_over_chat=%.17g "
                "initial_mass=%.17g mass=%.17g initial_momentum=%.17g momentum=%.17g "
                "initial_energy=%.17g energy=%.17g boundary_mass=%.17g boundary_momentum=%.17g "
                "boundary_energy=%.17g ", steps, residual, total.peak, p.ratio, before.mass, after.mass,
        before.momentum, after.momentum, before.energy, after.energy, net.mass, net.momentum, net.energy);
    if (p.tube)
        std::printf("max_pressure_drift=%.17g max_delta_v=%.17g\n", total.drift, total.velocity);
    else
        std::printf("rho_left=%.17g\n", rhoLeft);
}

}    // namespace problems::planar
