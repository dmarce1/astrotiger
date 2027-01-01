// Krumholz et al. (2007) section 5.5 and He et al. (2024) sections 5.4–5.5.
// Radiative acoustic waves follow Jiang et al. (2014), section 5.6.
// Fixed periodic FV1 leaves. Reuse the uniform mixed-frame gas/radiation
// solvers and match the flux at every common face (Teyssier 2002, 2.3.2).
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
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
#include "literature_initial.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems::advected_pulse {

namespace d = amr::distributed;
using monopole::Layout;
using monopole::Reply;
using radtest::Setup;
using radtest::Test;
using radtest::Wave;
using slab::Cell;
using slab::Gas;

struct Job {
    int width, active;
    double end;
    bool output;
    // Share the action without adding a field to each pulse task.
    static constexpr std::uint8_t waveFlag = 0x80;
    std::uint8_t model, finest, prev = 0, next = 0;
    std::vector<std::uint16_t> boxes;

    bool wave() const {
        return model & waveFlag;
    }
    int degree() const {
        return model & ~waveFlag;
    }
    std::size_t bytes() const {
        return 2 * sizeof(int) + sizeof(double) + sizeof(bool) + 4 + boxes.size() * sizeof(std::uint16_t);
    }
    void serialize(auto& ar, unsigned) {
        ar & width & active & end & output & model & finest & prev & next & boxes;
    }
};

// Use the original centre samples and pressure balance on each level.
inline Cell initial(Setup const& p, double x) {
    if (p.test == Test::wave) {
        // Match radtest::initialize, including the independent pressure
        // and third moment of the acoustic eigenvector.
        auto const& w = p.wave;
        double const e = p.c.aR * 1e28;
        double const scale = e / w.energy;
        auto const perturb = std::polar(Wave::amplitude, Wave::k * x);
        auto const delta = [&](Wave::C value) { return (value * perturb).real(); };
        auto a = p.fluid(scale / sqr(p.c.c) * (1 + perturb.real()), p.c.c * delta(w.z),
            scale * (Wave::pressure + delta(w.p)), e + scale * delta(w.u[0]), scale * delta(w.u[1]));
        a.u.p = p.energy * (e / 3 + scale * delta(w.u[2]));
        a.u.q = p.energy * scale * delta(w.u[3]);
        return a;
    }
    double const t = 1e7 * (1 + std::exp(-.5 * sqr(x / 24)));
    double const e = p.c.aR * std::pow(t, 4);
    double const pressure = 1.2e7 * p.gasConstant + (p.c.aR * 1e28 - e) / 3;
    double const rho = pressure / (p.gasConstant * t);
    return p.fluid(rho, p.boost, pressure, e, 4. / 3 * e * p.boost / p.c.c);
}

struct Budget {
    double mass = 0, momentum = 0, energy = 0;

    void add(Setup const& p, double dx, Cell const& a) {
        mass += dx * (a.gas[1] / p.density);
        momentum += dx * ((a.gas[0] + p.ratio * a.u.h) * p.c.c / p.density);
        energy += dx * ((a.gas[2] + p.ratio * a.u.e) / p.energy);
    }
    void merge(Budget const& b) {
        mass += b.mass;
        momentum += b.momentum;
        energy += b.energy;
    }
};

struct Sums {
    Budget before, after;
    double peak = 0, change = 0;
    Wave::C signal{};

    void sample(Setup const& p, double dx, double x, Cell const& a, double t, double v) {
        before.add(p, dx, initial(p, x));
        after.add(p, dx, a);
        if (p.test == Test::wave) {
            double const rho0 = p.c.aR * 1e28 / (p.wave.energy * sqr(p.c.c));
            double const contrast = a.gas[1] / p.density / rho0 - 1;
            signal += dx * contrast * std::polar(1., -Wave::k * x);
            return;
        }
        peak = std::max(peak, t);
        change = std::max(change, std::abs(v - p.boost));
    }
    void merge(Sums const& b) {
        signal += b.signal;
        before.merge(b.before);
        after.merge(b.after);
        peak = std::max(peak, b.peak);
        change = std::max(change, b.change);
    }
};

static_assert(Gas::kFields == 4);

inline Cell unpack(double const* v, int n) {
    Cell a{};
    for (int k = 0; k < Gas::kFields; ++k) a.gas[k] = v[k];
    a.u = {v[4], v[5], n >= 2 ? v[6] : 0., n == 3 ? v[7] : 0.};
    return a;
}

inline void observe(Sums& patch, Setup const& p, double dx, double x, Cell const& a) {
    double const t = (a.gas.getPressure() / p.energy) / (p.gasConstant * (a.gas[1] / p.density));
    patch.sample(p, dx, x, a, t, a.gas[0] * p.c.c / a.gas[1]);
}

template <int N>
struct Line {
    static constexpr int fields = N + 5;
    Setup p;
    explicit Line(Job const& job) : p(job.wave() ? Test::wave : Test::pulse, getOptions().run.mode) {}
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
            throw std::runtime_error("Invalid periodic radiation slab state");
        if constexpr (N == 2)
            if (!(std::abs(u.h) * (std::abs(u.h) / u.e) <= u.p && u.p <= u.e))
                throw std::runtime_error("Invalid periodic M2 moments");
        if constexpr (N == 3)
            if (!radiation::m3Realizable(u.cubic(), true))
                throw std::runtime_error("Invalid periodic M3 moments");
        speed = std::max(speed, std::abs(g[0] / g[1]) + std::sqrt(radtest::gammaGas * pressure / g[1]));
        for (int k = 0; k < Gas::kFields; ++k) v[k] = g[k];
        v[4] = u.e;
        v[5] = u.h;
        if constexpr (N > 1) v[6] = u.p;
        if constexpr (N == 3) v[7] = u.q;
    }

    double extinction(Cell const& a) const {
        return p.test == Test::wave ? p.wave.extinction : p.opacity * a.gas[1] / p.density;
    }

    void initialize(Job const& job, Layout const& owned, int count) {
        if (job.wave()) p.wave.solve(N);
        int const stride = fields + int(!job.wave());
        data.resize(count * stride);
        auto* v = data.data();
        for (auto const& [level, box] : owned) {
            double const h = dx(job, level);
            forEach(box, [&](auto const& i) {
                auto a = initial(p, p.origin + (i[0] + .5) * h);
                if constexpr (N == 3) {
                    if (!job.wave()) a.u.q = radiation::closeM2Slab(a.u.tensor()).q[0];
                }
                store(v, a);
                // The initial opacity uses the original CGS density. Subsequent
                // opacities are determined exactly by the evolved code density.
                // Wave extinction is constant and never crosses a cut.
                if (!job.wave()) v[fields] = a.chi;
                v += stride;
            });
        }
    }

    void step(Job const& job, Layout const& owned, double dt, bool first) {
        speed = 1 / p.ratio;
        auto const active = std::size_t(job.active);
        int const stride = fields + int(first);
        auto const cell = [&](double const* v) {
            Cell a = unpack(v, N);
            a.chi = first ? v[fields] : extinction(a);
            return a;
        };
        Cell prev{}, next{};
        if (active > 1) {
            auto const low = (rank + active - 1) % active, high = (rank + 1) % active;
            std::vector<std::vector<double>> send(sites);
            if (!data.empty()) {
                send[low].assign(data.begin(), data.begin() + stride);
                send[high].insert(send[high].end(), data.end() - stride, data.end());
                packets += low == high ? 1 : 2;
            }
            auto const received = d::exchange(std::move(send));
            if (data.empty()) return;
            auto const& l = received.at(low);
            auto const& r = received.at(high);
            if (l.size() != std::size_t(stride) * (low == high ? 2 : 1) || r.size() != l.size())
                throw std::runtime_error("Incomplete periodic radiation slab halo");
            prev = cell(l.data() + l.size() - stride);
            next = cell(r.data());
        } else {
            if (data.empty()) return;
            prev = cell(data.data() + data.size() - stride);
            next = cell(data.data());
        }
        slab::GrayStage const stage(p.mu, radtest::gammaGas, dt, p.ratio);
        auto a = cell(data.data());
        double r = slab::close<N>(a);
        auto const rl = slab::close<N>(prev);
        double const gap = .5 * (dx(job, job.prev) + dx(job, owned.front().level));
        auto left = slab::face<N>(prev, a, rl, r, gap, true, true);
        auto const wrap = left;
        activeCut |= active > 1 && job.prev != owned.front().level &&
            prev.u.e != a.u.e && (left.rad.e != 0 || left.gas[1] != 0);
        std::size_t i = 0;
        for (std::size_t k = 0; k < owned.size(); ++k) {
            auto const& [level, box] = owned[k];
            double const h = dx(job, level), step = dt / h, w = step / p.ratio;
            for (int j = box.lowerBound(0); j < box.upperBound(0); ++j, ++i) {
                bool const last = (i + 1) * stride == data.size();
                Cell b = last ? next : cell(data.data() + (i + 1) * stride);
                double const rr = last && active == 1 ? 0. : slab::close<N>(b);
                double const distance = j + 1 < box.upperBound(0) ? h :
                    .5 * (h + dx(job, last ? job.next : owned[k + 1].level));
                auto const right = last && active == 1 ? wrap :
                    slab::face<N>(a, b, r, rr, distance, true, true);
                auto& u = a.u;
                u.e += w * (left.rad.e - right.rad.e);
                u.h += w * (left.rad.h - right.rad.h);
                if constexpr (N > 1) u.p += w * (left.rad.p - right.rad.p);
                if constexpr (N == 3) u.q += w * (left.rad.q - right.rad.q);
                for (int f = 0; f < Gas::kFields; ++f)
                    a.gas[f] += step * (left.gas[f] - right.gas[f]);
                double const chi = extinction(a);
                slab::exchange<N>(a, {chi, chi, 0}, stage);
                // Compact the first step in place behind the read cursor.
                store(data.data() + i * fields, a);
                left = right;
                a = b;
                r = rr;
            }
        }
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
        if (!ok) throw std::runtime_error("Invalid periodic radiation slab owner state");
    };
    try {
        if (!job.boxes.empty()) owned = d::unpackLayout<1>(std::move(job.boxes), job.finest);
        for (auto const& leaf : owned) out.cells += leaf.box.volume();
        ok = (line.rank < std::size_t(job.active)) == (out.cells > 0);
        if (ok && out.cells) line.initialize(job, owned, out.cells);
    } catch (...) {
        ok = false;
    }
    vote();
    double const end = job.end * line.p.time;
    double const limit = .48 * line.dx(job, job.finest);
    for (double t = 0; t < end; ++out.steps) {
        double const dt = std::min(end - t, limit / line.speed);
        if (!(t + dt > t) || out.steps == std::numeric_limits<int>::max())
            throw std::runtime_error("Periodic radiation slab timestep stalled");
        try {
            line.step(job, owned, dt, !job.wave() && !out.steps);
        } catch (...) {
            ok = false;
        }
        vote();
        t += dt;
    }
    if (!out.cells) return out;
    auto const peers = std::size_t(std::min(2, job.active - 1));
    if (line.packets != peers * out.steps) throw std::runtime_error("Incomplete periodic radiation exchange");
    if (job.output) {
        out.values = std::move(line.data);
    } else {
        out.values.reserve(8 * owned.size() + 1);
        auto const* v = line.data.data();
        for (auto const& [level, box] : owned) {
            double const h = line.dx(job, level);
            Sums patch;
            forEach(box, [&](auto const& i) {
                observe(patch, line.p, h, line.p.origin + (i[0] + .5) * h, unpack(v, N));
                v += line.fields;
            });
            auto const& a = patch.before;
            auto const& b = patch.after;
            out.values.insert(out.values.end(), {a.mass, a.momentum, a.energy, b.mass, b.momentum,
                b.energy, job.wave() ? patch.signal.real() : patch.peak,
                job.wave() ? patch.signal.imag() : patch.change});
        }
    }
    if (job.active > 1 && job.prev != owned.front().level) out.values.push_back(line.activeCut);
    return out;
}

inline Reply solve(Job job) {
    switch (job.degree()) {
    case 1: return advected_pulse::evolve<1>(std::move(job));
    case 2: return advected_pulse::evolve<2>(std::move(job));
    case 3: return advected_pulse::evolve<3>(std::move(job));
    default: throw std::invalid_argument("Invalid periodic radiation slab degree");
    }
}

}    // namespace problems::advected_pulse

HPX_PLAIN_ACTION(problems::advected_pulse::solve, amrAdvectedPulse_action);

namespace problems::advected_pulse {

inline Layout layout(int width, Setup const& p) {
    auto const& a = getOptions().amr;
    if (width < 4 || a.blockSize < 2 || !amr::fitsHierarchy<1>(width, a.levels) || a.levels > 14)
        throw std::invalid_argument("Invalid periodic radiation slab mesh");
    std::vector<std::vector<amr::PointD<1>>> tags(a.levels);
    // Tag the absolute density perturbation of the wave or temperature
    // excess of the pulse, each relative to its own analytic amplitude.
    for (int l = 0; l < a.levels; ++l) {
        int const n = width * amr::refinementPower(l);
        double const h = p.length / n;
        for (int j = 0; j < n; ++j) {
            double const x = p.origin + (j + .5) * h;
            double const strength = p.test == Test::wave ? std::abs(std::cos(Wave::k * x)) :
                std::exp(-.5 * sqr(x / 24));
            if (strength >= a.threshold) tags[l].push_back({j});
        }
    }
    auto const mode = a.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
    auto leaves = amr::makeLayout<1>(width, std::move(tags), mode, a.blockSize);
    amr::validateLayout(leaves, width, a.levels);
    std::ranges::sort(leaves, {}, [&](auto const& leaf) {
        return leaf.box.lowerBound(0) * amr::refinementPower(a.levels - leaf.level);
    });
    return leaves;
}

// Fit both quadratures on the nonuniform mesh with leaf-width weights
// and known background density (Zechmeister & Kuerster 2009, arXiv:0901.2573).
// The +k and -k modes need not be orthogonal. Sum the second harmonic
// for a patch as a geometric series, independent of its owner.
inline Wave::C harmonic(int left, int right, double dx) {
    double const angle = Wave::k * dx;
    return std::polar(1., -(left + right) * angle) *
        (dx * std::sin((right - left) * angle) / std::sin(angle));
}

inline void reportWave(Wave const& w, double time, Wave::C signal, Wave::C mirror) {
    auto const raw = (2 / Wave::amplitude) * signal;
    auto const mode = (raw - mirror * std::conj(raw)) / (1 - std::norm(mirror));
    auto const expected = std::exp(Wave::C(0., -Wave::k * time) * w.z);
#ifndef NDEBUG
    if (!std::isfinite(std::abs(mode)) || !std::isfinite(std::abs(expected)))
        throw std::runtime_error("Nonfinite radiative acoustic mode");
#endif
    if (std::abs(mode) > 1e-9) {
        double const phase = std::arg(mode) + Wave::k * time * w.z.real();
        double const speed = w.z.real() - std::remainder(phase, Wave::k) / (Wave::k * time);
        std::printf("measured_speed=%.17g measured_damping=%.17g ", speed, -std::log(std::abs(mode)) / time);
    }
    std::printf("phase_speed=%.17g damping=%.17g mode_error=%.17g measured_amplitude=%.17g\n",
        w.z.real(), -Wave::k * w.z.imag(), std::abs(mode - expected), std::abs(mode));
}

inline void adaptive(Run const& run, int degree, Setup& p) {
    bool const wave = p.test == Test::wave;
    auto const& a = getOptions().amr;
    auto const sites = d::sites();
    if (run.order != 1 || a.subcycle || a.regridInterval || a.regridByFineStep || a.batchCycles ||
        a.partition != AmrPartition::level || getOptions().hydro.weno() || (sites > 1 && !a.distributed))
        throw std::invalid_argument("Periodic radiation slab requires fixed synchronized FV1 leaves");
    if (!run.restart.empty() || (run.checkpointInterval && run.checkpointInterval != Options::Checkpoint{}.interval))
        throw std::invalid_argument(std::string(run.name) + " AMR does not support --checkpoint.interval");
    if (!(run.finalTime > 0 && std::isfinite(run.finalTime * p.time)))
        throw std::invalid_argument("Invalid periodic radiation slab duration");
    if (wave) p.wave.solve(degree);
    auto const leaves = layout(run.width, p);
    auto const n = leaves.size(), active = std::min(sites, n);
    auto const owner = d::partition<1>(leaves, a.levels, active, false);
    int finest = 0;
    std::size_t start = 0;
    for (std::size_t i = 0; i < n; ++i) {
        finest = std::max(finest, leaves[i].level);
        // The equal-size blocks on a periodic octree can begin at a level
        // transition without changing any owner's load. Keep the physical
        // order for both the output and all reductions.
        if (a.layout == "octree" && !start && leaves[i].level != leaves.front().level) start = i;
    }
    std::vector<Job> jobs(sites, Job{run.width, int(active), run.finalTime, run.output,
        std::uint8_t(degree | (wave ? Job::waveFlag : 0)), std::uint8_t(finest), 0, 0, {}});
    std::vector<int> counts(sites);
    std::vector<std::size_t> offset(n), sizes(sites);
    std::size_t mixed = 0, remoteMixed = 0, bytes = 0;
    for (std::size_t k = 0; k < n; ++k) {
        auto const i = (start + k) % n;
        auto const& [level, box] = leaves[i];
        auto const s = owner[k];
        int const prev = leaves[(i + n - 1) % n].level;
        auto const other = owner[(k + n - 1) % n];
        mixed += level != prev;
        if (!k || s != other) {
            jobs[other].next = level;
            jobs[s].prev = prev;
            remoteMixed += s != other && level != prev;
        }
        auto& boxes = jobs[s].boxes;
        boxes.push_back(level);
        boxes.push_back(box.lowerBound(0));
        boxes.push_back(box.upperBound(0));
        counts[s] += box.volume();
        offset[i] = sizes[s];
        sizes[s] += run.output ? (degree + 5) * box.volume() : 8;
    }
    for (std::size_t s = 1; s < sites; ++s) bytes += jobs[s].bytes();
    auto const replies = monopole::launch<amrAdvectedPulse_action>(std::move(jobs), solve);
    int const steps = replies.front().steps;
    std::size_t cells = 0, activeMixed = 0;
    for (std::size_t s = 0; s < sites; ++s) {
        auto const& r = replies[s];
        if (steps < 1 || r.steps != steps || r.cells != counts[s] || r.values.size() < sizes[s])
            throw std::runtime_error("Incomplete periodic radiation slab owner work");
        if (s) bytes += r.bytes();
        cells += r.cells;
    }
    Sums total;
    Wave::C mirror{};
    std::ofstream file;
    if (run.output) {
        file.exceptions(std::ios::badbit | std::ios::failbit);
        file.open(std::string(run.name) + ".csv");
        file << "x,E,F_over_c,P" << (degree == 3 ? ",Q" : "")
             << ",rho,v,p,Tgas,Trad" << (wave ? "" : ",x_comoving") << ",level,dx\n" << std::setprecision(17);
    }
    for (std::size_t i = 0; i < n; ++i) {
        auto const& [level, box] = leaves[i];
        auto const k = (i + n - start) % n;
        auto const s = owner[k];
        auto const& data = replies[s].values;
        if (owner[(k + n - 1) % n] != s && leaves[(i + n - 1) % n].level != level)
            activeMixed += data.at(sizes[s]++) != 0;
        auto const* v = data.data() + offset[i];
        Sums patch;
        double const dx = p.length / (run.width * amr::refinementPower(level));
        if (wave && mixed) mirror += harmonic(box.lowerBound(0), box.upperBound(0), dx);
        if (run.output) {
            forEach(box, [&](auto const& at) {
                double const x = p.origin + (at[0] + .5) * dx;
                Cell a = unpack(v, degree);
                v += degree + 5;
                if (degree == 1) slab::close<1>(a);
                double const rho = a.gas[1] / p.density;
                double const velocity = a.gas[0] * p.c.c / a.gas[1];
                double const pressure = a.gas.getPressure() / p.energy;
                double const t = pressure / (p.gasConstant * rho);
                patch.sample(p, dx, x, a, t, velocity);
                file << x << ',' << a.u.e / p.energy << ',' << a.u.h / p.energy << ',' << a.u.p / p.energy;
                if (degree == 3) file << ',' << a.u.q / p.energy;
                file << ',' << rho << ',' << velocity << ',' << pressure << ',' << t << ','
                     << std::pow(a.u.e / (p.energy * p.c.aR), .25);
                if (!wave) file << ',' << std::remainder(x - p.boost * run.finalTime, p.length);
                file << ',' << level << ',' << dx << '\n';
            });
        } else {
            patch.before = {v[0], v[1], v[2]};
            patch.after = {v[3], v[4], v[5]};
            if (wave) {
                patch.signal = {v[6], v[7]};
            } else {
                patch.peak = v[6];
                patch.change = v[7];
            }
        }
        total.merge(patch);
    }
    if (run.output) file.close();
    for (std::size_t s = 0; s < sites; ++s)
        if (sizes[s] != replies[s].values.size()) throw std::runtime_error("Excess periodic radiation slab data");

    auto const& before = total.before;
    auto const& after = total.after;
    double const residual = std::abs(after.energy - before.energy) / before.energy;
    if (!(residual < 1e-8 && std::abs(after.mass - before.mass) < 1e-10 * before.mass &&
          std::abs(after.momentum - before.momentum) <
              1e-8 * std::max(std::abs(before.momentum), before.energy / p.c.c)))
        throw std::runtime_error("Periodic radiation slab conservation failed");
    if (a.distributed) {
        std::size_t const packets = std::min<std::size_t>(2, active - 1) * active * steps;
        std::size_t const traces = std::size_t(steps) * (degree + 5) + !wave;
        std::size_t const halo = active > 1 ? 2 * active * traces * sizeof(double) : 0;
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
    if (wave) {
        std::printf("steps=%d energy_residual=%.8g c_over_chat=%.17g initial_mass=%.17g mass=%.17g "
                    "initial_momentum=%.17g momentum=%.17g initial_energy=%.17g energy=%.17g ",
            steps, residual, p.ratio, before.mass, after.mass, before.momentum, after.momentum,
            before.energy, after.energy);
        reportWave(p.wave, run.finalTime, total.signal, mirror);
        return;
    }
    std::printf("steps=%d energy_residual=%.8g max_Tgas=%.17g max_delta_v=%.17g c_over_chat=%.10g "
                "initial_mass=%.17g mass=%.17g initial_momentum=%.17g momentum=%.17g "
                "initial_energy=%.17g energy=%.17g\n", steps, residual, total.peak, total.change,
        p.ratio, before.mass, after.mass, before.momentum, after.momentum, before.energy, after.energy);
}

}    // namespace problems::advected_pulse
