// Fixed radial FV1 Gaussian light bulb. Included only by ensman.cpp.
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
#include <numbers>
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
#include "ensman.hpp"
#include "opacities.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems::radial_equilibrium {

namespace d = amr::distributed;
using monopole::Layout;
using monopole::Reply;
constexpr auto problem = ensman::Case::equilibrium;
constexpr double length = ensman::length(problem), solid = 4 * std::numbers::pi;
constexpr double chi = kGaussianOpacities.chi;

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

// Divide the areas by dr^2 and volumes by dr^3 in the update, as in
// the native radial loop. Integrate diagnostics in physical shell units.
inline double volume(double j) {
    return j * (j + 1) + 1. / 3;
}

inline double measure(double j, double dr) {
    return solid * dr * dr * dr * volume(j);
}

struct Sums {
    double initial = 0, energy = 0, error = 0;

    void add(int j, double dr, double e, double exact) {
        double const dv = measure(j, dr);
        initial += dv * exact;
        energy += dv * e;
        error += dv * std::abs(e - exact);
    }
};

// The material is fixed and has no absorption. Keep just the evolved
// angular moments and the time-independent power density on each owner.
// The packed state itself is the output payload when a CSV is requested.
template <int N>
struct Line {
    static constexpr int fields = N + 1;
    std::size_t const rank = d::rank(), sites = d::sites();
    double const ratio = getOptions().radiation.clightRsla;
    std::vector<double> data, source;
    std::size_t packets = 0;
    bool activeCut = false;
    slab::Cell outer{};
    double outerR = 0, escaped = 0;

    static slab::Cell cell(double const* v) {
        slab::Cell a{};
        a.chi = chi;
        a.u.e = v[0];
        a.u.h = v[1];
        if constexpr (N > 1) a.u.p = v[2];
        if constexpr (N == 3) a.u.q = v[3];
        return a;
    }

    static slab::Cell seed(ensman::Initial const& ref) {
        slab::Cell a{};
        a.chi = chi;
        a.u.e = ref.energy;
        a.u.h = ref.flux;
        a.u.p = a.u.m1().flux(0)[0];
        if constexpr (N == 3) a.u.q = radiation::closeM2Slab(a.u.tensor()).q[0];
        return a;
    }

    void initialize(Job const& job, Layout const& owned, int count) {
        bool const last = rank + 1 == std::size_t(job.active);
        data.reserve(fields * count + last + (rank && job.prev != owned.front().level));
        source.reserve(count);
        for (auto const& [level, box] : owned) {
            int const n = job.width * amr::refinementPower(level);
            forEach(box, [&](auto const& i) {
                auto const ref = ensman::initial(problem, i[0], n);
                source.push_back(ref.source);
                data.push_back(ref.energy);
                data.push_back(ref.flux);
                if constexpr (N > 1) {
                    auto const a = seed(ref);
                    data.push_back(a.u.p);
                    if constexpr (N == 3) data.push_back(a.u.q);
                }
            });
        }
        if (last) {
            // The native equilibrium boundary is the next fixed shell,
            // sampled at the resolution of the last interior cell.
            int const n = job.width * amr::refinementPower(owned.back().level);
            outer = seed(ensman::initial(problem, n, n));
            outerR = slab::close<N>(outer);
        }
    }

    bool step(Job const& job, Layout const& owned, double dt) {
        auto const active = std::size_t(job.active);
        std::array<double, fields> prev{}, next{};
        if (active > 1) {
            std::vector<std::vector<double>> send(sites);
            if (!data.empty()) {
                if (rank) {
                    send[rank - 1].assign(data.begin(), data.begin() + fields);
                    ++packets;
                }
                if (rank + 1 < active) {
                    send[rank + 1].assign(data.end() - fields, data.end());
                    ++packets;
                }
            }
            auto const received = d::exchange(std::move(send));
            if (data.empty()) return true;
            auto const unpack = [&](std::size_t peer, auto& trace) {
                auto const& v = received.at(peer);
                if (v.size() != fields) throw std::runtime_error("Incomplete equilibrium halo");
                std::copy(v.begin(), v.end(), trace.begin());
            };
            if (rank) unpack(rank - 1, prev);
            if (rank + 1 < active) unpack(rank + 1, next);
        }
        if (data.empty()) return true;
        auto a = cell(data.data());
        double r = slab::close<N>(a);
        // Both owners close the same old pair in increasing radial order.
        // The origin has zero area. No trace crosses either physical end.
        slab::Moment left{};
        if (rank) {
            auto b = cell(prev.data());
            double const rb = slab::close<N>(b);
            double const h = .5 * (job.dx(job.prev) + job.dx(owned.front().level));
            left = slab::face<N>(b, a, rb, r, h, false, false).rad;
            activeCut |= job.prev != owned.front().level && b.u.e != a.u.e && left.e != 0;
        }
        double const depth = chi * dt / ratio;
        std::size_t i = 0;
        for (std::size_t p = 0; p < owned.size(); ++p) {
            auto const& [level, box] = owned[p];
            double const dr = job.dx(level), courant = dt / dr;
            for (int j = box.lowerBound(0); j < box.upperBound(0); ++j, ++i) {
                slab::Cell b{};
                double rr, h = dr;
                bool const end = i + 1 == source.size();
                bool const wall = end && rank + 1 == active;
                if (wall) {
                    b = outer;
                    rr = outerR;
                } else {
                    b = cell(end ? next.data() : data.data() + fields * (i + 1));
                    rr = slab::close<N>(b);
                    if (j + 1 == box.upperBound(0))
                        h = .5 * (dr + job.dx(end ? job.next : owned[p + 1].level));
                }
                auto const right = slab::face<N>(a, b, r, rr, h, false, false, courant / ratio).rad;
                if (wall) escaped += dt * (solid * length * length) * right.e;

                double const x = j, y = j + 1., l = x * x, hi = y * y;
                double const w = (courant / volume(j)) / ratio;
                auto* u = data.data() + fields * i;
                if constexpr (N == 3)
                    u[3] += w * (l * left.q - hi * right.q + 1.5 * (hi - l) * (a.u.p - r));
                u[0] += w * (l * left.e - hi * right.e);
                u[1] += w * (l * left.h - hi * right.h + (hi - l) * ((a.u.e - a.u.p) / 2));
                if constexpr (N > 1)
                    u[2] += w * (l * left.p - hi * right.p + (hi - l) * (a.u.h - a.u.q));

                // The zero-absorption branch of stationary(): isotropic
                // injection followed by damping of the anisotropic part.
                double const before = u[0];
                u[0] += source[i] * dt / ratio;
                u[1] /= 1 + depth;
                if constexpr (N > 1) u[2] = u[0] / 3 + (u[2] - before / 3) / (1 + depth);
                if constexpr (N == 3) u[3] /= 1 + depth;
                if (!(u[0] > 0 && std::isfinite(u[0]) && std::abs(u[1]) <= u[0])) return false;
                if constexpr (N == 2)
                    if (!(u[1] * u[1] <= u[0] * u[2] && u[2] <= u[0])) return false;
                if constexpr (N == 3)
                    if (!radiation::m3Realizable(cell(u).u.cubic(), true)) return false;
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
        if (!ok) throw std::runtime_error("Invalid equilibrium sphere owner state");
    };
    try {
        if (!job.boxes.empty()) owned = d::unpackLayout<1>(std::move(job.boxes), job.finest);
        for (auto const& p : owned) r.cells += p.box.volume();
        ok = (line.rank < std::size_t(job.active)) == (r.cells > 0);
        if (ok && r.cells) line.initialize(job, owned, r.cells);
    } catch (...) {
        ok = false;
    }
    check();
    double const limit = .25 * job.dx(job.finest) / (1. / line.ratio);
    for (double time = 0; time < job.end; ++r.steps) {
        double const dt = std::min(job.end - time, limit);
        if (!(time + dt > time) || r.steps == std::numeric_limits<int>::max())
            throw std::runtime_error("equilibrium sphere clock stalled");
        try {
            ok = line.step(job, owned, dt);
        } catch (...) {
            ok = false;
        }
        check();
        time += dt;
    }
    if (!r.cells) return r;
    std::size_t const peers = (line.rank != 0) + (line.rank + 1 < std::size_t(job.active));
    if (line.packets != peers * r.steps) throw std::runtime_error("Incomplete equilibrium sphere transfer");
    bool const outer = line.rank + 1 == std::size_t(job.active);
    bool const cut = line.rank && job.prev != owned.front().level;
    if (job.output) {
        r.values = std::move(line.data);
    } else {
        r.values.reserve(3 * owned.size() + cut + outer);
        std::size_t i = 0;
        for (auto const& [level, box] : owned) {
            int const n = job.width * amr::refinementPower(level);
            double const dr = length / n;
            Sums patch;
            forEach(box, [&](auto const& at) {
                double const exact = ensman::initial(problem, at[0], n).energy;
                patch.add(at[0], dr, line.data[i], exact);
                i += Line<N>::fields;
            });
            r.values.insert(r.values.end(), {patch.initial, patch.energy, patch.error});
        }
    }
    if (cut) r.values.push_back(line.activeCut);
    if (outer) r.values.push_back(line.escaped);
    return r;
}

inline Reply solve(Job job) {
    switch (job.degree) {
    case 1: return evolve<1>(std::move(job));
    case 2: return evolve<2>(std::move(job));
    case 3: return evolve<3>(std::move(job));
    default: throw std::invalid_argument("Invalid equilibrium sphere degree");
    }
}

}    // namespace problems::radial_equilibrium

HPX_PLAIN_ACTION(problems::radial_equilibrium::solve, amrRadialEquilibrium_action);

namespace problems::radial_equilibrium {

inline Layout layout(int width) {
    auto const& a = getOptions().amr;
    if (width < 4 || width % 2 || a.blockSize < 2 || !amr::fitsHierarchy<1>(width, a.levels) || a.levels > 14)
        throw std::invalid_argument("Invalid equilibrium sphere mesh");
    std::vector<std::vector<amr::PointD<1>>> tags(a.levels);
    // As for Cartesian Su-Olson, flag both sides of a source jump
    // relative to the peak. The Gaussian shell average peaks at j=0.
    for (int l = 0; l < a.levels; ++l) {
        int const n = width * amr::refinementPower(l);
        double prev = ensman::initial(problem, 0, n).source;
        double const threshold = a.threshold * prev;
        auto& marked = tags[l];
        for (int j = 1; j < n; ++j) {
            double const next = ensman::initial(problem, j, n).source;
            if (std::abs(prev - next) >= threshold) {
                for (int i : {j - 1, j})
                    if (marked.empty() || marked.back()[0] / a.blockSize != i / a.blockSize)
                        marked.push_back({i});
            }
            prev = next;
        }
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
        throw std::invalid_argument("equilibrium sphere requires fixed synchronized FV1 leaves");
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
            if (s != owner[p - 1] + 1) throw std::runtime_error("Noncontiguous equilibrium sphere owners");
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
    auto const replies = monopole::launch<amrRadialEquilibrium_action>(std::move(jobs), solve);
    int const steps = replies.front().steps;
    std::size_t cells = 0;
    for (std::size_t s = 0; s < sites; ++s) {
        auto const& r = replies[s];
        if (steps < 1 || r.steps != steps || r.cells != counts[s])
            throw std::runtime_error("Incomplete equilibrium sphere owner work");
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
        file << "r,E,F,P,rho,v,gas_energy,Tgas,Trad,luminosity,E_initial,F_initial,Tgas_initial"
             << (degree == 3 ? ",Q,Q_initial" : "") << ",level,dx\n" << std::setprecision(17);
    }
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        auto const& [level, box] = leaves[p];
        auto const s = owner[p];
        Sums patch;
        if (run.output) {
            int const width = run.width * amr::refinementPower(level);
            double const dr = length / width;
            forEach(box, [&](auto const& i) {
                int const j = i[0];
                double const x = (j + .5) * dr, e = read(s), h = read(s);
                double const pressure = degree == 1 ? slab::M1({h, e}).flux(0)[0] : read(s);
                auto const ref = ensman::initial(problem, j, width);
                patch.add(j, dr, e, ref.energy);
                // Native code units have c = a_R = c_v = 1. The bulb
                // scatters but does not exchange heat with the material.
                double const t = ref.heat / ref.rho;
                file << x << ',' << e << ',' << h << ',' << pressure << ',' << ref.rho << ','
                     << ref.velocity << ',' << ref.heat << ',' << t << ',' << std::sqrt(std::sqrt(e))
                     << ',' << solid * x * x * h << ',' << ref.energy << ',' << ref.flux << ',' << t;
                if (degree == 3) file << ',' << read(s) << ',' << Line<3>::seed(ref).u.q;
                file << ',' << level << ',' << dr << '\n';
            });
        } else {
            patch = {read(s), read(s), read(s)};
        }
        total.initial += patch.initial;
        total.energy += patch.energy;
        total.error += patch.error;
    }
    if (run.output) file.close();
    std::size_t activeMixed = 0;
    for (std::size_t p = 1; p < leaves.size(); ++p)
        if (owner[p] != owner[p - 1] && leaves[p].level != leaves[p - 1].level)
            activeMixed += read(owner[p]) != 0;
    double const escaped = read(active - 1);
    for (std::size_t s = 0; s < sites; ++s)
        if (pos[s] != replies[s].values.size()) throw std::runtime_error("Excess equilibrium data");

    // Independent analytic integral of the truncated source. The fixed
    // exterior shell supplies a signed flux rather than a vacuum loss.
    double const deposited = run.finalTime * ensman::detail::bulbPower *
        ensman::detail::enclosed(length / ensman::detail::bulbWidth);
    double const initial = ratio * total.initial, final = ratio * total.energy;
    double const residual = std::abs(final - initial + escaped - deposited) / std::max(initial, final);
    if (!(residual < 1.e-8 && final > 0))
        throw std::runtime_error("Equilibrium sphere energy budget failed");
    auto const center = ensman::initial(problem, 0, run.width * amr::refinementPower(leaves.front().level));
    if (a.distributed) {
        std::size_t const packets = 2 * (active - 1) * steps;
        std::printf("localities=%zu halo_bytes=%zu halo_buffers=%zu transfer_bytes=%zu "
                    "transfer_buffers=%zu remote_cells=%zu mixed_faces=%zu remote_mixed_faces=%zu "
                    "remote_active_mixed_faces=%zu validation_reductions=%zu\n", sites, packets * (degree + 1) * sizeof(double),
            packets, bytes, 2 * (sites - 1), cells - replies.front().cells, mixed, remoteMixed, activeMixed,
            sites > 1 ? std::size_t(steps) + 1 : 0);
    }
    std::printf("amr dimensions=1 layout=%s patches=%zu cells=%zu finest_level=%d "
                "layout_changes=0 stepping=synchronized fine_steps=%d cell_updates=%zu\n",
        a.layout.c_str(), leaves.size(), cells, finest, steps, cells * steps);
    std::printf("angular_degree=%d\n", degree);
    std::printf("steps=%d energy_residual=%.8g max_Tgas=%.10g rho_left=%.12g "
                "diffusion_mean_abs_E=%.17g c_over_chat=%.10g initial_energy=%.17g energy=%.17g "
                "deposited=%.17g escaped=%.17g\n", steps, residual, center.heat / center.rho, center.rho,
        total.error * 3 / (solid * length * length * length), ratio, initial, final, deposited, escaped);
}

}    // namespace problems::radial_equilibrium
