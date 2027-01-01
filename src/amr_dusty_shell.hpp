// Synchronous radial FV1. The shell, continuous Gaussian source and
// stationary atmosphere follow the native dusty-shell problem (Skinner
// & Ostriker 2013, Eq. 112 and discussion, Wibking & Krumholz 2022, 3.3.4).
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
#include "amr_radiating_blast.hpp"
#include "amr_workers.hpp"
#include "benchmark_slab.hpp"
#include "ensman.hpp"
#include "literature_initial.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems::dusty_shell {

namespace d = amr::distributed;
using monopole::Layout;
using monopole::Reply;
using radtest::Setup;
using radtest::gammaGas;
using slab::Cell;
using slab::Face;
using slab::Gas;
using std::numbers::pi;

struct Job {
    int width, active;
    double end, column;
    bool output;
    std::uint8_t degree, finest, prev = 0, next = 0;
    std::vector<std::uint16_t> boxes;

    std::size_t bytes() const {
        return 2 * sizeof(int) + 2 * sizeof(double) + sizeof(bool) + 4 +
            boxes.size() * sizeof(std::uint16_t);
    }
    void serialize(auto &ar, unsigned) {
        ar & width & active & end & column & output & degree & finest & prev & next & boxes;
    }
};

inline Layout layout(int width) {
    auto const &a = getOptions().amr;
    if (a.levels != 1 || a.ratio != 2 || width < 4 || a.blockSize < 2 ||
        !amr::fitsHierarchy<1>(width, a.levels))
        throw std::invalid_argument("Invalid adaptive dusty shell mesh");
    // Follow the illuminated interior out to the shell at r0. As on
    // the radial blast, thresholds above unity leave the base grid intact.
    std::vector<std::vector<amr::PointD<1>>> tags(1);
    for (int i = 0; i < width; ++i) {
        double const r = 4 * (i + .5) / width;
        if (std::exp(-r * r) < a.threshold) break;
        tags[0].push_back({i});
    }
    auto const mode = a.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
    amr::Topology<1> const physical{{true}};
    auto leaves = amr::makeLayout<1>(width, std::move(tags), mode, a.blockSize, physical);
    amr::validateLayout(leaves, width, 1, physical);
    std::ranges::sort(leaves, {}, [](auto const &leaf) {
        return leaf.box.lowerBound(0) << (1 - leaf.level);
    });
    return leaves;
}

// One scalar seed per remote cut. Walk each exterior shell once on
// the coordinator, with the same right-to-left additions made within
// each owner. No replica of the radiation or gas arrays is needed.
struct Initial {
    double rho, h, e;
    Initial(Setup const &p, int i, double dr, double &column) {
        auto const profile = radtest::dustProfile((i + .5) * dr, p.r0, p.rhoFloor, p.c);
        rho = profile[0];
        h = profile[1];
        double const increment = 3 * p.opacity * rho * h * dr;
        e = h / .95 + column + .5 * increment;
        column += increment;
    }

    template <int N>
    Cell cell(Setup const &p) const {
        auto a = p.fluid(rho, 0,
            std::max(p.pressureFloor, rho * p.gasConstant * std::pow(e / p.c.aR, .25)), e, h);
        if constexpr (N == 3) a.u.q = radiation::closeM2Slab(a.u.tensor()).q[0];
        return a;
    }
};

inline double source(Setup const &p, int i, double dr) {
    double const width = radtest::dustWidth(p.r0);
    return radtest::dustPower * p.energy / p.c.c *
        ensman::detail::gaussianShell(i * dr / width, (i + 1) * dr / width) /
        (4 * pi * p.volume(i) * std::pow(dr, 3));
}

inline Cell unpack(double const *v, int n) {
    Cell a{};
    for (int k = 0; k < Gas::kFields; ++k) a.gas[k] = v[k];
    a.u = {v[4], v[5], n >= 2 ? v[6] : 0., n == 3 ? v[7] : 0.};
    return a;
}

// Combine these in radial patch order even when an owner spans many
// blocks. All integrated masses and energies are in CGS, including R*E.
struct Totals {
    double mass = 0, energy = 0, moment = 0, momentum = 0;

    void add(Setup const &p, Cell const &a, int i, double dr) {
        double const volume = radial_blast::volume(i, dr);
        double const dm = volume * (a.gas[1] / p.density);
        mass += dm;
        energy += volume * ((p.ratio * a.u.e + a.gas[2]) / p.energy);
        moment += dm * ((i + .5) * dr);
        momentum += dm * (a.gas[0] * p.c.c / a.gas[1]);
    }

    void merge(Totals const &t) {
        mass += t.mass;
        energy += t.energy;
        moment += t.moment;
        momentum += t.momentum;
    }
};

enum Budget { initialMass, initialEnergy, injection, floorMass, floorHeat, budgetSize };

template <int N>
struct Shell {
    static_assert(Gas::kFields == 4);
    static constexpr int fields = N + 5, stride = fields + 1;
    Setup const p{radtest::Test::dust, {}};
    std::size_t const rank = d::rank(), sites = d::sites();
    std::vector<double> data;
    std::size_t packets = 0;
    bool activeCut = false;
    double speed = 1 / p.ratio;
    double escapedMass = 0, escapedGas = 0, escapedLight = 0;

    double dr(Job const &job, int level) const {
        return p.length / (job.width << level);
    }

    void store(double *v, Cell const &a) {
        auto const &g = a.gas;
        auto const &u = a.u;
        double const pressure = g.getPressure();
        if (
#ifndef NDEBUG
            !std::isfinite(g[1]) || !std::isfinite(pressure) || !std::isfinite(g[0]) ||
            !std::isfinite(g[2]) || !std::isfinite(g[3]) || !std::isfinite(u.e) ||
#endif
            !(g[1] > 0 && pressure > 0 && u.e > 0 && std::abs(u.h) <= u.e))
            throw std::runtime_error("Invalid dusty shell state");
        if constexpr (N == 2)
            if (!(std::abs(u.h) * (std::abs(u.h) / u.e) <= u.p && u.p <= u.e))
                throw std::runtime_error("Invalid dusty shell M2 moments");
        if constexpr (N == 3)
            if (!radiation::m3Realizable(u.cubic(), true))
                throw std::runtime_error("Invalid dusty shell M3 moments");
        speed = std::max(speed, std::abs(g[0] / g[1]) + std::sqrt(gammaGas * pressure / g[1]));
        for (int k = 0; k < Gas::kFields; ++k) v[k] = g[k];
        v[4] = u.e;
        v[5] = u.h;
        if constexpr (N >= 2) v[6] = u.p;
        if constexpr (N == 3) v[7] = u.q;
    }

    void initialize(Job const &job, Layout const &owned, Reply &out) {
        double column = job.column;
        out.values.resize(budgetSize * owned.size());
        std::size_t const records = job.output ? fields * out.cells : 4 * owned.size();
        std::size_t const extra = 3 * (rank + 1 == std::size_t(job.active)) +
            (rank && job.prev != owned.front().level);
        data.reserve(std::max(std::size_t(out.cells * stride), records + out.values.size() + extra));
        data.resize(out.cells * stride);
        auto *v = data.data() + data.size();
        for (auto k = owned.size(); k-- > 0;) {
            auto const &[level, box] = owned[k];
            double const h = dr(job, level);
            auto *budget = out.values.data() + budgetSize * k;
            for (int i = box.upperBound(0); i-- > box.lowerBound(0);) {
                auto const a = Initial(p, i, h, column).cell<N>(p);
                v -= stride;
                store(v, a);
                // First face uses the native, unconverted initial opacity.
                // Reuse this slot for the time-independent source thereafter.
                v[fields] = a.chi;
                double const volume = radial_blast::volume(i, h);
                budget[initialMass] += volume * (a.gas[1] / p.density);
                budget[initialEnergy] += volume * ((p.ratio * a.u.e + a.gas[2]) / p.energy);
            }
        }
    }

    void couple(Cell &a, int i, double h, slab::GrayStage const &stage, double rate,
        double *budget) const {
        double const volume = radial_blast::volume(i, h);
        double const amount = rate * stage.dt;
        budget[injection] += volume * (amount / p.energy);
        a.u.e += amount / p.ratio;
        if constexpr (N > 1) a.u.p += amount / (3 * p.ratio);
        auto &g = a.gas;
        if (!(g[1] > 0)) throw std::runtime_error("Nonpositive shell density");
        double const mass = std::max(0., p.rhoFloor * p.density - g[1]);
        budget[floorMass] += volume * (mass / p.density);
        g[1] += mass;
        double const heat = p.pressureFloor * p.energy / (gammaGas - 1);
        double const minimum = .5 * g[0] * g[0] / g[1] + heat;
        if (g[2] < minimum) {
            budget[floorHeat] += volume * ((minimum - g[2]) / p.energy);
            g[2] = minimum;
            g[3] = Gas::entropyTracer(heat);
        }
        double const chi = p.opacity * g[1] / p.density;
        slab::exchange<N>(a, {chi, chi, 0}, stage);
    }

    void step(Job const &job, Layout const &owned, double dt, bool first, Reply &out) {
        speed = 1 / p.ratio;
        auto const active = std::size_t(job.active);
        auto const read = [&](double const *v) {
            Cell a = unpack(v, N);
            a.chi = first ? v[fields] : p.opacity * a.gas[1] / p.density;
            return a;
        };
        Cell prev{}, next{};
        if (active > 1) {
            std::size_t const count = fields + int(first);
            std::vector<std::vector<double>> send(sites);
            if (!data.empty()) {
                if (rank) send[rank - 1].assign(data.begin(), data.begin() + count);
                if (rank + 1 < active) {
                    auto const last = data.end() - stride;
                    send[rank + 1].assign(last, last + count);
                }
            }
            auto const received = d::exchange(std::move(send));
            if (data.empty()) return;
            auto const trace = [&](std::size_t peer) {
                auto const &values = received.at(peer);
                if (values.size() != count)
                    throw std::runtime_error("Incomplete dusty shell halo");
                ++packets;
                return read(values.data());
            };
            if (rank) prev = trace(rank - 1);
            if (rank + 1 < active) next = trace(rank + 1);
        }
        if (data.empty()) return;

        // Both sides of a cut use the same left-to-right Riemann solve
        // at the common spherical surface, with true centre spacing.
        auto *v = data.data();
        slab::GrayStage const stage(p.mu, gammaGas, dt, p.ratio);
        auto a = read(v);
        double r = slab::close<N>(a);
        Face left{};
        if (rank) {
            double const h = .5 * (dr(job, job.prev) + dr(job, owned.front().level));
            double const rl = slab::close<N>(prev);
            left = slab::face<N>(prev, a, rl, r, h, true, false);
            activeCut |= job.prev != owned.front().level && (left.rad.e != 0 || left.gas[1] != 0);
        }
        for (std::size_t k = 0; k < owned.size(); ++k) {
            auto const &[level, box] = owned[k];
            double const h = dr(job, level), courant = dt / h;
            auto *budget = out.values.data() + budgetSize * k;
            for (int i = box.lowerBound(0); i < box.upperBound(0); ++i, v += stride) {
                bool const last = v + stride == data.data() + data.size();
                Cell b{};
                double rr = 0;
                Face right{};
                if (last && rank + 1 == active) {
                    right = slab::vacuumFace<N>(a.u);
                    auto ghost = a.gas;
                    if (ghost[0] < 0) ghost[0] *= -1;
                    right.gas = solveRiemannProblem(a.gas, ghost, 0);
                    double const surfaceTime = radial_blast::surface(p.length) * dt;
                    escapedMass += surfaceTime * (right.gas[1] / p.density);
                    escapedGas += surfaceTime * (right.gas[2] / p.energy);
                    escapedLight += surfaceTime * (right.rad.e / p.energy);
                } else {
                    b = last ? next : read(v + stride);
                    rr = slab::close<N>(b);
                    double const hr = i + 1 < box.upperBound(0) ? h :
                        dr(job, last ? job.next : owned[k + 1].level);
                    right = slab::face<N>(a, b, r, rr, .5 * (h + hr), true, false);
                }
                radial_blast::advance<N>(a, left, right, r, i, courant, p.ratio);
                if (first) v[fields] = source(p, i, h);
                couple(a, i, h, stage, v[fields], budget);
                store(v, a);
                left = right;
                a = b;
                r = rr;
            }
        }
    }

    void finish(Job const &job, Layout const &owned, Reply &out) {
        auto const peers = std::size_t(rank != 0) + (rank + 1 < std::size_t(job.active));
        if (packets != peers * out.steps) throw std::runtime_error("Incomplete dusty shell exchange");
        // Compact in place. A silent job returns just four final patch
        // sums, in exactly the same order as a full profile request.
        auto const *v = data.data();
        auto *w = data.data();
        for (auto const &[level, box] : owned) {
            Totals patch;
            for (int i = box.lowerBound(0); i < box.upperBound(0); ++i, v += stride) {
                if (job.output) {
                    for (int j = 0; j < fields; ++j) *w++ = v[j];
                } else {
                    patch.add(p, unpack(v, N), i, dr(job, level));
                }
            }
            if (!job.output) {
                *w++ = patch.mass;
                *w++ = patch.energy;
                *w++ = patch.moment;
                *w++ = patch.momentum;
            }
        }
        data.resize(w - data.data());
        data.insert(data.end(), out.values.begin(), out.values.end());
        if (rank + 1 == std::size_t(job.active)) {
            data.push_back(escapedMass);
            data.push_back(escapedGas);
            data.push_back(escapedLight);
        }
        if (rank && job.prev != owned.front().level) data.push_back(activeCut);
        out.values = std::move(data);
    }
};

template <int N>
Reply evolve(Job job) {
    Shell<N> line;
    Reply out;
    Layout owned;
    bool ok = true;
    auto const vote = [&] {
        if (line.sites > 1) {
            auto const result = d::maximum({line.speed, double(!ok), 0, 0});
            line.speed = result[0];
            ok = !result[1];
        }
        if (!ok) throw std::runtime_error("Invalid dusty shell owner state");
    };
    try {
        if (!job.boxes.empty()) owned = d::unpackLayout<1>(std::move(job.boxes), job.finest);
        for (auto const &leaf : owned) out.cells += leaf.box.volume();
        ok = (line.rank < std::size_t(job.active)) == (out.cells > 0);
        if (ok && out.cells) line.initialize(job, owned, out);
    } catch (...) {
        ok = false;
    }
    vote();
    double const end = job.end * line.p.time;
    double const limit = .24 * line.dr(job, job.finest);
    for (double t = 0; t < end; ++out.steps) {
        double const dt = std::min(end - t, limit / line.speed);
        if (!(t + dt > t) || out.steps == std::numeric_limits<int>::max())
            throw std::runtime_error("Dusty shell timestep stalled");
        try {
            line.step(job, owned, dt, !out.steps, out);
        } catch (...) {
            ok = false;
        }
        vote();
        t += dt;
    }
    if (out.cells) line.finish(job, owned, out);
    return out;
}

inline Reply solve(Job job) {
    switch (job.degree) {
    case 1: return dusty_shell::evolve<1>(std::move(job));
    case 2: return dusty_shell::evolve<2>(std::move(job));
    case 3: return dusty_shell::evolve<3>(std::move(job));
    default: throw std::invalid_argument("Invalid dusty shell order");
    }
}

}    // namespace problems::dusty_shell

HPX_PLAIN_ACTION(problems::dusty_shell::solve, amrDustyShell_action);

namespace problems::dusty_shell {

inline void write(std::ostream &file, Setup const &p, Cell const &a, int degree,
    int i, int level, double dr) {
    auto const &u = a.u;
    auto const &g = a.gas;
    double const rho = g[1] / p.density, pressure = g.getPressure() / p.energy;
    file << (i + .5) * dr << ',' << u.e / p.energy << ',' << u.h / p.energy << ',' << u.p / p.energy;
    if (degree == 3) file << ',' << u.q / p.energy;
    file << ',' << rho << ',' << g[0] * p.c.c / g[1] << ',' << pressure << ','
         << pressure / (p.gasConstant * rho) << ',' << std::pow(u.e / (p.energy * p.c.aR), .25)
         << ',' << g[2] / p.energy << ',' << level << ',' << dr << '\n';
}

inline void adaptive(Run const &run, Setup const &p) {
    auto const &a = getOptions().amr;
    auto const sites = d::sites();
    int const degree = run.name.ends_with("_m3") ? 3 : run.name.ends_with("_m2") ? 2 : 1;
    if (run.order != 1 || a.subcycle || a.regridInterval || a.regridByFineStep || a.batchCycles ||
        a.partition != AmrPartition::level || getOptions().hydro.weno() || (sites > 1 && !a.distributed))
        throw std::invalid_argument("Dusty shell requires fixed synchronized FV1 leaves");
    if (!run.restart.empty() || (run.checkpointInterval && run.checkpointInterval != Options::Checkpoint{}.interval))
        throw std::invalid_argument("Adaptive dusty shell does not support checkpoints");
    if (!(run.finalTime > 0 && run.finalTime <= std::numeric_limits<double>::max() / p.time))
        throw std::invalid_argument("Invalid dusty shell duration");
    auto const leaves = layout(run.width);
    auto const n = leaves.size(), active = std::min(sites, n);
    auto const owner = d::partition<1>(leaves, a.levels, active, false);
    int finest = 0;
    for (auto const &leaf : leaves) finest = std::max(finest, leaf.level);
    std::vector<Job> jobs(sites, Job{run.width, int(active), run.finalTime, 0., run.output,
        std::uint8_t(degree), std::uint8_t(finest), 0, 0, {}});
    std::size_t mixed = 0, remoteMixed = 0, bytes = 0;
    std::vector<int> counts(sites);
    std::vector<std::size_t> blocks(sites);
    for (std::size_t i = 0; i < n; ++i) {
        auto const &[level, box] = leaves[i];
        auto const s = owner[i];
        if (i && level != leaves[i - 1].level) ++mixed;
        if (i && s != owner[i - 1]) {
            jobs[owner[i - 1]].next = level;
            jobs[s].prev = leaves[i - 1].level;
            remoteMixed += jobs[s].prev != level;
        }
        auto &boxes = jobs[s].boxes;
        boxes.push_back(level);
        boxes.push_back(box.lowerBound(0));
        boxes.push_back(box.upperBound(0));
        counts[s] += box.volume();
        ++blocks[s];
    }
    double column = 0;
    for (std::size_t k = n; k > 1 && owner[k - 1] != 0;) {
        --k;
        auto const &[level, box] = leaves[k];
        double const dr = p.length / (run.width << level);
        for (int i = box.upperBound(0); i-- > box.lowerBound(0);)
            (void)Initial(p, i, dr, column);
        if (owner[k] != owner[k - 1]) jobs[owner[k - 1]].column = column;
    }
    for (std::size_t s = 1; s < sites; ++s) bytes += jobs[s].bytes();
    auto const replies = monopole::launch<amrDustyShell_action>(std::move(jobs), solve);
    int const steps = replies.front().steps;
    std::size_t cells = 0, activeMixed = 0, at = 0;
    std::array<double, budgetSize> budget{};
    Totals total;
    double lostMass = 0, gas = 0, light = 0;
    std::ofstream file;
    if (run.output) {
        file.exceptions(std::ios::badbit | std::ios::failbit);
        file.open(std::string(run.name) + ".csv");
        file << "r,E,F_over_c,P" << (degree == 3 ? ",Q" : "")
             << ",rho,v,p,Tgas,Trad,gas_energy,level,dr\n" << std::setprecision(17);
    }
    for (std::size_t s = 0; s < sites; ++s) {
        auto const &r = replies[s];
        bool const cut = s && s < active && leaves[at - 1].level != leaves[at].level;
        std::size_t const records = run.output ? (degree + 5) * counts[s] : 4 * blocks[s];
        auto const expected = records + budgetSize * blocks[s] + 3 * (s + 1 == active) + cut;
        if (steps < 1 || r.steps != steps || r.cells != counts[s] || r.values.size() != expected)
            throw std::runtime_error("Incomplete dusty shell owner work");
        if (s) bytes += r.bytes();
        cells += r.cells;
        if (!r.cells) continue;
        auto const *v = r.values.data();
        auto const *b = v + records;
        for (std::size_t k = 0; k < blocks[s]; ++k, ++at) {
            auto const &[level, box] = leaves[at];
            double const dr = p.length / (run.width << level);
            for (double &value : budget) value += *b++;
            Totals patch;
            if (run.output) {
                for (int i = box.lowerBound(0); i < box.upperBound(0); ++i) {
                    auto cell = unpack(v, degree);
                    if (degree == 1) slab::close<1>(cell);
                    patch.add(p, cell, i, dr);
                    write(file, p, cell, degree, i, level, dr);
                    v += degree + 5;
                }
            } else {
                patch = {v[0], v[1], v[2], v[3]};
                v += 4;
            }
            total.merge(patch);
        }
        if (s + 1 == active) {
            lostMass = *b++;
            gas = *b++;
            light = *b++;
        }
        if (cut) activeMixed += *b != 0;
    }
    if (run.output) file.close();
    double const residual = std::abs(total.energy - budget[initialEnergy] + gas + light -
        budget[injection] - budget[floorHeat]) / std::max(budget[initialEnergy], total.energy);
    double const massError = std::abs(total.mass - budget[initialMass] + lostMass -
        budget[floorMass]) / budget[initialMass];
    if (!(total.mass > 0 && total.energy > 0 && residual < 1e-8 && massError < 1e-10))
        throw std::runtime_error("Dusty shell conservation failed");
    if (a.distributed) {
        std::size_t const packets = 2 * (active - 1) * steps;
        std::size_t const traces = std::size_t(steps) * (degree + 5) + 1;
        std::size_t const halo = 2 * (active - 1) * traces * sizeof(double);
        std::printf("localities=%zu halo_bytes=%zu halo_buffers=%zu transfer_bytes=%zu "
                    "transfer_buffers=%zu remote_cells=%zu mixed_faces=%zu remote_mixed_faces=%zu "
                    "remote_active_mixed_faces=%zu validation_reductions=%zu\n", sites, halo, packets,
            bytes, 2 * (sites - 1), cells - replies.front().cells, mixed, remoteMixed, activeMixed,
            sites > 1 ? std::size_t(steps) + 1 : 0);
    }
    std::printf("amr dimensions=1 layout=%s patches=%zu cells=%zu finest_level=%d "
                "layout_changes=0 stepping=synchronized fine_steps=%d cell_updates=%zu\n",
        a.layout.c_str(), n, cells, finest, steps, cells * steps);
    double const radius = total.moment / total.mass / p.r0;
    double const scale = radtest::dustPower * p.opacity / (4 * pi * p.r0 * p.c.c);
    std::printf("angular_degree=%d\nsteps=%d c_over_chat=%.17g mass_residual=%.17g "
                "energy_residual=%.17g initial_mass=%.17g mass=%.17g initial_energy=%.17g "
                "energy=%.17g boundary_mass=%.17g boundary_energy=%.17g source_integral=%.17g "
                "floor_mass=%.17g floor_heat=%.17g escape_integral=%.17g gas_escape=%.17g "
                "atmosphere_mass_fraction=%.17g atmosphere_energy_fraction=%.17g "
                "r_over_r0=%.17g mean_speed=%.17g thin_speed_at_r=%.17g\n",
        degree, steps, p.ratio, massError, residual, budget[initialMass], total.mass,
        budget[initialEnergy], total.energy, -lostMass, -(gas + light), budget[injection],
        budget[floorMass], budget[floorHeat], light, gas, budget[floorMass] / (5e5 * p.c.msol),
        budget[floorHeat] / budget[initialEnergy], radius, total.momentum / total.mass,
        std::sqrt(2 * scale * std::max(0., 1 - 1 / radius)));
}

}    // namespace problems::dusty_shell
