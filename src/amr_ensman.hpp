// Fixed spherical FV1 shells for the Ensman heating and cooling problems.
// Ensman (1994), ApJ 424, 275. https://ntrs.nasa.gov/citations/19950034539
// Use the native angular fluxes, source and opacity on each owner's shells.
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
#include "constants.hpp"
#include "ensman.hpp"
#include "opacities.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "thermal_root.hpp"

namespace problems::radial_ensman {

namespace d = amr::distributed;
using monopole::Layout;
using monopole::Reply;
using ensman::Case;
using ensman::Initial;
using ensman::kGamma;
using ensman::kHydrogenMass;
using ensman::kMu;
using slab::Cell;
using slab::Gas;
using slab::Moment;

constexpr double solid = 4 * std::numbers::pi;
constexpr double radius = ensman::length(Case::heating);
static_assert(radius == ensman::length(Case::cooling));

// Shared with the original uniform driver, including its evaluation order.
struct Scale {
    double density, energy, speed, time, distance, aR, cv, mu;
    explicit Scale(bool lightBulb) {
        auto const c = getCgsConstants();
        auto const& units = getUnits();
        distance = lightBulb ? 1 : units.cm2code();
        time = lightBulb ? 1 : units.s2code();
        density = lightBulb ? 1 : units.g2code() / ipow(distance, 3);
        energy = lightBulb ? 1 : units.erg2code() / ipow(distance, 3);
        speed = lightBulb ? 1 : c.c;
        aR = lightBulb ? 1 : c.aR * energy;
        cv = lightBulb ? 1 : c.kB / ((kGamma - 1) * kMu * kHydrogenMass * sqr(c.c));
        mu = kMu * kHydrogenMass / c.amu;
    }

    Cell cell(Initial const& state, double chi) const {
        double const rho = state.rho * density;
        double const v = state.velocity / speed;
        double const heat = state.heat * energy;
        Gas const gas({rho * v, rho, heat + 0.5 * rho * sqr(v), Gas::entropyTracer(heat)});
        Moment u{state.energy * energy, state.flux * energy / speed, 0};
        u.p = u.m1().flux(0)[0];
        return {gas, u, state.source * energy / time, chi};
    }
};

// Backward Euler at fixed density and zero velocity. After eliminating
// radiation energy the material temperature obeys T + a T^4 = b.
template <int order>
void stationary(Cell& cell, Scale const& scale, double dt, double ratio, double absorption) {
    auto& u = cell.u;
    double const depth = cell.chi * dt / ratio;
    double const anisotropy = u.p - u.e / 3;
    u.e += cell.source * dt / ratio;
    if (absorption > 0) {
        double const z = absorption * depth;
        double const weight = z / (1 + z);
        double const capacity = scale.cv * cell.gas[1];
        double const t = radiation::thermalRoot((cell.gas[2] + ratio * weight * u.e) / capacity,
            ratio * weight * scale.aR / capacity);
        cell.gas[2] = capacity * t;
        u.e = (u.e + z * scale.aR * ipow(t, 4)) / (1 + z);
    }
    u.h /= 1 + depth;
    u.p = u.e / 3 + anisotropy / (1 + depth);
    if constexpr (order == 3) {
        u.q /= 1 + depth;
    }
}

struct Job {
    int width, active;
    double end;
    bool heating, output;
    std::uint8_t degree, finest = 0, prev = 0, next = 0;
    std::vector<std::uint16_t> boxes;

    std::size_t bytes() const {
        return 2 * sizeof(int) + sizeof(double) + 2 * sizeof(bool) + 4 + boxes.size() * sizeof(std::uint16_t);
    }
    void serialize(auto& ar, unsigned) {
        ar & width & active & end & heating & output & degree & finest & prev & next & boxes;
    }
    Case problem() const {
        return heating ? Case::heating : Case::cooling;
    }
    int count(int level) const {
        return width * amr::refinementPower(level);
    }
};

struct Sums {
    double initial = 0, energy = 0, peak = 0;

    void add(int j, double dr, Initial const& ref, double e, double gas, double t, double ratio) {
        double const dv = solid * dr * dr * dr * (double(j) * (j + 1) + 1. / 3);
        initial += dv * (ref.heat + ratio * ref.energy);
        energy += dv * (gas + ratio * e);
        peak = std::max(peak, t);
    }
};

// Store N+1 moments and thermal energy. The static material is computed
// once, including the cell straddling the surface. Only moments cross a cut.
template <int N>
struct Line {
    static constexpr int fields = N + 1, stride = fields + 1;
    struct Material {
        double rho, chi;
    };
    Scale const scale{false};
    std::size_t const rank = d::rank(), sites = d::sites();
    double const ratio = getOptions().radiation.clightRsla;
    double const absorption;
    std::vector<double> data;
    std::vector<Material> medium;
    double source = 0, leftChi = 0, rightChi = 0, escaped = 0;
    std::size_t packets = 0;
    bool activeCut = false;

    explicit Line(Job const& job) : absorption(job.heating ? kHeatingAbsorption : kCoolingAbsorption) {}

    double dx(Job const& job, int level) const {
        return radius * scale.distance / job.count(level);
    }

    static Cell cell(double const* v, double chi) {
        Cell a{};
        a.chi = chi;
        a.u.e = v[0];
        a.u.h = v[1];
        if constexpr (N > 1) a.u.p = v[2];
        if constexpr (N == 3) a.u.q = v[3];
        return a;
    }

    void initialize(Job const& job, Layout const& owned, int count) {
        bool const last = rank + 1 == std::size_t(job.active);
        data.reserve(stride * count + 2 * last + (rank && job.prev != owned.front().level));
        medium.reserve(count);
        for (auto const& [level, box] : owned) {
            int const n = job.count(level);
            forEach(box, [&](auto const& i) {
                auto const ref = ensman::initial(job.problem(), i[0], n);
                auto const chi = sphereOpacities(ref.rho * scale.density, absorption).chi;
                auto const a = scale.cell(ref, chi);
                medium.push_back({a.gas[1], chi});
                if (!i[0]) source = a.source;
                data.push_back(a.u.e);
                data.push_back(a.u.h);
                if constexpr (N > 1) data.push_back(a.u.p);
                if constexpr (N == 3) data.push_back(radiation::closeM2Slab(a.u.tensor()).q[0]);
                data.push_back(a.gas[2]);
            });
        }
        // Reconstruct the two remote material samples from the shared face
        // at the peer's resolution. No material or opacity messages.
        auto const opacity = [&](int edge, int level, int other, int shift) {
            int const j = int(std::int64_t(edge) * job.count(other) / job.count(level)) + shift;
            auto const ref = ensman::initial(job.problem(), j, job.count(other));
            return sphereOpacities(ref.rho * scale.density, absorption).chi;
        };
        if (rank) leftChi = opacity(owned.front().box.lowerBound(0), owned.front().level, job.prev, -1);
        if (!last) rightChi = opacity(owned.back().box.upperBound(0), owned.back().level, job.next, 0);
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
                    send[rank + 1].assign(data.end() - stride, data.end() - 1);
                    ++packets;
                }
            }
            auto const received = d::exchange(std::move(send));
            if (data.empty()) return true;
            auto const unpack = [&](std::size_t peer, auto& trace) {
                auto const& v = received.at(peer);
                if (v.size() != fields) throw std::runtime_error("Incomplete Ensman halo");
                std::copy(v.begin(), v.end(), trace.begin());
            };
            if (rank) unpack(rank - 1, prev);
            if (rank + 1 < active) unpack(rank + 1, next);
        }
        if (data.empty()) return true;
        auto a = cell(data.data(), medium.front().chi);
        double r = slab::close<N>(a);
        Moment left{};
        if (rank) {
            auto b = cell(prev.data(), leftChi);
            double const rb = slab::close<N>(b);
            double const h = .5 * (dx(job, job.prev) + dx(job, owned.front().level));
            left = slab::face<N>(b, a, rb, r, h, false, false).rad;
            activeCut |= job.prev != owned.front().level && b.u.e != a.u.e && left.e != 0;
        }
        std::size_t i = 0;
        for (std::size_t p = 0; p < owned.size(); ++p) {
            auto const& [level, box] = owned[p];
            double const dr = dx(job, level), courant = dt / dr;
            for (int j = box.lowerBound(0); j < box.upperBound(0); ++j, ++i) {
                Cell b{};
                double rr = 0;
                bool const end = i + 1 == medium.size();
                Moment right{};
                if (end && rank + 1 == active) {
                    right = slab::vacuumFace<N>(a.u).rad;
                    escaped += (dt / scale.time) * (solid * radius * radius) * (right.e * scale.speed / scale.energy);
                } else {
                    b = end ? cell(next.data(), rightChi) :
                        cell(data.data() + stride * (i + 1), medium[i + 1].chi);
                    rr = slab::close<N>(b);
                    double const h = j + 1 == box.upperBound(0) ?
                        .5 * (dr + dx(job, end ? job.next : owned[p + 1].level)) : dr;
                    right = slab::face<N>(a, b, r, rr, h, false, false, courant / ratio).rad;
                }

                // Both sides use the same face flux, in increasing radial
                // order. The r^2 and r integrals here are in local dr units.
                double const x = j, l = x * x, hi = (x + 1) * (x + 1);
                double const w = (courant / (x * (x + 1) + 1. / 3)) / ratio;
                auto& u = a.u;
                double const transverse = (u.e - u.p) / 2, angular = u.h - u.q;
                if constexpr (N == 3)
                    u.q += w * (l * left.q - hi * right.q + 1.5 * (hi - l) * (u.p - r));
                u.e += w * (l * left.e - hi * right.e);
                u.h += w * (l * left.h - hi * right.h + (hi - l) * transverse);
                if constexpr (N > 1)
                    u.p += w * (l * left.p - hi * right.p + (hi - l) * angular);

                auto* v = data.data() + stride * i;
                a.gas[1] = medium[i].rho;
                a.gas[2] = v[fields];
                a.source = j == 0 ? source : 0;
                stationary<N>(a, scale, dt, ratio, absorption);
                if (!(a.gas[2] > 0 && std::isfinite(a.gas[2]) && u.e > 0 && std::isfinite(u.e) &&
                      std::abs(u.h) <= u.e)) return false;
                if constexpr (N == 2)
                    if (!(std::abs(u.h) * (std::abs(u.h) / u.e) <= u.p && u.p <= u.e)) return false;
                if constexpr (N == 3)
                    if (!radiation::m3Realizable(u.cubic(), true)) return false;
                v[0] = u.e;
                v[1] = u.h;
                if constexpr (N > 1) v[2] = u.p;
                if constexpr (N == 3) v[3] = u.q;
                v[fields] = a.gas[2];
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
    Line<N> line(job);
    Reply r;
    Layout owned;
    bool ok = true;
    auto const check = [&] {
        if (line.sites > 1) ok = !d::maximum({double(!ok), 0, 0, 0})[0];
        if (!ok) throw std::runtime_error("Invalid Ensman sphere owner state");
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
    double const limit = .25 * line.dx(job, job.finest) / (1. / line.ratio);
    double const end = job.end * line.scale.time;
    for (double time = 0; time < end; ++r.steps) {
        double const dt = std::min(limit, end - time);
        if (!(time + dt > time) || r.steps == std::numeric_limits<int>::max())
            throw std::runtime_error("Ensman sphere clock stalled");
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
    if (line.packets != peers * r.steps) throw std::runtime_error("Incomplete Ensman sphere transfer");
    bool const outer = line.rank + 1 == std::size_t(job.active);
    bool const cut = line.rank && job.prev != owned.front().level;
    double const factor = outer ? line.data[line.data.size() - Line<N>::stride + 1] /
        line.data[line.data.size() - Line<N>::stride] : 0;
    if (job.output) {
        r.values = std::move(line.data);
    } else {
        r.values.reserve(3 * owned.size() + cut + 2 * outer);
        std::size_t i = 0;
        for (auto const& [level, box] : owned) {
            int const n = job.count(level);
            double const dr = radius / n;
            Sums patch;
            forEach(box, [&](auto const& at) {
                auto const ref = ensman::initial(job.problem(), at[0], n);
                auto const* v = line.data.data() + Line<N>::stride * i;
                double const gas = v[Line<N>::fields];
                patch.add(at[0], dr, ref, v[0] / line.scale.energy, gas / line.scale.energy,
                    gas / (line.medium[i].rho * line.scale.cv), line.ratio);
                ++i;
            });
            r.values.insert(r.values.end(), {patch.initial, patch.energy, patch.peak});
        }
    }
    if (cut) r.values.push_back(line.activeCut);
    if (outer) {
        r.values.push_back(line.escaped);
        r.values.push_back(factor);
    }
    return r;
}

inline Reply solve(Job job) {
    switch (job.degree) {
    case 1: return evolve<1>(std::move(job));
    case 2: return evolve<2>(std::move(job));
    case 3: return evolve<3>(std::move(job));
    default: throw std::invalid_argument("Invalid Ensman sphere degree");
    }
}

}    // namespace problems::radial_ensman

HPX_PLAIN_ACTION(problems::radial_ensman::solve, amrRadialEnsman_action);

namespace problems::radial_ensman {

inline Layout layout(int width, Case problem) {
    auto const& a = getOptions().amr;
    if (width < 4 || width % 2 || a.blockSize < 2 || !amr::fitsHierarchy<1>(width, a.levels) || a.levels > 14)
        throw std::invalid_argument("Invalid Ensman sphere mesh");
    std::vector<std::vector<amr::PointD<1>>> tags(a.levels);
    // Refine both sides of a shell-averaged density jump relative to the
    // sphere density. This resolves the photosphere even for a cut shell.
    for (int l = 0; l < a.levels; ++l) {
        int const n = width * amr::refinementPower(l);
        double prev = ensman::initial(problem, 0, n).rho;
        double const threshold = a.threshold * ensman::kSphereDensity;
        auto& marked = tags[l];
        for (int j = 1; j < n; ++j) {
            double const next = ensman::initial(problem, j, n).rho;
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

inline void adaptive(Run const& run, Case problem, int degree) {
    auto const& a = getOptions().amr;
    auto const sites = d::sites();
    if (run.order != 1 || a.subcycle || a.regridInterval || a.regridByFineStep || a.batchCycles ||
        a.partition != AmrPartition::level || getOptions().hydro.weno() || (sites > 1 && !a.distributed))
        throw std::invalid_argument("Ensman sphere requires fixed synchronized FV1 leaves");
    if (!run.restart.empty() || (run.checkpointInterval && run.checkpointInterval != Options::Checkpoint{}.interval))
        throw std::invalid_argument(std::string(run.name) + " AMR does not support --checkpoint.interval");
    Scale const scale(false);
    auto const leaves = layout(run.width, problem);
    auto const active = std::min(sites, leaves.size());
    auto const owner = d::partition<1>(leaves, a.levels, active, false);
    int finest = 0;
    for (auto const& p : leaves) finest = std::max(finest, p.level);
    std::vector<Job> jobs(sites, Job{run.width, int(active), run.finalTime, problem == Case::heating,
        run.output, std::uint8_t(degree), std::uint8_t(finest), 0, 0, {}});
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
            if (s != owner[p - 1] + 1) throw std::runtime_error("Noncontiguous Ensman sphere owners");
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
    auto const replies = monopole::launch<amrRadialEnsman_action>(std::move(jobs), solve);
    int const steps = replies.front().steps;
    std::size_t cells = 0;
    for (std::size_t s = 0; s < sites; ++s) {
        auto const& r = replies[s];
        if (steps < 1 || r.steps != steps || r.cells != counts[s])
            throw std::runtime_error("Incomplete Ensman sphere owner work");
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
            double const dr = radius / width;
            double const codeDr = radius * scale.distance / width;
            forEach(box, [&](auto const& i) {
                int const j = i[0];
                double const x = (j + .5) * codeDr / scale.distance;
                double const e = read(s), h = read(s);
                double const pressure = degree == 1 ? slab::M1({h, e}).flux(0)[0] : read(s);
                double const q = degree == 3 ? read(s) : 0;
                double const heat = read(s);
                auto const ref = ensman::initial(problem, j, width);
                auto const init = scale.cell(ref, 0);
                double const tgas = heat / (init.gas[1] * scale.cv);
                double const flux = h * scale.speed / scale.energy;
                patch.add(j, dr, ref, e / scale.energy, heat / scale.energy, tgas, ratio);
                file << x << ',' << e / scale.energy << ',' << flux << ',' << pressure / scale.energy
                     << ',' << init.gas[1] / scale.density << ",0," << heat / scale.energy << ','
                     << tgas << ',' << std::sqrt(std::sqrt(e / scale.aR)) << ',' << solid * x * x * flux
                     << ',' << init.u.e / scale.energy << ',' << init.u.h * scale.speed / scale.energy
                     << ',' << init.gas[2] / (init.gas[1] * scale.cv);
                if (degree == 3)
                    file << ',' << q / scale.energy << ',' << radiation::closeM2Slab(init.u.tensor()).q[0] / scale.energy;
                file << ',' << level << ',' << dr << '\n';
            });
        } else {
            patch = {read(s), read(s), read(s)};
        }
        total.initial += patch.initial;
        total.energy += patch.energy;
        total.peak = std::max(total.peak, patch.peak);
    }
    if (run.output) file.close();
    std::size_t activeMixed = 0;
    for (std::size_t p = 1; p < leaves.size(); ++p)
        if (owner[p] != owner[p - 1] && leaves[p].level != leaves[p - 1].level)
            activeMixed += read(owner[p]) != 0;
    double const escaped = read(active - 1), factor = read(active - 1);
    for (std::size_t s = 0; s < sites; ++s)
        if (pos[s] != replies[s].values.size()) throw std::runtime_error("Excess Ensman data");

    // Integrate in ergs. Material and RSLA-weighted radiation exchange
    // energy internally. Only the central source and vacuum face remain.
    double const deposited = problem == Case::heating ? 1.e38 * run.finalTime : 0.;
    double const residual = std::abs(total.energy - total.initial + escaped - deposited) /
        std::max(total.initial, total.energy);
    if (!(residual < 1.e-8 && total.energy > 0 && std::isfinite(total.peak)))
        throw std::runtime_error("Ensman sphere energy budget failed");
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
                "outer_flux_factor=%.9g c_over_chat=%.10g initial_energy=%.17g energy=%.17g "
                "deposited=%.17g escaped=%.17g\n", steps, residual, total.peak, center.rho, factor, ratio,
        total.initial, total.energy, deposited, escaped);
}

}    // namespace problems::radial_ensman
