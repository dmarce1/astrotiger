// Fixed FV1 emitting sphere slab. The action belongs to literature_radiation.cpp.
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
#include "literature_initial.hpp"
#include "options.hpp"
#include "problems.hpp"

namespace problems::radial_sphere {

namespace d = amr::distributed;
using monopole::Layout;
using monopole::Reply;
constexpr double length = 2., solid = 4 * std::numbers::pi;

inline double opacity() {
    return getOptions().run.mode == "opaque" ? 7500. : 8.;
}

// The largest sphere opacity is 7500. On large RSLA steps the
// optical depth stays bounded by the transport CFL even when chi*dt
// overflows. Keep ordinary steps in the native multiplication order.
inline double opticalDepth(double chi, double dt, double ratio) {
    return dt < std::numeric_limits<double>::max() / 7500 ? chi * dt / ratio : chi * (dt / ratio);
}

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

template <int N>
struct Line {
    using State = std::array<double, N + 1>;
    std::size_t const rank = d::rank(), sites = d::sites();
    double const ratio = getOptions().radiation.clightRsla;
    std::vector<State> data;
    std::size_t packets = 0;
    double const chi = opacity();
    double escaped = 0;
    std::vector<double> deposited;

    slab::Cell cell(State const& v, bool emitting) const {
        slab::Cell a{};
        a.chi = emitting ? chi : 0.;
        a.u.e = v[0];
        a.u.h = v[1];
        if constexpr (N > 1) a.u.p = v[2];
        if constexpr (N == 3) a.u.q = v[3];
        return a;
    }

    static slab::Moment face(slab::Cell const& a, slab::Cell const& b,
        double r, double rr, double dx) {
        return slab::face<N>(a, b, r, rr, dx, false, false).rad;
    }

    bool step(Job const& job, Layout const& owned, double dt) {
        auto const active = std::size_t(job.active);
        State prev{}, next{};
        if (active > 1) {
            std::vector<std::vector<double>> send(sites);
            auto const pack = [&](std::size_t peer, State const& v) {
                send[peer].assign(v.begin(), v.end());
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
                if (packet.size() != N + 1) throw std::runtime_error("Incomplete emitting sphere halo");
                std::copy(packet.begin(), packet.end(), v.begin());
            };
            if (rank) unpack(rank - 1, prev);
            if (rank + 1 < active) unpack(rank + 1, next);
        }
        if (data.empty()) return true;
        auto const& first = owned.front();
        int const lo = first.box.lowerBound(0);
        int const edge = job.width * amr::refinementPower(first.level) / 2;
        auto a = cell(data.front(), lo < edge);
        double r = slab::close<N>(a);
        double const coreDepth = N == 1 ? opticalDepth(chi, dt, ratio) : 0.;
        double const coreDenominator = 1 + coreDepth;
        // The origin has zero area. The exterior is transparent and
        // receives no incoming intensity, even in the opaque-core test.
        slab::Moment left{};
        if (rank) {
            auto b = cell(prev, lo <= edge);
            double const rb = slab::close<N>(b);
            left = face(b, a, rb, r, .5 * (job.dx(job.prev) + job.dx(first.level)));
        }
        std::size_t i = 0;
        for (std::size_t p = 0; p < owned.size(); ++p) {
            auto const& [level, box] = owned[p];
            int const width = job.width * amr::refinementPower(level);
            double const dr = length / width, step = dt / dr;
            for (int j = box.lowerBound(0); j < box.upperBound(0); ++j, ++i) {
                slab::Cell b{};
                slab::Moment right;
                double rr = 0;
                if (i + 1 == data.size() && rank + 1 == active) {
                    right = slab::vacuumFace<N>(a.u).rad;
                    if (!(right.e >= 0 && std::isfinite(right.e))) return false;
                    escaped += dt * (solid * length * length) * right.e;
                } else {
                    b = cell(i + 1 == data.size() ? next : data[i + 1], j + 1 < width / 2);
                    rr = slab::close<N>(b);
                    double const h = j + 1 < box.upperBound(0) ? dr :
                        job.dx(p + 1 < owned.size() ? owned[p + 1].level : job.next);
                    right = face(a, b, r, rr, .5 * (dr + h));
                }
                // Every shared flux is multiplied by the same physical r^2
                // on both sides. Curvature terms use old closed moments.
                double const x = j, y = j + 1.;
                double const l = x * x, h = y * y, w = (step / volume(j)) / ratio;
                auto& u = data[i];
                u[0] += w * (l * left.e - h * right.e);
                u[1] += w * (l * left.h - h * right.h + .5 * (h - l) * (a.u.e - a.u.p));
                if constexpr (N > 1)
                    u[2] += w * (l * left.p - h * right.p + (h - l) * (a.u.h - a.u.q));
                if constexpr (N == 3)
                    u[3] += w * (l * left.q - h * right.q + 1.5 * (h - l) * (a.u.p - r));
                double const before = u[0];
                double const depth = N == 1 ? (a.chi ? coreDepth : 0.) : opticalDepth(a.chi, dt, ratio);
                double const denominator = N == 1 ? (a.chi ? coreDenominator : 1.) : 1 + depth;
                u[0] = (before + depth) / denominator;
                u[1] /= denominator;
                if constexpr (N > 1) u[2] = u[0] / 3 + (u[2] - before / 3) / denominator;
                if constexpr (N == 3) u[3] /= denominator;
                if (a.chi) deposited[p] += measure(j, dr) * ratio * (u[0] - before);
                if (!(u[0] > 0 && std::isfinite(u[0]) && std::abs(u[1]) <= u[0])) return false;
                if constexpr (N == 2) {
                    if (!(u[1] * u[1] <= u[0] * u[2] && u[2] <= u[0])) return false;
                }
                if constexpr (N == 3) {
                    if (!radiation::m3Realizable(cell(u, false).u.cubic(), true)) return false;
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
        if (!ok) throw std::runtime_error("Invalid emitting sphere owner state");
    };
    try {
        if (!job.boxes.empty()) owned = d::unpackLayout<1>(std::move(job.boxes), job.finest);
        for (auto const& p : owned) r.cells += p.box.volume();
        line.data.reserve(r.cells);
        line.deposited.resize(owned.size());
        for (auto const& [level, box] : owned) {
            double const dr = job.dx(level);
            forEach(box, [&](auto const& i) {
                auto const ref = radtest::shell(i[0] * dr, (i[0] + 1) * dr, line.chi);
                auto& u = line.data.emplace_back();
                std::copy_n(ref.begin(), N + 1, u.begin());
            });
        }
        ok = (line.rank < std::size_t(job.active)) == (r.cells > 0);
    } catch (...) {
        ok = false;
    }
    check();
    double const limit = .24 * job.dx(job.finest) / (1. / line.ratio);
    for (double time = 0; time < job.end; ++r.steps) {
        double const dt = std::min(job.end - time, limit);
        if (!(time + dt > time) || r.steps == std::numeric_limits<int>::max())
            throw std::runtime_error("emitting sphere clock stalled");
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
    if (line.packets != peers * r.steps) throw std::runtime_error("Incomplete emitting sphere transfer");
    bool const outer = line.rank + 1 == std::size_t(job.active);
    auto const heated = [&](auto const& patch) {
        return patch.box.lowerBound(0) < job.width * amr::refinementPower(patch.level) / 2;
    };
    auto& data = r.values;
    data.reserve((job.output ? (N + 1) * line.data.size() : 3 * owned.size()) +
        std::count_if(owned.begin(), owned.end(), heated) + outer);
    if (outer) data.push_back(line.escaped);
    std::size_t i = 0;
    for (std::size_t p = 0; p < owned.size(); ++p) {
        auto const& [level, box] = owned[p];
        if (heated(owned[p])) data.push_back(line.deposited[p]);
        Sums patch;
        double const dr = job.dx(level);
        forEach(box, [&](auto const& at) {
            auto const& u = line.data[i++];
            if (job.output) {
                data.insert(data.end(), u.begin(), u.end());
            } else {
                int const j = at[0];
                auto const exact = radtest::shell(j * dr, (j + 1) * dr, line.chi);
                patch.add(j, dr, u[0], exact[0]);
            }
        });
        if (!job.output) data.insert(data.end(), {patch.initial, patch.energy, patch.error});
    }
    return r;
}

inline Reply solve(Job job) {
    switch (job.degree) {
    case 1: return evolve<1>(std::move(job));
    case 2: return evolve<2>(std::move(job));
    case 3: return evolve<3>(std::move(job));
    default: throw std::invalid_argument("Invalid emitting sphere degree");
    }
}

}    // namespace problems::radial_sphere

HPX_PLAIN_ACTION(problems::radial_sphere::solve, amrRadialSphere_action);

namespace problems::radial_sphere {

inline Layout layout(int width) {
    auto const& a = getOptions().amr;
    if (width < 4 || width % 2 || a.blockSize < 2 || !amr::fitsHierarchy<1>(width, a.levels) || a.levels > 14)
        throw std::invalid_argument("Invalid emitting sphere mesh");
    std::vector<std::vector<amr::PointD<1>>> tags(a.levels);
    // Tag the emitting side of the opacity jump by the fraction absorbed
    // in its last shell. Even base widths put the surface on a face.
    for (int l = 0; l < a.levels; ++l) {
        int const n = width * amr::refinementPower(l);
        if (-std::expm1(-opacity() * (length / n)) >= a.threshold)
            tags[l].push_back({n / 2 - 1});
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
        throw std::invalid_argument("emitting sphere requires fixed synchronized FV1 leaves");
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
            if (s != owner[p - 1] + 1) throw std::runtime_error("Noncontiguous emitting sphere owners");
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
    auto const replies = monopole::launch<amrRadialSphere_action>(std::move(jobs), solve);
    int const steps = replies.front().steps;
    std::size_t cells = 0;
    for (std::size_t s = 0; s < sites; ++s) {
        auto const& r = replies[s];
        if (steps < 1 || r.steps != steps || r.cells != counts[s])
            throw std::runtime_error("Incomplete emitting sphere owner work");
        if (s) bytes += r.bytes();
        cells += r.cells;
    }
    double const ratio = getOptions().radiation.clightRsla;
    std::vector<std::size_t> pos(sites);
    auto const read = [&](std::size_t s) { return replies[s].values.at(pos[s]++); };
    double const chi = opacity(), escaped = read(active - 1);
    Sums total;
    double deposited = 0;
    std::ofstream file;
    if (run.output) {
        file.exceptions(std::ios::badbit | std::ios::failbit);
        file.open(std::string(run.name) + ".csv");
        file << "r,E,F_over_c,P" << (degree == 3 ? ",Q" : "")
             << ",E_exact,H_exact,P_exact,Q_exact,R_exact,luminosity_over_c,level,dx\n"
             << std::setprecision(17);
    }
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        auto const& [level, box] = leaves[p];
        int const width = run.width * amr::refinementPower(level);
        auto const s = owner[p];
        if (box.lowerBound(0) < width / 2) deposited += read(s);
        Sums patch;
        if (run.output) {
            double const dr = length / width;
            forEach(box, [&](auto const& i) {
                int const j = i[0];
                double const x = (j + .5) * dr, e = read(s), h = read(s);
                double const pressure = degree == 1 ? slab::M1({h, e}).flux(0)[0] : read(s);
                file << x << ',' << e << ',' << h << ',' << pressure;
                if (degree == 3) file << ',' << read(s);
                auto const exact = radtest::shell(j * dr, (j + 1) * dr, chi);
                patch.add(j, dr, e, exact[0]);
                for (double m : exact) file << ',' << m;
                file << ',' << solid * x * x * h << ',' << level << ',' << dr << '\n';
            });
        } else {
            patch = {read(s), read(s), read(s)};
        }
        total.initial += patch.initial;
        total.energy += patch.energy;
        total.error += patch.error;
    }
    if (run.output) file.close();
    for (std::size_t s = 0; s < sites; ++s)
        if (pos[s] != replies[s].values.size()) throw std::runtime_error("Excess sphere data");
    double const initial = ratio * total.initial, final = ratio * total.energy;
    double const residual = std::abs(final - initial + escaped - deposited) / std::max(initial, final);
    if (!(residual < 1.e-8 && final > 0 && escaped >= 0))
        throw std::runtime_error("Sphere energy budget failed");
    // Murchikova et al. (2017), Eqs. 29–30. As in the uniform driver
    // compare closure of the analytic surface state to its next moment.
    auto const exact = radtest::sphere(1, chi);
    slab::Cell surface{};
    surface.u = {exact[0], exact[1], exact[2], exact[3]};
    double const predicted = degree == 3 ? slab::close<3>(surface) :
        degree == 2 ? radiation::closeM2Slab(surface.u.tensor()).q[0] : surface.u.m1().flux(0)[0];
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
    std::printf("steps=%d energy_residual=%.9g c_over_chat=%.9g E_L1=%.17g "
                "surface_closure=%.17g surface_exact=%.17g initial_energy=%.17g energy=%.17g "
                "deposited=%.17g escaped=%.17g\n", steps, residual, ratio,
        total.error * 3 / (solid * length * length * length), predicted / exact[0],
        exact[degree + 1] / exact[0], initial, final, deposited, escaped);
}

}    // namespace problems::radial_sphere
