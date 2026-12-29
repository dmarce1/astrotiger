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
#include "m2_closure.hpp"
#include "m3_closure.hpp"
#include "m4_closure.hpp"
#include "opacities.hpp"
#include "options.hpp"
#include "problems.hpp"
#include "radiation.hpp"
#include "radiation_problems.hpp"

namespace problems {
namespace {

    // E, Fx/c, Pxx, Qxxx and Rxxxx through the chosen rank.
    template <std::size_t N>
    using Slab = std::array<double, N>;

    radiation::M3 tensor(Slab<4> const& u) {
        return {u[0], u[1], 0, 0, u[2], 0, 0, (u[0] - u[2]) / 2, 0, u[3], 0, 0,
            (u[1] - u[3]) / 2, 0, 0, 0};
    }

    radiation::M4 tensor(Slab<5> const& u) {
        // Average the transverse factors over a ring of constant x cosine.
        radiation::M4 v{u[0], u[1], 0, 0, u[2], 0, 0, (u[0] - u[2]) / 2, 0, u[3], 0, 0,
            (u[1] - u[3]) / 2};
        v[16] = u[4];
        v[19] = (u[2] - u[4]) / 2;
        v[23] = .75 * (v[7] - v[19]);
        return v;
    }

    Slab<5> physicalFlux(Slab<5> const& u) {
        auto const s = radiation::closeM4Slab(tensor(u));
        return {u[1], u[2], u[3], u[4], s.s[0]};
    }

    Slab<3> physicalFlux(Slab<3> const& u) {
        auto const q = radiation::closeM2Slab(
            {u[0], u[1], 0, 0, u[2], 0, 0, 0.5 * (u[0] - u[2]), 0});
        return {u[1], u[2], q(0, 0, 0)};
    }

    Slab<4> physicalFlux(Slab<4> const& u) {
        auto const r = radiation::closeM3Slab(tensor(u));
        return {u[1], u[2], u[3], r(0, 0, 0, 0)};
    }

    template <std::size_t N>
    Slab<N> boundaryFlux(Slab<N> const& u, int outward, double bath) {
        Slab<N> flux;
        if constexpr (N == 5) {
            flux = radiation::outgoingM4Slab(u[0], u[1], u[2], u[3], u[4], outward);
            flux[3] += bath / 10;
            flux[4] -= outward * bath / 12;
        } else if constexpr (N == 4) {
            flux = radiation::outgoingM3Slab(u[0], u[1], u[2], u[3], outward);
            flux[3] += bath / 10;
        } else {
            flux = radiation::outgoingM2Slab(u[0], u[1], u[2], outward);
        }
        // Incoming isotropic bath integrated over the opposite hemisphere.
        flux[0] -= outward * bath / 4;
        flux[1] += bath / 6;
        flux[2] -= outward * bath / 8;
        return flux;
    }

    template <std::size_t N>
    void marshak(Run const& run) {
        constexpr int width = kSlab.width;
        constexpr double dx = 1.0 / width, cold = 1e-12;
        double const ratio = getOptions().radiation.clightRsla;
        std::array<Slab<N>, width> rad;
        std::array<double, width> material;
        Slab<N> initial{cold, 0, cold / 3};
        if constexpr (N == 5)
            initial[4] = cold / 5;
        rad.fill(initial);
        material.fill(cold);
        double injected = 0;
        int steps = 0;
        for (double time = 0; time < run.finalTime; ++steps) {
            double const dt = std::min(run.finalTime - time, 0.4 * dx * ratio);
            if (!(time + dt > time)) {
                throw std::runtime_error("Marshak time step stalled");
            }
            double const courant = dt / (ratio * dx);
            double const reducedDt = dt / ratio;
            auto left = boundaryFlux(rad.front(), -1, 4);
            auto const right = boundaryFlux(rad.back(), 1, cold);
            injected += dt * (left[0] - right[0]);
            // Carry the physical flux forward so each cell needs one closure for
            // its two interior Lax-Friedrichs faces.
            auto flux = physicalFlux(rad.front());
            for (int i = 0; i < width; ++i) {
                auto& u = rad[i];
                auto face = right;
                if (i + 1 < width) {
                    auto const& v = rad[i + 1];
                    auto const next = physicalFlux(v);
                    for (std::size_t f = 0; f < N; ++f) {
                        face[f] = 0.5 * (flux[f] + next[f] + (u[f] - v[f]));
                    }
                    flux = next;
                }
                for (std::size_t f = 0; f < N; ++f) {
                    u[f] += courant * (left[f] - face[f]);
                }
                // Put E last and damp departures from isotropic emission.
                if constexpr (N == 5)
                    u[4] -= u[0] / 5;
                u[2] -= u[0] / 3;
                std::swap(u[0], u.back());
                stationaryExchange(u, material[i], kMarshakOpacities, reducedDt, ratio);
                std::swap(u[0], u.back());
                u[2] += u[0] / 3;
                if constexpr (N == 5)
                    u[4] += u[0] / 5;
                if (!(u[0] > 0 && u[1] * u[1] <= u[0] * u[2] && u[2] <= u[0] && material[i] > 0)) {
                    throw std::runtime_error("Invalid Marshak state");
                }
                left = face;
            }
            time += dt;
        }

        std::ofstream file;
        if (run.output) {
            file.exceptions(std::ios::badbit | std::ios::failbit);
            file.open(std::string(run.name) + ".csv");
            file << (N == 5 ? "x,E,F,Pxx,Qxxx,Rxxxx,material\n" :
                         N == 4 ? "x,E,F,Pxx,Qxxx,material\n" : "x,E,F,Pxx,material\n")
                 << std::setprecision(17);
        }
        double total = 0;
        for (int i = 0; i < width; ++i) {
            auto const& u = rad[i];
            if constexpr (N == 5) {
                if (!radiation::m4Realizable(tensor(u), true)) {
                    throw std::runtime_error("Invalid M4 Marshak moments");
                }
            } else if constexpr (N == 4) {
                if (!radiation::m3Realizable(tensor(u), true)) {
                    throw std::runtime_error("Invalid M3 Marshak moments");
                }
            }
            total += dx * (ratio * u[0] + material[i]);
            if (run.output) {
                file << (i + 0.5) * dx;
                for (double value : u) {
                    file << ',' << value;
                }
                file << ',' << material[i] << '\n';
            }
        }
        if (run.output) {
            file.close();
        }
        double const expected = (1 + ratio) * cold + injected;
        if (!(std::abs(total - expected) <= 1e-10 * expected)) {
            throw std::runtime_error("Marshak energy budget failed");
        }
        std::printf(
            "steps=%d energy=%.15g net_incident=%.15g material_left=%.15g material_right=%.15g\n",
            steps, total, injected, material.front(), material.back());
    }

}    // namespace

namespace marshak_fv {

namespace d = amr::distributed;
using monopole::Layout;
using monopole::Reply;
constexpr double cold = 1.e-12;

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
        return 1. / (width * amr::refinementPower(level));
    }
};

// The two physical baths never participate in an inter-owner exchange.
template <std::size_t N>
Slab<N> wall(Slab<N> const& u, int outward, double bath) {
    if constexpr (N == 2) {
        auto const flux = marshakFlux(Moments({u[1], u[0]}), outward, bath);
        return {flux[1], flux[0]};
    } else {
        return boundaryFlux(u, outward, bath);
    }
}

template <std::size_t N>
struct Line {
    using State = Slab<N>;
    std::size_t const rank = d::rank(), sites = d::sites();
    double const ratio = getOptions().radiation.clightRsla;
    std::vector<State> rad;
    std::vector<double> material;
    std::size_t packets = 0, retries = 0;
    State prev{}, next{};
    // Only M1 grids with optically thick faces need a second time level.
    std::vector<State> trial;
    std::vector<double> trialGas;

    struct Retry {
        int lo = 0, hi = -1;
        bool contains(int face) const {
            return face >= lo && face <= hi;
        }
    };

    // Both owners reconstruct a cut face in increasing x order. For M1
    // optical depth is measured between centers, including at a level jump.
    static State interior(State const& u, State const& v, State& flux, double dx, double nextDx, bool plain) {
        if constexpr (N == 2) {
            auto const face = solveRiemannProblem(Moments({u[1], u[0]}), Moments({v[1], v[0]}),
                0, plain ? 0. : kMarshakOpacities.chi * (.5 * (dx + nextDx)));
            return {face[1], face[0]};
        } else {
            auto const next = physicalFlux(v);
            State face;
            for (std::size_t f = 0; f < N; ++f)
                face[f] = .5 * (flux[f] + next[f] + (u[f] - v[f]));
            flux = next;
            return face;
        }
    }

    bool exchangeEnergy(State& u, double& gas, double dt) const {
        double const budget = ratio * u[0] + gas;
        if constexpr (N == 5) u[4] -= u[0] / 5;
        if constexpr (N >= 3) u[2] -= u[0] / 3;
        std::swap(u.front(), u.back());
        stationaryExchange(u, gas, kMarshakOpacities, dt / ratio, ratio);
        std::swap(u.front(), u.back());
        if constexpr (N >= 3) u[2] += u[0] / 3;
        if constexpr (N == 5) u[4] += u[0] / 5;
        if (!(u[0] > 0 && gas > 0 && std::abs(ratio * u[0] + gas - budget) <= 1.e-13 * budget))
            return false;
        if constexpr (N == 2) {
            return std::isfinite(u[1]);
        } else if constexpr (N == 3) {
            return u[1] * u[1] <= u[0] * u[2] && u[2] <= u[0];
        } else if constexpr (N == 4) {
            return radiation::m3Realizable(tensor(u), true);
        } else {
            return radiation::m4Realizable(tensor(u), true);
        }
    }

    bool step(Job const& job, Layout const& owned, double dt, Retry retry, std::array<double, 4>& vote) {
        auto const active = std::size_t(job.active);
        if (active > 1 && retry.hi < 0) {
            std::vector<std::vector<double>> send(sites);
            auto const pack = [&](std::size_t peer, State const& u) {
                send[peer].assign(u.begin(), u.end());
                ++packets;
            };
            if (!rad.empty()) {
                if (rank) pack(rank - 1, rad.front());
                if (rank + 1 < active) pack(rank + 1, rad.back());
            }
            auto const received = d::exchange(std::move(send));
            auto const unpack = [&](std::size_t peer, State& u) {
                auto const& v = received.at(peer);
                if (v.size() != N) throw std::runtime_error("Incomplete Marshak trace");
                std::copy_n(v.begin(), N, u.begin());
            };
            if (rad.empty()) return true;
            if (rank) unpack(rank - 1, prev);
            if (rank + 1 < active) unpack(rank + 1, next);
        }
        if (rad.empty()) return true;
        State flux{}, left{};
        if (rank) {
            if constexpr (N > 2) flux = physicalFlux(prev);
            auto const& [level, box] = owned.front();
            bool const plain = retry.hi >= 0 &&
                retry.contains(box.lowerBound(0) * amr::refinementPower(job.finest - level));
            left = interior(prev, rad.front(), flux, job.dx(job.prev), job.dx(level), plain);
        } else {
            if constexpr (N > 2) flux = physicalFlux(rad.front());
            left = wall(rad.front(), -1, 4.);
            vote[1] = left[0];
        }
        std::size_t i = 0;
        for (std::size_t p = 0; p < owned.size(); ++p) {
            auto const& [level, box] = owned[p];
            double const dx = job.dx(level), courant = dt / (ratio * dx);
            auto const begin = i;
            auto const end = i + box.volume();
            for (; i < end; ++i) {
                auto const index = [&] { return box.lowerBound(0) + int(i - begin); };
                auto const stride = [&] { return amr::refinementPower(job.finest - level); };
                auto& u = trial.empty() ? rad[i] : trial[i];
                auto& gas = trial.empty() ? material[i] : trialGas[i];
                if (!trial.empty()) {
                    u = rad[i];
                    gas = material[i];
                }
                State face;
                if (i + 1 == rad.size() && rank + 1 == active) {
                    face = wall(u, 1, cold);
                    vote[2] = face[0];
                } else {
                    double const h = i + 1 < end ? dx :
                        job.dx(p + 1 < owned.size() ? owned[p + 1].level : job.next);
                    bool const plain = retry.hi >= 0 && retry.contains((index() + 1) * stride());
                    face = interior(u, i + 1 < rad.size() ? rad[i + 1] : next, flux, dx, h, plain);
                }
                for (std::size_t f = 0; f < N; ++f) u[f] += courant * (left[f] - face[f]);
                if (!exchangeEnergy(u, gas, dt)) return false;
                if constexpr (N == 2) {
                    if (std::abs(u[1]) > u[0]) {
                        if (trial.empty()) return false;
                        // Report both bounding faces as exact finest-grid integers.
                        vote[0] = std::max(vote[0], double((index() + 1) * stride()));
                        vote[3] = std::max(vote[3], double(-index() * stride()));
                    }
                }
                left = face;
            }
        }
        return true;
    }
};

template <std::size_t N>
Reply evolve(Job job) {
    Reply r;
    Line<N> line;
    Layout owned;
    bool ok = true;
    try {
        if (!job.boxes.empty()) owned = d::unpackLayout<1>(std::move(job.boxes), job.finest);
        for (auto const& p : owned) r.cells += p.box.volume();
        Slab<N> initial{cold};
        if constexpr (N >= 3) initial[2] = cold / 3;
        if constexpr (N == 5) initial[4] = cold / 5;
        line.rad.assign(r.cells, initial);
        line.material.assign(r.cells, cold);
        if constexpr (N == 2) {
            if (job.width < kMarshakOpacities.chi) {
                line.trial.resize(r.cells);
                line.trialGas.resize(r.cells);
            }
        }
        ok = (line.rank < std::size_t(job.active)) == (r.cells > 0);
    } catch (...) {
        ok = false;
    }
    if (line.sites > 1) ok = !d::maximum({double(!ok), 0, 0, 0})[0];
    if (!ok) throw std::runtime_error("Invalid Marshak owner interval");
    double const limit = .4 * job.dx(job.finest) * line.ratio;
    double injected = 0;
    for (double time = 0; time < job.end; ++r.steps) {
        double const dt = std::min(job.end - time, limit);
        if (!(time + dt > time) || r.steps == std::numeric_limits<int>::max())
            throw std::runtime_error("Marshak time step stalled");
        // Each physical face has just one contributor. Reuse the acceptance
        // vote to recover both signed fluxes in native time-step order.
        constexpr double absent = std::numeric_limits<double>::lowest();
        constexpr double fatal = std::numeric_limits<double>::max();
        typename Line<N>::Retry retry;
        for (int attempt = 0;; ++attempt) {
            std::array<double, 4> vote{0, absent, absent, absent};
            try {
                if (!line.step(job, owned, dt, retry, vote)) vote[0] = fatal;
            } catch (...) {
                vote[0] = fatal;
            }
            if (line.sites > 1) vote = d::maximum(vote);
            if (vote[0] == fatal || vote[1] == absent || vote[2] == absent)
                throw std::runtime_error("Invalid Marshak owner step");
            if (vote[0] == 0) {
                if (!line.trial.empty()) {
                    line.rad.swap(line.trial);
                    line.material.swap(line.trialGas);
                }
                if (!line.rank) injected += dt * (vote[1] - vote[2]);
                break;
            }
            // Wibking & Krumholz (2022), section 2.2.2: disable the
            // optical-depth correction if it breaks causality. Retry the
            // original step with cached traces and a common face interval
            // on all owners. Only a new adjacent veto can extend it.
            int const lo = int(-vote[3]), hi = int(vote[0]);
            if (attempt == 4 || (retry.contains(lo) && retry.contains(hi)))
                throw std::runtime_error("Unresolved Marshak flux bound");
            retry.lo = attempt ? std::min(lo, retry.lo) : lo;
            retry.hi = std::max(hi, retry.hi);
            ++line.retries;
        }
        time += dt;
    }
    if (!r.cells) return r;
    bool const last = line.rank + 1 == std::size_t(job.active);
    if (line.packets != (std::size_t(line.rank != 0) + !last) * r.steps)
        throw std::runtime_error("Incomplete Marshak halo");
    auto& data = r.values;
    data.reserve(2 * !line.rank + (job.output ? (N + 1) * r.cells : owned.size() + !line.rank + last));
    if (!line.rank) data.insert(data.end(), {injected, double(line.retries)});
    if (job.output) {
        for (std::size_t i = 0; i < line.rad.size(); ++i) {
            auto const& u = line.rad[i];
            data.insert(data.end(), u.begin(), u.end());
            data.push_back(line.material[i]);
        }
    } else {
        if (!line.rank) data.push_back(line.material.front());
        if (last) data.push_back(line.material.back());
        std::size_t i = 0;
        for (auto const& [level, box] : owned) {
            double const dx = job.dx(level);
            double sum = 0;
            auto const end = i + box.volume();
            for (; i < end; ++i) sum += dx * (line.ratio * line.rad[i][0] + line.material[i]);
            data.push_back(sum);
        }
    }
    return r;
}

Reply solve(Job job) {
    switch (job.degree) {
    case 1: return evolve<2>(std::move(job));
    case 2: return evolve<3>(std::move(job));
    case 3: return evolve<4>(std::move(job));
    case 4: return evolve<5>(std::move(job));
    default: throw std::invalid_argument("Invalid Marshak degree");
    }
}

}    // namespace marshak_fv
}    // namespace problems

HPX_PLAIN_ACTION(problems::marshak_fv::solve, amrMarshak_action);

namespace problems {
namespace marshak_fv {

Layout layout(int width) {
    auto const& a = getOptions().amr;
    if (width < 4 || a.blockSize < 2 || !amr::fitsHierarchy<1>(width, a.levels) || a.levels > 14)
        throw std::invalid_argument("Invalid Marshak mesh");
    std::vector<std::vector<amr::PointD<1>>> tags(a.levels);
    // Fraction of the normally incident beam absorbed in a cell. The
    // attenuation law (Rybicki & Lightman, Radiative Processes, Eq. 1.25)
    // is only a refinement indicator. The update uses both hemispheres.
    for (int l = 0; l < a.levels; ++l) {
        int const n = width * amr::refinementPower(l);
        double const tau = kMarshakOpacities.chi / n;
        double const drop = -std::expm1(-tau);
        for (int i = 0; i < n && drop * std::exp(-tau * i) >= a.threshold; i += a.blockSize)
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

void adaptive(Run const& run, int degree) {
    auto const& a = getOptions().amr;
    auto const sites = d::sites();
    if (run.order != 1 || a.subcycle || a.regridInterval || a.regridByFineStep || a.batchCycles ||
        a.partition != AmrPartition::level || getOptions().hydro.weno() || (sites > 1 && !a.distributed))
        throw std::invalid_argument("Marshak requires fixed synchronized FV1 leaves");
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
            if (s != owner[p - 1] + 1) throw std::runtime_error("Noncontiguous Marshak owners");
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
    auto const replies = monopole::launch<amrMarshak_action>(std::move(jobs), solve);
    int const steps = replies.front().steps;
    std::size_t cells = 0;
    for (std::size_t s = 0; s < sites; ++s) {
        auto const& r = replies[s];
        if (steps < 1 || r.steps != steps || r.cells != counts[s])
            throw std::runtime_error("Incomplete Marshak owner work");
        if (s) bytes += r.bytes();
        cells += r.cells;
    }
    double const ratio = getOptions().radiation.clightRsla;
    std::vector<std::size_t> pos(sites);
    auto const read = [&](std::size_t s) { return replies[s].values.at(pos[s]++); };
    double const injected = read(0);
    auto const retries = std::size_t(read(0));
    double total = 0, left = 0, right = 0;
    std::ofstream file;
    if (run.output) {
        file.exceptions(std::ios::badbit | std::ios::failbit);
        file.open(std::string(run.name) + ".csv");
        file << "x,E,F";
        if (degree >= 2) file << ",Pxx";
        if (degree >= 3) file << ",Qxxx";
        if (degree >= 4) file << ",Rxxxx";
        file << ",material,level,dx\n" << std::setprecision(17);
    } else {
        left = read(0);
        right = read(active - 1);
    }
    for (std::size_t p = 0; p < leaves.size(); ++p) {
        auto const s = owner[p];
        if (!run.output) {
            total += read(s);
            continue;
        }
        auto const& [level, box] = leaves[p];
        double const dx = 1. / (run.width * amr::refinementPower(level));
        double patch = 0;
        forEach(box, [&](auto const& i) {
            double const e = read(s);
            file << (i[0] + .5) * dx << ',' << e;
            for (int j = 1; j <= degree; ++j) file << ',' << read(s);
            right = read(s);
            if (i[0] == 0) left = right;
            patch += dx * (ratio * e + right);
            file << ',' << right << ',' << level << ',' << dx << '\n';
        });
        total += patch;
    }
    if (run.output) file.close();
    for (std::size_t s = 0; s < sites; ++s)
        if (pos[s] != replies[s].values.size()) throw std::runtime_error("Excess Marshak owner data");
    double const expected = (1 + ratio) * cold + injected;
    if (!(std::abs(total - expected) <= 1.e-10 * expected))
        throw std::runtime_error("Marshak energy budget failed");
    if (a.distributed) {
        std::size_t const packets = 2 * (active - 1) * steps;
        std::printf("localities=%zu halo_bytes=%zu halo_buffers=%zu transfer_bytes=%zu "
                    "transfer_buffers=%zu remote_cells=%zu mixed_faces=%zu remote_mixed_faces=%zu "
                    "validation_reductions=%zu\n", sites, packets * (degree + 1) * sizeof(double),
            packets, bytes, 2 * (sites - 1), cells - replies.front().cells, mixed, remoteMixed,
            sites > 1 ? std::size_t(steps) + 1 + retries : 0);
    }
    std::printf("amr dimensions=1 layout=%s patches=%zu cells=%zu finest_level=%d "
                "layout_changes=0 stepping=synchronized fine_steps=%d cell_updates=%zu\n",
        a.layout.c_str(), leaves.size(), cells, finest, steps, cells * steps);
    std::printf("angular_degree=%d flux_retries=%zu\n", degree, retries);
    std::printf("steps=%d energy=%.15g net_incident=%.15g material_left=%.15g material_right=%.15g\n",
        steps, total, injected, left, right);
}

}    // namespace marshak_fv

void runMarshakM2(Run const& run) {
    if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
        marshak_fv::adaptive(run, 2);
        return;
    }
    marshak<3>(run);
}

void runMarshakM3(Run const& run) {
    if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
        marshak_fv::adaptive(run, 3);
        return;
    }
    marshak<4>(run);
}

void runMarshakM4(Run const& run) {
    if (getOptions().amr.levels > 0 || getOptions().amr.layout == "octree") {
        marshak_fv::adaptive(run, 4);
        return;
    }
    marshak<5>(run);
}

}    // namespace problems
