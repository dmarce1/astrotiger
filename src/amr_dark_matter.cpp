// Periodic, fixed two-level collisionless particle mesh. Particle IDs follow
// the original lattice or sphere sequence, independently of spatial ownership.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/collectives/channel_communicator.hpp>
#include <hpx/hpx.hpp>
#include <hpx/serialization/array.hpp>

#include "amr_apex.hpp"
#include "amr_dark_matter_mesh.hpp"
#include "checkpoint.hpp"
#include "dark_matter_blocks.hpp"
#include "gravity_kick.hpp"

namespace problems::particle_mesh {

namespace c = hpx::collectives;
using dark_matter::Parameters;
using dark_matter::Particle;
using dark_matter::Snapshot;
using particle_run::checked;

struct Report {
    Traffic traffic;
    Snapshot step{};
    ParticleTotals totals;
    double potential = 0, residual = 0, raw = 0;
    long double deposited = 0;
    int width = 0;

    void serialize(auto &ar, unsigned) {
        ar & step.cycle & step.time & step.expansion.a & step.expansion.adot;
        ar & totals.mass & totals.momentum & totals.kinetic & potential & residual;
        ar & raw & deposited & width & traffic.count;
        auto &g = traffic.gravity;
        ar & g.poissonCycles & g.gravityBytes & g.gravityPackets;
    }
};

struct Moments {
    gravity::KickMoments sums;
    Vector origin{};
    double potential = 0;

    void serialize(auto &ar, unsigned) {
        ar & sums.mass & sums.force & sums.torque & sums.geometry.first;
        for (int i = 0; i < 3; ++i)
            for (int j = 0; j <= i; ++j)
                ar & sums.geometry.second[i][j];
        ar & origin & potential;
    }
};

struct Resident {
    std::size_t id;
    Particle particle;
    Vector force{};
    double phi = 0;

    void append(std::vector<double> &out) const {
        auto const &[x, p, m] = particle;
        out.insert(out.end(), {double(id), x[0], x[1], x[2], p[0], p[1], p[2]});
    }
};

class Worker {
    std::size_t const me_ = d::rank(), sites_ = d::sites();
    Parameters const &config_;
    Report &report_;
    Traffic &traffic_;
    Mesh mesh_;
    c::channel_communicator const &chain_;
    std::vector<Resident> bodies_;
    std::size_t const total_ = getOptions().initial.particleCount;
    double const mass_ = getOptions().initial.totalMass / total_;
    double peak_ = 0, speed_ = 0, acceleration_ = 0;

    void records(std::span<double const> v, auto const &put) const {
        if (v.size() % 7) throw std::runtime_error("Incomplete AMR particle record");
        while (!v.empty()) {
            auto const id = std::size_t(v[0]);
            if (id >= total_) throw std::runtime_error("Invalid AMR particle ID");
            put(Resident{id, {{v[1], v[2], v[3]}, {v[4], v[5], v[6]}, mass_}});
            v = v.subspan(7);
        }
    }

    void receive(Buffers &&out, Counter bytes) {
        if (sites_ == 1) return;
        auto const in = traffic_.send(std::move(out), bytes);
        std::size_t size = bodies_.size();
        for (auto const &v : in) size += v.size() / 7;
        bodies_.reserve(size);
        bool const changed = size != bodies_.size();
        for (auto const &v : in)
            records(v, [&](Resident const &b) { bodies_.push_back(b); });
        if (changed) std::ranges::sort(bodies_, {}, &Resident::id);
    }

    void initialize(double end) {
        Buffers out(sites_);
        {
            auto block = particle_run::initial(config_, report_.step, end);
            bool const boosted = getOptions().run.mode == "boosted_wave";
            checked([&] {
                dark_matter::validateRows(block.particles.rows(), 1.);
                auto const &particles = block.particles;
                bodies_.reserve(particles.size());
                for (std::size_t i = 0; i < particles.size(); ++i) {
                    Resident b{block.first + i, particles[i]};
                    if (boosted) b.particle.momentum[0] = 0.5;
                    auto const peer = mesh_.owner(mesh_.host(b.particle.position));
                    if (peer == me_) bodies_.push_back(b);
                    else b.append(out[peer]);
                }
            });
        }
        receive(std::move(out), initialBytes);
    }

    void drift(double first, double dt) {
        Buffers out(sites_);
        auto &count = traffic_.count;
        checked([&] {
            std::size_t kept = 0;
            for (auto &b : bodies_) {
                auto &p = b.particle;
                auto const old = mesh_.level(mesh_.host(p.position));
                auto const before = p.position;
                detail::kickDrift(p, b.force, first, dt, 1.);
                for (int axis = 0; axis < 3; ++axis) {
                    double const x = before[axis] + dt * p.momentum[axis];
                    count[periodicCrossings] += x < 0 || x >= 1;
                }
                auto const host = mesh_.host(p.position);
                count[levelCrossings] += old != mesh_.level(host);
                auto const peer = mesh_.owner(host);
                if (peer == me_) {
                    if (&bodies_[kept] != &b) bodies_[kept] = b;
                    ++kept;
                } else {
                    b.append(out[peer]);
                    ++count[migrations];
                }
            }
            bodies_.resize(kept);
        });
        receive(std::move(out), migrationBytes);
        if (me_) count[remoteSteps] += bodies_.size();
    }

    // Send one position to each touched peer. Its returned samples follow
    // the original stencil order, without an ID or geometry per corner.
    Buffers queries() {
        Buffers out(sites_);
        if (sites_ == 1) return out;
        std::vector<std::size_t> last(sites_, total_);
        for (auto const &b : bodies_) {
            auto const &x = b.particle.position;
            mesh_.visit(x, [&](std::size_t peer, Corner const &c, double, bool mixed) {
                if (peer == me_) return;
                if (mixed) traffic_.count[remoteMixed] += c.side == 2 ? 8 : 1;
                if (last[peer] != b.id) {
                    out[peer].insert(out[peer].end(), {double(b.id), x[0], x[1], x[2]});
                    last[peer] = b.id;
                    ++traffic_.count[remoteClouds];
                }
            });
        }
        return traffic_.send(std::move(out), cloudBytes);
    }

    // Merge the sorted sender streams in ID order. No particle-sized
    // scratch list or sender-dependent reassociation of density sums.
    void deposit(Buffers const &requests) {
        mesh_.clear();
        auto in = views(requests);
        std::vector<std::size_t> active;
        for (std::size_t i = 0; i < sites_; ++i) {
            if (in[i].size() % 4) throw std::runtime_error("Short AMR cloud request");
            if (!in[i].empty()) active.push_back(i);
        }
        auto local = bodies_.begin();
        while (!active.empty()) {
            auto const next = std::min_element(active.begin(), active.end(),
                [&](auto a, auto b) { return in[a].front() < in[b].front(); });
            auto &v = in[*next];
            while (local != bodies_.end() && local->id < std::size_t(v[0])) {
                mesh_.deposit(local->particle.position, mass_);
                ++local;
            }
            mesh_.deposit({v[1], v[2], v[3]}, mass_);
            v = v.subspan(4);
            if (v.empty()) active.erase(next);
        }
        for (; local != bodies_.end(); ++local) mesh_.deposit(local->particle.position, mass_);
    }

    template <class T>
    void gather(Buffers &&requests, std::vector<Sample<T>> &field) {
        mesh_.restrictField(field);
        Buffers out(sites_);
        for (std::size_t i = 0; i < sites_; ++i) {
            std::span<double const> v(requests[i]);
            while (!v.empty()) {
                mesh_.visit({v[1], v[2], v[3]}, [&](auto peer, Corner const &c, double, bool) {
                    if (peer == me_) pack(out[i], mesh_.sample(c, field));
                });
                v = v.subspan(4);
            }
        }
        requests.clear();
        auto const incoming = sites_ == 1 ? std::move(out) : traffic_.send(std::move(out), cloudBytes);
        auto in = views(incoming);
        for (auto &b : bodies_) {
            Sample<T> sum{};
            mesh_.visit(b.particle.position, [&](auto peer, Corner const &c, double w, bool) {
                auto const f = peer == me_ ? mesh_.sample(c, field) : take<T>(in[peer]);
                for (int axis = 0; axis < 4; ++axis) sum[axis] += w * f[axis];
            });
            for (int axis = 0; axis < 3; ++axis) {
                b.force[axis] = double(sum[axis]);
                report_.raw = std::max(report_.raw, std::abs(b.force[axis]));
            }
            b.phi = double(sum[3]);
        }
        consumed(in);
    }

    // Each rank covers one interval of the Morton curve. Continue the
    // native long-double moment fold across cuts in (patch, ID) order.
    // Only one fixed-size prefix crosses each boundary, even for empty sites.
    gravity::KickCorrection balance() {
        std::vector<int> head(mesh_.patches(), -1), next(bodies_.size());
        for (std::size_t i = bodies_.size(); i-- > 0;) {
            auto const id = mesh_.order(mesh_.host(bodies_[i].particle.position));
            next[i] = std::exchange(head[id], int(i));
        }
        Moments row;
        if (me_)
            row = c::get<Moments>(chain_, c::that_site_arg{me_ - 1}, c::tag_arg{0}).get();
        for (int first : head) {
            for (int i = first; i != -1; i = next[i]) {
                auto const &b = bodies_[i];
                auto x = b.particle.position;
                if (!row.sums.mass) row.origin = x;
                for (int axis = 0; axis < 3; ++axis) x[axis] -= row.origin[axis];
                row.sums.add(x, mass_, b.force);
                row.potential += detail::bindingEnergy(mass_, b.phi);
            }
        }
        gravity::KickCorrection correction{};
        Buffers out(sites_);
        std::exception_ptr failure;
        if (me_ + 1 < sites_) {
            c::set(chain_, c::that_site_arg{me_ + 1}, std::move(row), c::tag_arg{0}).get();
            traffic_.gravity.gravityBytes += 16 * sizeof(long double) + 4 * sizeof(double);
            ++traffic_.gravity.gravityPackets;
        } else {
            report_.potential = row.potential;
            try {
                correction = detail::standaloneCorrection(row.sums, row.origin);
            } catch (...) {
                failure = std::current_exception();
            }
            if (!failure) {
                for (std::size_t i = 0; i < me_; ++i)
                    for (auto const &v : {correction.center, correction.translation, correction.rotation})
                        out[i].insert(out[i].end(), v.begin(), v.end());
            }
        }
        auto const in = d::exchangeGravity(std::move(out), traffic_.gravity);
        if (failure) std::rethrow_exception(failure);
        if (me_ + 1 < sites_) {
            auto const &v = in.back();
            if (v.size() != 9) throw std::runtime_error("AMR particle balance failed");
            std::copy_n(v.begin(), 3, correction.center.begin());
            std::copy_n(v.begin() + 3, 3, correction.translation.begin());
            std::copy_n(v.begin() + 6, 3, correction.rotation.begin());
        }
        return correction;
    }

    void finish(double kick) {
        auto requests = queries();
        deposit(requests);
        report_.residual = mesh_.solve(peak_, report_.deposited);
        if (mesh_.wide()) {
            std::vector<Sample<long double>> wide(mesh_.cells());
            gather(std::move(requests), wide);
        } else {
            gather(std::move(requests), mesh_.samples());
        }
        auto const correction = balance();
        double speed = 0, acceleration = 0;
        for (auto &b : bodies_) {
            b.force = correction.apply(b.particle.position, b.force);
            detail::finishKick(b.particle, b.force, kick, speed, acceleration);
        }
        auto const limits = d::maximum({peak_, speed, acceleration, 0});
        peak_ = limits[0];
        speed_ = limits[1];
        acceleration_ = limits[2];
    }

    // Output windows are ID ranges, not owner ranges. The console never
    // assembles a full snapshot or a mesh for evolution.
    void output(double end) const {
        auto const &options = getOptions().output;
        auto const &step = report_.step;
        if (!options.enabled || (step.cycle && step.time < end &&
                (!options.interval || step.cycle % options.interval))) return;
        std::optional<ParticleCsv> csv;
        checked([&] { if (!me_) csv.emplace("dark_matter", step); });
        auto it = bodies_.begin();
        std::vector<Particle> window;
        constexpr std::size_t batch = 4096;
        for (std::size_t lo = 0; lo < total_; lo += batch) {
            auto const stop = std::min(total_, lo + batch);
            Buffers out(sites_);
            while (it != bodies_.end() && it->id < stop) {
                it->append(out.front());
                ++it;
            }
            auto const incoming = d::exchange(std::move(out));
            checked([&] {
                if (me_) return;
                window.assign(stop - lo, Particle{});
                std::size_t count = 0;
                for (auto const &v : incoming) {
                    records(v, [&](Resident const &b) {
                        if (b.id < lo || b.id >= stop || window[b.id - lo].mass != 0.)
                            throw std::runtime_error("Invalid AMR particle snapshot ID");
                        window[b.id - lo] = b.particle;
                        ++count;
                    });
                }
                if (count != window.size()) throw std::runtime_error("Incomplete AMR particle snapshot");
                csv->append(window);
                if (stop == total_) csv->finish();
            });
        }
    }

public:
    Worker(Parameters const &config, Report &report, c::channel_communicator const &chain)
      : config_(config), report_(report), traffic_(report.traffic)
      , mesh_(config.width, config.constant, traffic_), chain_(chain) {}

    void evolve(double end) {
        auto &step = report_.step;
        auto const &scale = config_.scale;
        report_.width = mesh_.auxiliary();
        initialize(end);
        finish(0);
        output(end);
        while (step.time < end) {
            step.cycle = checkpoint::nextCycle(step.cycle);
            double const remaining = end - step.time;
            double const limit = detail::stepLimit(config_.constant, step.expansion.a,
                report_.width, 1., peak_, speed_, acceleration_);
            auto const dt = scale.step(step.expansion, remaining, limit);
            if (!(dt.physical > 0 && dt.supercomoving > 0 && step.time + dt.physical > step.time))
                throw std::runtime_error("Dark matter time step stalled");
            double const first = scale.advance(step.expansion, 0.5 * dt.physical).conformal;
            drift(first, dt.supercomoving);
            finish(dt.conformal - first);
            step.expansion = dt.end;
            step.time = dt.physical == remaining ? end : step.time + dt.physical;
            output(end);
        }
        long double kinetic = 0;
        for (auto const &b : bodies_)
            report_.totals.append(std::span(&b.particle, 1), kinetic);
        report_.totals.kinetic = 0.5L * kinetic;
        traffic_.count[particleCount] = bodies_.size();
        if (me_) traffic_.count[remoteParticles] = bodies_.size();
    }
};

Report evolve(double constant, double end) {
    OCTOII_APEX_SCOPE(timer, "action.amrDarkMatterWorker_action");
    auto const &grid = getOptions().grid;
    Parameters const config{grid.cellsPerAxis ? grid.cellsPerAxis : 32, 2, 1.,
        constant, grid.scale, gravity::Method::multigrid};
    Report report;
    report.step = {0, 0., grid.scale.at(0)};
    auto const chain = c::create_channel_communicator("/octoII/amr_dark_matter/ordered/",
        c::num_sites_arg{d::sites()}, c::this_site_arg{d::rank()}).get();
    std::optional<Worker> worker;
    checked([&] { worker.emplace(config, report, chain); });
    worker->evolve(end);
    return report;
}

}    // namespace problems::particle_mesh

HPX_PLAIN_ACTION(problems::particle_mesh::evolve, amrDarkMatterWorker_action);

namespace problems {

void runAmrDarkMatter(double constant, double end) {
    using namespace particle_mesh;
    if (!(end > 0 && std::isfinite(end)))
        throw std::invalid_argument("Invalid AMR dark matter final time");
    auto const sites = hpx::find_all_localities();
    auto const &grid = getOptions().grid;
    std::printf("problem=dark_matter final_time=%.12g width=%d order=2 integrator=kdk "
                "gravity=periodic mesh=amr auxiliary=slab_multigrid\n",
        end, grid.cellsPerAxis ? grid.cellsPerAxis : 32);
    std::vector<hpx::future<Report>> jobs(sites.size());
    for (auto const &site : sites) {
        auto const rank = hpx::naming::get_locality_id_from_id(site);
        jobs.at(rank) = hpx::async<amrDarkMatterWorker_action>(site, constant, end);
    }
    Report result;
    auto &n = result.traffic.count;
    auto &g = result.traffic.gravity;
    std::exception_ptr failure;
    for (auto &job : jobs) {
        try {
            auto const r = job.get();
            result.step = r.step;
            result.width = r.width;
            result.raw = std::max(result.raw, r.raw);
            result.deposited += r.deposited;
            result.totals.mass += r.totals.mass;
            result.totals.kinetic += r.totals.kinetic;
            for (int axis = 0; axis < 3; ++axis)
                result.totals.momentum[axis] += r.totals.momentum[axis];
            result.potential = r.potential;    // Final rank has the ordered sum.
            result.residual = r.residual;
            g.poissonCycles = r.traffic.gravity.poissonCycles;
            g.gravityBytes += r.traffic.gravity.gravityBytes;
            g.gravityPackets += r.traffic.gravity.gravityPackets;
            for (std::size_t j = 0; j < n.size(); ++j) n[j] += r.traffic.count[j];
        } catch (...) {
            if (!failure) failure = std::current_exception();
        }
    }
    if (failure) std::rethrow_exception(failure);
    if (n[particleCount] != getOptions().initial.particleCount)
        throw std::runtime_error("AMR particle count changed during migration");
    std::printf("amr_dark_matter sites=%zu cells=%zu coarse_cells=%zu fine_cells=%zu "
                "remote_cells=%zu aux_width=%d remote_poisson_cells=%zu "
                "remote_particles=%zu remote_particle_steps=%zu remote_clouds=%zu remote_mixed=%zu "
                "migrations=%zu level_crossings=%zu periodic_crossings=%zu "
                "cloud_bytes=%zu cloud_packets=%zu mesh_bytes=%zu mesh_packets=%zu "
                "migration_bytes=%zu migration_packets=%zu initial_bytes=%zu initial_packets=%zu "
                "gravity_bytes=%zu gravity_buffers=%zu poisson_cycles=%zu "
                "max_raw_force=%.17g deposited_mass=%.17Lg\n",
        sites.size(), n[coarseCells] + n[fineCells], n[coarseCells], n[fineCells],
        n[remoteCells], result.width, n[remotePoissonCells], n[remoteParticles],
        n[remoteSteps], n[remoteClouds], n[remoteMixed], n[migrations], n[levelCrossings],
        n[periodicCrossings], n[cloudBytes], n[cloudPackets], n[meshBytes], n[meshPackets],
        n[migrationBytes], n[migrationPackets], n[initialBytes], n[initialPackets],
        g.gravityBytes, g.gravityPackets, g.poissonCycles, result.raw, result.deposited);
    reportParticles(result.step, n[particleCount], result.totals,
        result.potential, result.residual, gravity::Method::multigrid);
}

}    // namespace problems
