// Standalone collisionless KDK. The evolving ID blocks stay on their HPX
// localities. CIC requests follow the wrapped positions to the field slabs.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <exception>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/collectives/channel_communicator.hpp>
#include <hpx/hpx.hpp>
#include <hpx/serialization/array.hpp>

#include "amr_slab_particles.hpp"
#include "checkpoint.hpp"
#include "dark_matter_blocks.hpp"
#include "dark_matter_detail.hpp"
#include "dark_matter_p3m.hpp"
#include "gravity_p3m.hpp"

namespace problems::particle_run {

namespace c = hpx::collectives;
namespace detail = dark_matter::detail;
using dark_matter::Vector;

// Continue the serial fold from one ID interval to the next. A single
// fixed-size message per boundary preserves the long-double accumulators
// without shipping the individual forces or rounding at the block cuts.
struct Moments {
    gravity::KickMoments sums;
    Vector origin{};
    double potential = 0;

    void serialize(auto &ar, unsigned) {
        ar & sums.mass & sums.force & sums.torque & sums.geometry.first;
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j <= i; ++j) {
                ar & sums.geometry.second[i][j];
            }
        }
        ar & origin & potential;
    }
};

struct Totals {
    ParticleTotals particles;
    long double kinetic = 0;

    void serialize(auto &ar, unsigned) {
        ar & particles.mass & particles.momentum & kinetic;
    }
};

struct Report {
    Snapshot step{};
    ParticleTotals totals;
    double potential = 0, residual = 0;
    std::size_t particles = 0, particleSteps = 0;
    d::Result traffic;

    void serialize(auto &ar, unsigned) {
        ar & step.cycle & step.time & step.expansion.a & step.expansion.adot;
        ar & totals.mass & totals.momentum & totals.kinetic & potential & residual;
        ar & particles & particleSteps & traffic.poissonCells & traffic.poissonCycles;
        ar & traffic.gravityBytes & traffic.gravityPackets;
    }
};

class Worker {
    std::size_t const me_ = d::rank(), sites_ = d::sites();
    Parameters const &config_;
    Block &block_;
    Report &report_;
    d::PeriodicPoisson field_;
    d::SlabParticles clouds_;
    c::channel_communicator const &chain_;
    std::vector<Vector> force_;
    double peak_ = 0, speed_ = 0, acceleration_ = 0;

    template <class Row>
    Row ordered(std::size_t tag, auto const &append) const {
        Row row{};
        if (me_) {
            row = c::get<Row>(chain_, c::that_site_arg{me_ - 1}, c::tag_arg{tag}).get();
        }
        append(row);
        if (me_ + 1 < sites_) {
            c::set(chain_, c::that_site_arg{me_ + 1}, std::move(row), c::tag_arg{tag}).get();
            return {};
        }
        return row;
    }

    Buffers solve(std::vector<std::size_t> &expected) {
        Buffers requests(sites_);
        auto const &bodies = block_.particles;
        checked([&] {
            for (std::size_t i = 0; i < bodies.size(); ++i) {
                auto const peer = clouds_.pack(block_.first + i, bodies[i], requests);
                expected[peer] += 4;
            }
        });
        auto &traffic = report_.traffic;
        auto const received = d::exchangeGravity(std::move(requests), traffic);
        std::vector<std::span<double const>> queries(received.begin(), received.end());
        auto rho = field_.scalarSource();
        std::fill(rho.begin(), rho.end(), 0.);
        checked([&] { peak_ = clouds_.deposit(queries, rho); });
        report_.residual = field_.solve(traffic);
        Buffers replies(sites_);
        clouds_.sample(queries, {}, false, replies, traffic);
        if (gravity::particleSplit(config_.method)) {
            checked([&] {
                detail::correctSlabs(queries, replies, config_.width, config_.length,
                    config_.constant, [&](Vector const &x) { return clouds_.sampleOwner(x) == me_; },
                    config_.method);
            });
        }
        return d::exchangeGravity(std::move(replies), traffic);
    }

    gravity::KickCorrection balance() {
        std::vector<std::size_t> expected(sites_);
        auto const replies = solve(expected);
        std::vector<std::span<double const>> in(replies.begin(), replies.end());
        auto const &bodies = block_.particles;
        // Validate packet lengths before entering the ordered channel.
        checked([&] {
            for (std::size_t i = 0; i < sites_; ++i) {
                if (in[i].size() != expected[i]) {
                    throw std::runtime_error("Incomplete distributed particle force packet");
                }
            }
        });
        if (gravity::particleSplit(config_.method)) {
            if (me_ + 1 < sites_) {
                report_.traffic.gravityBytes += 4 * sizeof(long double) + sizeof(double);
                ++report_.traffic.gravityPackets;
            }
            auto const moments = ordered<detail::PairMoments>(0, [&](detail::PairMoments &row) {
                for (std::size_t i = 0; i < bodies.size(); ++i) {
                    auto const &body = bodies[i];
                    auto &v = in[clouds_.sampleOwner(body.position)];
                    force_[i] = {v[0], v[1], v[2]};
                    row.add(body.mass, force_[i]);
                    row.potential += detail::bindingEnergy(body.mass, v[3]);
                    v = v.subspan(4);
                }
            });
            gravity::KickCorrection result{};
            Buffers out(sites_);
            if (me_ + 1 == sites_) {
                report_.potential = moments.potential;
                result.translation = moments.correction();
                for (std::size_t i = 0; i < me_; ++i)
                    out[i].assign(result.translation.begin(), result.translation.end());
            }
            auto const received = d::exchangeGravity(std::move(out), report_.traffic);
            if (me_ + 1 != sites_) {
                if (received.back().size() != 3)
                    throw std::runtime_error("Distributed P3M balance failed");
                std::copy_n(received.back().begin(), 3, result.translation.begin());
            }
            return result;
        }
        if (me_ + 1 < sites_) {
            report_.traffic.gravityBytes += 16 * sizeof(long double) + 4 * sizeof(double);
            ++report_.traffic.gravityPackets;
        }
        auto const moments = ordered<Moments>(0, [&](Moments &row) {
            for (std::size_t i = 0; i < bodies.size(); ++i) {
                auto const &body = bodies[i];
                auto x = body.position;
                auto &v = in[clouds_.sampleOwner(x)];
                force_[i] = {v[0], v[1], v[2]};
                if (block_.first + i == 0) {
                    row.origin = x;
                }
                for (int axis = 0; axis < 3; ++axis) {
                    x[axis] -= row.origin[axis];
                }
                row.sums.add(x, body.mass, force_[i]);
                row.potential += detail::bindingEnergy(body.mass, v[3]);
                v = v.subspan(4);
            }
        });

        // The last ID block owns the complete moment sum. Empty replies
        // let every participant leave the exchange if the fit fails.
        gravity::KickCorrection result{};
        Buffers out(sites_);
        std::exception_ptr failure;
        if (me_ + 1 == sites_) {
            report_.potential = moments.potential;
            try {
                result = detail::standaloneCorrection(moments.sums, moments.origin);
            } catch (...) {
                failure = std::current_exception();
            }
            if (!failure) {
                for (std::size_t i = 0; i < me_; ++i) {
                    for (auto const &v : {result.center, result.translation, result.rotation}) {
                        out[i].insert(out[i].end(), v.begin(), v.end());
                    }
                }
            }
        }
        auto const received = d::exchangeGravity(std::move(out), report_.traffic);
        if (failure) {
            std::rethrow_exception(failure);
        }
        if (me_ + 1 != sites_) {
            auto const &v = received.back();
            if (v.size() != 9) {
                throw std::runtime_error("Distributed dark matter balance failed");
            }
            std::copy_n(v.begin(), 3, result.center.begin());
            std::copy_n(v.begin() + 3, 3, result.translation.begin());
            std::copy_n(v.begin() + 6, 3, result.rotation.begin());
        }
        return result;
    }

    void finish(double kick) {
        auto const correction = balance();
        double speed = 0, acceleration = 0;
        for (std::size_t i = 0; i < force_.size(); ++i) {
            auto body = block_.particles[i];
            auto &g = force_[i];
            g = gravity::particleSplit(config_.method) ?
                detail::pairKick(correction.translation, g) :
                correction.apply(body.position, g);
            detail::finishKick(body, g, kick, speed, acceleration);
        }
        auto const limits = d::maximum({peak_, speed, acceleration, 0});
        peak_ = limits[0];
        speed_ = limits[1];
        acceleration_ = limits[2];
    }

public:
    Worker(Parameters const &config, Block &block, Report &report, c::channel_communicator const &chain)
      : config_(config), block_(block), report_(report)
      , field_(config.width, config.length, config.constant, 0, false, gravity::meshMethod(config.method),
            gravity::particleSplit(config.method))
      , clouds_(field_, config.width, config.length, true,
            gravity::particleSplit(config.method) ? gravity::p3m::radius : 0)
      , chain_(chain), force_(block.particles.size()) {}

    void evolve(double end) {
        auto &step = report_.step;
        auto const &scale = config_.scale;
        report_.particles = block_.particles.size();
        auto const &options = getOptions();
        std::optional<lightcone::View> view;
        if (options.output.enabled && options.lightcone.enabled) {
            checked([&] {
                view.emplace(options.lightcone, scale, config_.length, end, block_.total,
                    step.cycle, step.time, step.expansion, me_);
            });
        }
        finish(0);
        output(block_, config_, step, true, step.time == end);
        int const stepWidth = gravity::particleSplit(config_.method) ?
            gravity::p3m::refinement * config_.width : config_.width;
        while (step.time < end) {
            step.cycle = checkpoint::nextCycle(step.cycle);
            double const remaining = end - step.time;
            double const limit = detail::stepLimit(config_.constant, step.expansion.a,
                stepWidth, config_.length, peak_, speed_, acceleration_);
            auto const dt = scale.step(step.expansion, remaining, limit);
            if (!(dt.physical > 0 && dt.supercomoving > 0 && step.time + dt.physical > step.time)) {
                throw std::runtime_error("Dark matter time step stalled");
            }
            double const first = scale.advance(step.expansion, 0.5 * dt.physical).conformal;
            checked([&] {
                auto const shell = view ? view->begin(dt) : std::nullopt;
                for (std::size_t i = 0; i < force_.size(); ++i) {
                    auto body = block_.particles[i];
                    detail::kickDrift(body, force_[i], first,
                        dt.supercomoving, config_.length, shell ? &*shell : nullptr);
                }
            });
            finish(dt.conformal - first);
            step.expansion = dt.end;
            step.time = dt.physical == remaining ? end : step.time + dt.physical;
            report_.particleSteps += block_.particles.size();
            if (view) {
                int const interval = options.checkpoint.interval;
                bool const save = interval && step.cycle % interval == 0;
                if (view->due(step.cycle, save))
                    checked([&] { view->finish(step.cycle, save); });
            }
            output(block_, config_, step, false, step.time == end);
        }
        auto totals = ordered<Totals>(1, [&](Totals &row) {
            row.particles.appendRows(block_.particles.rows(), row.kinetic);
        });
        report_.totals = totals.particles;
        report_.totals.kinetic = 0.5L * totals.kinetic / step.expansion.a / step.expansion.a;
    }
};

Report evolve(double constant, double end) {
    auto const &grid = getOptions().grid;
    Parameters const config{grid.cellsPerAxis ? grid.cellsPerAxis : 32, 2, grid.boxLength,
        constant, grid.scale, getOptions().gravity.solver};
    Report report;
    report.step = {0, 0., grid.scale.at(0)};
    auto block = initial(config, report.step, end);
    checked([&] {
        if (block.first > block.total || block.particles.size() > block.total - block.first) {
            throw std::runtime_error("Invalid distributed particle interval");
        }
        dark_matter::validateRows(block.particles.rows(), config.length);
    });
    auto const chain = c::create_channel_communicator("/octoII/dark_matter/ordered/",
        c::num_sites_arg{d::sites()}, c::this_site_arg{d::rank()}).get();
    std::optional<Worker> worker;
    checked([&] { worker.emplace(config, block, report, chain); });
    worker->evolve(end);
    return report;
}

}    // namespace problems::particle_run

HPX_PLAIN_ACTION(problems::particle_run::evolve, evolveDarkMatter_action);

namespace problems {

void runDistributedDarkMatter(dark_matter::Parameters const &config, double end) {
    using particle_run::Report;
    amr::distributed::PeriodicPoisson::checkMethod(gravity::meshMethod(config.method));
    auto const sites = hpx::find_all_localities();
    if (sites.size() < 2 || config.width < 4 || !std::has_single_bit(unsigned(config.width)) ||
        config.order != 2) {
        throw std::invalid_argument(
            "Distributed dark matter requires multiple localities, power-of-two width >= 4 and order-two forces");
    }
    dark_matter::detail::inverseCellVolume(config.width, config.length);
    config.scale.at(end);
    std::printf("problem=dark_matter final_time=%.12g width=%d order=2 integrator=kdk "
                "gravity=periodic\n", end, config.width);
    std::vector<hpx::future<Report>> jobs(sites.size());
    for (auto const &site : sites) {
        auto const rank = hpx::naming::get_locality_id_from_id(site);
        jobs.at(rank) = hpx::async<evolveDarkMatter_action>(site, config.constant, end);
    }

    Report final;
    std::size_t local = 0, remote = 0, steps = 0, cells = 0, bytes = 0, packets = 0;
    // Drain in rank order even on failure. Only the last report survives the fold.
    std::exception_ptr failure;
    std::size_t i = 0;
    for (auto &job : jobs) {
        try {
            auto const &r = job.get();
            if (i) {
                remote += r.particles;
                steps += r.particleSteps;
                cells += r.traffic.poissonCells;
            } else {
                local = r.particles;
            }
            bytes += r.traffic.gravityBytes;
            packets += r.traffic.gravityPackets;
            if (i + 1 == sites.size()) final = r;
        } catch (...) {
            if (!failure) failure = std::current_exception();
        }
        ++i;
    }
    if (failure) std::rethrow_exception(failure);
    bool const lpt = getOptions().checkpoint.restart.empty() && getOptions().run.mode == "2lpt";
    std::printf("localities=%zu remote_particles=%zu remote_particle_steps=%zu "
                "remote_poisson_cells=%zu poisson_cycles=%zu distributed_2lpt=%d "
                "gravity_bytes=%zu gravity_buffers=%zu\n",
        sites.size(), remote, steps, cells, final.traffic.poissonCycles, int(lpt), bytes, packets);
    reportParticles(final.step, local + remote, final.totals,
        final.potential, final.residual, config.method);
}

}    // namespace problems
