// Fixed, adaptively sampled slab monopoles. Only pn_run.cpp owns this HPX action.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <limits>
#include <numbers>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include <hpx/hpx.hpp>
#include <hpx/serialization/vector.hpp>

#include "amr_layout.hpp"
#include "amr_partition.hpp"
#include "amr_workers.hpp"
#include "constants.hpp"
#include "gaussian_pulse.hpp"
#include "options.hpp"
#include "pn_exchange.hpp"

namespace problems::monopole {

constexpr double background = 1.e-4, heat = .01, gamma = 5. / 3;
constexpr double perturbation = .25 * background;

// Integrate the cosine, as for the Cartesian FV profile. Midpoint sampling
// on a mixed grid would change the initial global radiation budget.
struct Initial {
    std::optional<GaussianPulse> pulse;
    double amplitude = 0;

    Initial(bool coupled, double dx) {
        if (coupled) {
            double const z = std::numbers::pi * dx;
            amplitude = perturbation * std::sin(z) / z;
        } else {
            pulse.emplace(0., dx);
        }
    }

    double operator()(double x) const {
        return pulse ? (*pulse)(x)[0] : background + amplitude * std::cos(2 * std::numbers::pi * x);
    }
};

using Layout = std::vector<amr::PatchBox<1>>;

inline Layout layout(int width, bool coupled) {
    auto const& options = getOptions().amr;
    if (!amr::fitsHierarchy<1>(width, options.levels) || width < 2 || options.levels > 14) {
        throw std::invalid_argument("Invalid monopole mesh");
    }
    double const threshold = options.threshold * (coupled ? perturbation : 1.);
    std::vector<std::vector<amr::PointD<1>>> tags(options.levels);
    for (int l = 0; l < options.levels; ++l) {
        int const n = width * amr::refinementPower(l);
        double const dx = 1. / n;
        Initial const initial(coupled, dx);
        double prev = initial((n - .5) * dx);
        for (int i = 0; i < n; ++i) {
            double const next = initial((i + .5) * dx);
            if (std::abs(next - prev) >= threshold) {
                tags[l].push_back({i ? i - 1 : n - 1});
                tags[l].push_back({i});
            }
            prev = next;
        }
    }
    auto const mode = options.layout == "octree" ? amr::LayoutMode::octree : amr::LayoutMode::patch;
    return amr::makeLayout<1>(width, std::move(tags), mode, options.blockSize);
}

struct Job {
    int width, finest;
    double end;
    bool coupled, output;
    std::vector<std::uint16_t> boxes;
    std::size_t bytes() const {
        return 2 * sizeof(int) + sizeof(double) + 2 * sizeof(bool) + boxes.size() * sizeof(std::uint16_t);
    }
    void serialize(auto& ar, unsigned) {
        ar & width & finest & end & coupled & output & boxes;
    }
};

struct Reply {
    int steps = 0, cells = 0;
    std::vector<double> values;
    std::size_t bytes() const {
        return 2 * sizeof(int) + values.size() * sizeof(double);
    }
    void serialize(auto& ar, unsigned) {
        ar & steps & cells & values;
    }
};

// Keep patch sums in the same order for every ownership map, with or
// without a requested profile. Flux and momentum are identically zero.
struct Sums {
    double energy = 0, e2 = 0, f2 = 0;

    void add(double dx, double e, double a, double b, bool coupled, double ratio) {
        if (coupled) {
            energy += dx * (a + ratio * e);
        } else {
            energy += dx * e;
            e2 += dx * (a - e) * (a - e);
            f2 += dx * b * b;
        }
    }
};

// Exactly the order-one PnDG isotropic stage. With no spatial operator
// a cell can finish every implicit solve before moving to the next cell.
inline int exchange(double& e, double& gasEnergy, double end, double limit, double mu, double ratio) {
    std::array<double, 1> u{e}, rate{};
    std::array gas{0., 0., 0., heat};
    int steps = 0;
    for (double t = 0; t < end; ++steps) {
        double const dt = std::min(end - t, limit);
        if (!(t + dt > t) || steps == std::numeric_limits<int>::max()) {
            throw std::runtime_error("Monopole exchange clock stalled");
        }
        radiation::pnStage(u, rate, gas, 1., mu, {10, 40, 30}, gamma, dt, ratio);
        t += dt;
    }
    double const budget = heat + ratio * e;
    if (!(gas[3] > 0 && gas[0] == 0 && std::abs(gas[3] + ratio * u[0] - budget) <= 1.e-10 * budget)) {
        throw std::runtime_error("Invalid stationary monopole exchange");
    }
    gasEnergy = gas[3];
    e = u[0];
    return steps;
}

inline Reply solve(Job job) {
    auto const& options = getOptions();
    auto const boxes = amr::distributed::unpackLayout<1>(std::move(job.boxes), options.amr.levels);
    double const ratio = options.radiation.clightRsla;
    auto const c = getCodeConstants();
    double const mu = std::sqrt(std::sqrt(background / c.aR)) * c.kB / ((gamma - 1) * c.amu * heat);
    double const limit = .6 * (1. / (job.width * amr::refinementPower(job.finest))) * ratio / c.c;
    Reply reply;
    for (auto const& patch : boxes) reply.cells += patch.box.volume();
    auto& values = reply.values;
    values.reserve((job.coupled ? (job.output ? 2 : 1) : 3) *
        (job.output ? std::size_t(reply.cells) : boxes.size()));
    std::optional<Initial> initial;
    std::optional<GaussianPulse> reference;
    int previous = -1;
    for (auto const& [level, box] : boxes) {
        double const dx = 1. / (job.width * amr::refinementPower(level));
        if (previous != level) {
            initial.emplace(job.coupled, dx);
            if (!job.coupled) reference.emplace(job.end / ratio, dx);
            previous = level;
        }
        Sums sums;
        forEach(box, [&](auto const& i) {
            double const x = (i[0] + .5) * dx;
            double e = (*initial)(x);
            double a = 0, b = 0;
            if (job.coupled) {
                reply.steps = exchange(e, a, job.end, limit, mu, ratio);
            } else {
                // Pure isotropic scattering has no effect on the monopole.
                // Sample the P1 comparison only for reporting.
                reply.steps = 1;
                auto const ef = (*reference)(x);
                a = ef[0];
                b = ef[1];
            }
            if (!(e > 0 && std::isfinite(e) && std::isfinite(a) && std::isfinite(b))) {
                throw std::runtime_error("Invalid monopole profile");
            }
            if (job.output) {
                values.push_back(e);
                values.push_back(a);
                if (!job.coupled) values.push_back(b);
            } else {
                sums.add(dx, e, a, b, job.coupled, ratio);
            }
        });
        if (!job.output) {
            values.push_back(sums.energy);
            if (!job.coupled) {
                values.push_back(sums.e2);
                values.push_back(sums.f2);
            }
        }
    }
    return reply;
}

}    // namespace problems::monopole

HPX_PLAIN_ACTION(problems::monopole::solve, amrMonopole_action);

namespace problems::monopole {

// Every site gets only the boxes it owns. There are no interfaces or
// collectives, and no action to issue to an idle site.
template <class Action, class Task>
std::vector<Reply> launch(std::vector<Task> jobs, Reply (*local)(Task)) {
    std::vector<Reply> replies(jobs.size());
    std::vector<hpx::future<Reply>> pending(jobs.size() - 1);
    std::exception_ptr failure;
    try {
        if (jobs.size() > 1) {
            auto const& targets = amr::distributed::workerTargets();
            for (std::size_t site = 1; site < jobs.size(); ++site) {
                pending[site - 1] = hpx::async<Action>(targets.at(site), std::move(jobs[site]));
            }
        }
        replies[0] = local(std::move(jobs[0]));
    } catch (...) {
        failure = std::current_exception();
    }
    for (std::size_t i = 0; i < pending.size(); ++i) {
        if (!pending[i].valid()) continue;
        try {
            replies[i + 1] = pending[i].get();
        } catch (...) {
            if (!failure) failure = std::current_exception();
        }
    }
    if (failure) std::rethrow_exception(failure);
    return replies;
}

}    // namespace problems::monopole
