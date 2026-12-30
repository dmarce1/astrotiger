// Synchronous, owner-local Cartesian FV1 radiation hydrodynamics. Reuse the
// native shell laws, the sphere angular closure and the material GLF flux.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

#include "amr_fv_shocks.hpp"
#include "amr_volume_shell_physics.hpp"
#include "amr_volume_sphere.hpp"

namespace problems::volume::shell {

namespace d = amr::distributed;
namespace m = adaptive_m1;
using m::Cell;
using m::Layout;
using m::Region;

struct Job {
    int width, block;
    bool tree, dust;
    double threshold, ratio, end;
    int interval;
    bool movie, full;

    void serialize(auto &ar, unsigned) {
        ar & width & block & tree & dust & threshold & ratio & end & interval & movie & full;
    }

    std::string_view name() const { return dust ? "dusty_shell" : "radiating_blast"; }

    void check() const {
        m::Job{width, block, false, tree, threshold, ratio, end, interval}.check();
        if (movie && full)
            throw std::invalid_argument("Conflicting Cartesian shell output modes");
    }
};

// As in the point-source problem, tag tiles touching the source at the
// origin. Patch layout joins equal-level runs in x. Keep the transverse
// fine children separate so that each base cell still has a single owner.
inline Layout mesh(Job const &job) {
    int const n = job.width, b = job.block;
    auto const central = [=](int i) { return i <= n / 2 && i + b >= n / 2; };
    Layout result;
    for (int z = 0; z < n; z += b) {
        for (int y = 0; y < n; y += b) {
            bool const column = job.threshold <= 1 && central(y) && central(z);
            for (int x = 0; x < n;) {
                bool const fine = column && central(x);
                int end = x + b;
                if (!job.tree)
                    while (end < n && (column && central(end)) == fine) end += b;
                if (!fine) {
                    result.push_back({0, Region({x, y, z}, {end, y + b, z + b})});
                } else {
                    int const length = job.tree ? b : 2 * (end - x);
                    for (int k : {2 * z, 2 * z + b})
                        for (int j : {2 * y, 2 * y + b})
                            for (int i = 2 * x; i < 2 * end; i += length)
                                result.push_back({1, Region({i, j, k}, {i + length, j + b, k + b})});
                }
                x = end;
            }
        }
    }
    return result;
}

// Base-cell density sums, in code units. Each of the six faces carries
// signed inward gas energy, reduced-speed weighted radiation and gas mass.
enum Account { initialEnergy, initialMass, emission, floorMass, floorHeat, boundary };
using Budget = std::array<long double, boundary + 6 * 3>;

template <class U>
struct Leaf {
    U u;
    Gas gas;
};

// Keep the native divisions, including non-power-of-two light speeds.
struct Scale {
    double gas, radiation;

    Scale quarter() const { return {.25 * gas, .25 * radiation}; }
};

template <class U>
class Grid {
    static constexpr int order = m::momentOrder<U>;
    [[no_unique_address]] std::conditional_t<order == 1, m::FirstMoment, sphere::Closure<U>> closure_;
    Job job_;
    Physics<U> physics_;
    Layout layout_;
    std::optional<d::Partition<3>> part_;
    std::vector<amr::Interface> faces_;
    std::vector<int> offsets_;
    std::vector<Leaf<U>> state_, trial_;
    amr::PatchShocks<3> shocks_;
    std::vector<double> power_;
    Budget budget_{};
    m::Traffic traffic_;
    double h_, cfl_, speed_, time_ = 0;
    long long steps_ = 0;

    int key(Cell c) const { return offsets_[c.patch] + c.index; }

    void prepare() {
        amr::Topology<3> const physical{{true, true, true}};
        amr::ExchangePlanD<3> plan(layout_, job_.width,
            amr::validateLayout(layout_, job_.width, 1, physical), false);
        if (d::sites() > 1)
            part_.emplace(layout_, plan, d::partition(layout_, 1, d::sites(), false, AmrPartition::level));
        faces_ = std::move(plan.interfaces);
        for (auto const &e : faces_) {
            if (owns(e.left.patch) == owns(e.right.patch)) continue;
            ++traffic_.remote;
            traffic_.mixed += e.half >= 0;
        }

        // Owned cells first, followed by deduplicated interface donors.
        // Only owned cells need a trial field and a local source.
        offsets_.resize(layout_.size());
        int count = 0, finest = 0;
        for (int p = 0; p < patches(); ++p) {
            finest = std::max(finest, layout_[p].level);
            if (owns(p)) {
                offsets_[p] = count;
                count += layout_[p].box.volume();
            }
        }
        trial_.resize(count);
        if (job_.dust) power_.resize(count);
        for (int p = 0; p < patches(); ++p)
            if (!owns(p)) {
                offsets_[p] = count;
                count += part_->interfaceCount(p);
            }
        state_.resize(count);
        if constexpr (order > 1) closure_.tensor.resize(count);
        double const length = setup().length;
        int const n = job_.width << finest;
        h_ = length / job_.width;
        cfl_ = Box({n, n, n}, {length, length, length}).step();
    }

    // As in adaptive_m1::MovingGas, subtract the physical flux from
    // the Riemann flux. This leaves equal states unchanged even at a cut.
    bool face(int i, int j, int axis, double spacing, Scale left, Scale right) {
        auto const &a = state_[i];
        auto const &b = state_[j];
        if (a.gas != b.gas) {
            auto const flux = solveRiemannProblem(a.gas, b.gas, axis, shocks_.face(i, j, axis));
            if (left.gas) {
                auto const f = a.gas.flux(axis);
                for (int k = 0; k < Gas::kFields; ++k)
                    trial_[i].gas[k] -= left.gas * (flux[k] - f[k]);
            }
            if (right.gas) {
                auto const f = b.gas.flux(axis);
                for (int k = 0; k < Gas::kFields; ++k)
                    trial_[j].gas[k] += right.gas * (flux[k] - f[k]);
            }
        }
        double const tau = spacing * std::min(setup().opacity(a.gas[3]).chi, setup().opacity(b.gas[3]).chi);
        return m::glf(a.u, b.u, axis, tau, left.radiation, right.radiation,
            left.gas ? &trial_[i].u : nullptr, right.gas ? &trial_[j].u : nullptr, closure_, i, j, false);
    }

    void interior(int p, Scale step, Budget &delta, std::size_t &corrected) {
        auto const &[level, box] = layout_[p];
        auto const stride = box.strides();
        double const h = h_ / (1 << level);
        forEach(box, [&](Index const &x) {
            int const i = offsets_[p] + box.flatten(x);
            for (int a = 0; a < 3; ++a)
                if (x[a] + 1 < box.upperBound(a))
                    corrected += face(i, i + stride[a], a, h, step, step);
        });
        // A boundary leaf covers 1/4 of a base face at level one.
        // R multiplying radiation energy cancels the transport 1/R.
        double const weight = step.gas / (1 << (3 * level));
        for (int a = 0; a < 3; ++a) {
            for (int sign : {-1, 1}) {
                int const edge = sign < 0 ? 0 : (job_.width << level) - 1;
                if (edge < box.lowerBound(a) || edge >= box.upperBound(a)) continue;
                int const at = boundary + 3 * (2 * a + (sign > 0));
                forEach(box.slice(a, edge), [&](Index const &x) {
                    int const i = offsets_[p] + box.flatten(x);
                    auto const &[u, g] = state_[i];
                    auto const f = closure_.flux(u, a, i);
                    auto const out = physics_.radiationFace(u, f, a, sign);
                    auto const gas = physics_.gasFace(g, a, sign);
                    auto const local = g.flux(a);
                    for (std::size_t k = 0; k < u.size(); ++k)
                        trial_[i].u[k] += step.radiation * (sign * f[k] - out[k]);
                    for (int k = 0; k < Gas::kFields; ++k)
                        trial_[i].gas[k] += step.gas * (sign * local[k] - gas[k]);
                    delta[at] -= weight * gas[4];
                    delta[at + 1] -= weight * out[0];
                    delta[at + 2] -= weight * gas[3];
                });
            }
        }
    }

    // The material exchange can amplify a last-bit change in the incident
    // energy when the gas is near its floor. On an unrefined mesh preserve
    // the x-fast donor order of transport() and advanceGas(), independently
    // of the patch traversal and ownership. Each pass visits disjoint targets.
    void uniformFaces(int axis, int sign, auto const &receive) {
        for (int p = 0; p < patches(); ++p) {
            if (!owns(p)) continue;
            auto const &box = layout_[p].box;
            int const stride = int(box.strides()[axis]);
            forEach(box, [&](Index const &x) {
                if (x[axis] + 1 == box.upperBound(axis)) return;
                int const i = offsets_[p] + box.flatten(x);
                if (sign > 0) receive(i, i + stride);
                else receive(i + stride, i);
            });
        }
        for (auto const &e : faces_) {
            if (e.axis != axis) continue;
            Cell const from = sign > 0 ? e.left : e.right;
            Cell const to = sign > 0 ? e.right : e.left;
            if (owns(to.patch)) receive(key(from), key(to));
        }
    }

    // Apply the native thick donor test to the same directed half-state
    // in the sending and receiving passes. No face or flux array is needed.
    double loss(int i, int j, int sign, U const &f) const {
        auto const &a = state_[i];
        auto const &b = state_[j];
        if (a.u[0] <= b.u[0]) return 0.;
        double const tau = h_ * std::min(setup().opacity(a.gas[3]).chi, setup().opacity(b.gas[3]).chi);
        if (tau <= 1) return 0.;
        double const amount = (a.u[0] - b.u[0]) * (1 - 1 / (tau * tau));
        U donor = a.u;
        add(donor, sign, f);
        isotropic(donor, -amount);
        return admissible(donor, false) ? amount : 0.;
    }

    void uniform(Scale step, Budget &delta, std::size_t &corrected) {
        double const lambda = step.radiation;
        double const center = 1 - lambda - lambda - lambda;
        for (std::size_t i = 0; i < trial_.size(); ++i) {
            trial_[i].gas = state_[i].gas;
            for (std::size_t k = 0; k < state_[i].u.size(); ++k)
                trial_[i].u[k] = center * state_[i].u[k];
        }
        auto const incoming = [&](int axis, int sign) {
            uniformFaces(axis, sign, [&](int j, int i) {
                auto const &donor = state_[j];
                auto const f = closure_.flux(donor.u, axis, j);
                add(trial_[i].u, .5 * lambda, donor.u);
                add(trial_[i].u, .5 * sign * lambda, f);
                double const removed = loss(j, i, sign, f);
                if (removed) isotropic(trial_[i].u, -.5 * lambda * removed);
                if (sign > 0)
                    add(trial_[i].gas, step.gas,
                        solveRiemannProblem(donor.gas, state_[i].gas, axis, shocks_.face(j, i, axis)));
            });
        };
        // Earlier donors are z-, y-, x-. The local row follows, then
        // later donors x+, y+, z+. Interior and halo donors are equivalent.
        for (int a = 2; a >= 0; --a) incoming(a, 1);
        for (int a = 0; a < 3; ++a) {
            auto const wall = [&](int sign, auto const &visit) {
                int const edge = sign < 0 ? 0 : job_.width - 1;
                int const at = boundary + 3 * (2 * a + (sign > 0));
                for (int p = 0; p < patches(); ++p) {
                    if (!owns(p)) continue;
                    auto const &box = layout_[p].box;
                    if (edge < box.lowerBound(a) || edge >= box.upperBound(a)) continue;
                    forEach(box.slice(a, edge), [&](Index const &x) {
                        visit(offsets_[p] + int(box.flatten(x)), at);
                    });
                }
            };
            for (int sign : {-1, 1}) {
                uniformFaces(a, -sign, [&](int j, int i) {
                    auto const &u = state_[i].u;
                    if (u[0] > state_[j].u[0]) {
                        double const removed = loss(i, j, sign, closure_.flux(u, a, i));
                        if (removed) {
                            isotropic(trial_[i].u, .5 * lambda * removed);
                            ++corrected;
                        }
                    }
                    if (sign > 0)
                        add(trial_[i].gas, -step.gas,
                            solveRiemannProblem(state_[i].gas, state_[j].gas, a, shocks_.face(i, j, a)));
                });
                wall(sign, [&](int i, int at) {
                    auto const &u = state_[i].u;
                    auto const f = closure_.flux(u, a, i);
                    auto const out = physics_.radiationFace(u, f, a, sign);
                    add(trial_[i].u, .5 * lambda, u);
                    add(trial_[i].u, .5 * sign * lambda, f);
                    add(trial_[i].u, -lambda, out);
                    delta[at + 1] -= step.gas * out[0];
                });
            }
            // advanceGas applies even the low wall after the positive
            // HLLC face on this axis, unlike the radiation packet order.
            for (int sign : {-1, 1})
                wall(sign, [&](int i, int at) {
                    auto const gas = physics_.gasFace(state_[i].gas, a, sign);
                    add(trial_[i].gas, -step.gas, gas);
                    delta[at] -= step.gas * gas[4];
                    delta[at + 2] -= step.gas * gas[3];
                });
        }
        for (int a = 0; a < 3; ++a) incoming(a, -1);
    }

public:
    explicit Grid(Job const &job)
      : job_(job)
      , physics_(job.name(), job.width, job.ratio)
      , layout_(mesh(job))
      , speed_(1 / job.ratio) {
        prepare();
        if (!(stop() > 0 && std::isfinite(stop())))
            throw std::invalid_argument("Invalid Cartesian shell end time");
        for (int p = 0; p < patches(); ++p) {
            if (!owns(p)) continue;
            auto const &[level, box] = layout_[p];
            double const weight = level ? .125 : 1.;
            forEach(box, [&](Index const &x) {
                int const i = offsets_[p] + box.flatten(x);
                auto &[u, g] = state_[i];
                double const source = physics_.initial(x, level, u, g);
                if (job.dust) power_[i] = source;
                budget_[initialEnergy] += weight * (g[4] + job.ratio * u[0]);
                budget_[initialMass] += weight * g[3];
                speed_ = std::max(speed_, physics_.speed(g));
            });
        }
    }

    Job const &job() const { return job_; }
    Setup const &setup() const { return physics_.setup(0); }
    int patches() const { return int(layout_.size()); }
    Layout const &layout() const { return layout_; }
    bool owns(int p) const { return !part_ || part_->owns(p); }
    std::size_t owner(int p) const { return part_ ? part_->owner(p) : 0; }
    m::Traffic const &traffic() const { return traffic_; }
    Budget const &budget() const { return budget_; }
    std::size_t resident() const { return trial_.size(); }
    std::size_t ghosts() const { return state_.size() - trial_.size(); }
    double time() const { return time_; }
    double stop() const { return job_.end * setup().timeUnit; }
    long long steps() const { return steps_; }
    Leaf<U> const &sample(int p, Index const &x) const {
        return state_[offsets_[p] + layout_[p].box.flatten(x)];
    }

    // The initial CFL reduction doubles as a setup vote. Use the very
    // same collective for a peer whose local initialization threw.
    static void initialize(std::optional<Grid> &grid, Job const &job) {
        try {
            grid.emplace(job);
        } catch (...) {
            if (d::sites() == 1) throw;
        }
        if (d::sites() > 1) {
            auto const vote = d::maximum({double(!grid), grid ? grid->speed_ : 0., 0, 0});
            if (vote[0]) throw std::runtime_error("Cartesian shell initialization failed");
            grid->speed_ = vote[1];
        }
    }

    // A failed exchange, local closure or material solve discards the
    // complete trial, including its CFL, face balances and source terms.
    void step() {
        double const dt = std::min(stop() - time_, cfl_ / speed_);
        if (!(dt > 0 && time_ + dt > time_ && dt / job_.ratio > 0) ||
            steps_ == std::numeric_limits<long long>::max())
            throw std::runtime_error("Cartesian shell timestep stalled");

        Budget delta{};
        double speed = 1 / job_.ratio;
        std::size_t active = 0, corrected = 0;
        bool veto = false;
        auto const index = [&](Cell c) { return key(c); };
        auto const read = [&](Cell c) -> Gas const & { return state_[key(c)].gas; };
        auto const scan = [&] {
            shocks_.interiors(state_.size(), layout_, part_ ? &*part_ : nullptr, index, read);
        };
        try {
            if (part_) {
                d::InteriorWork const overlap(scan);
                part_->halos<d::HaloStencil::interfaces>(0, layout_, U{}.size() + Gas::kFields, 0,
                    [&](Cell c, bool, auto const &transfer) {
                        auto &[u, g] = state_[key(c)];
                        for (double &value : u) transfer(value);
                        for (double &value : g) transfer(value);
                    }, &overlap);
            } else scan();
        } catch (std::exception const &) {
            if (!part_) throw;
            veto = true;
        }
        try {
            shocks_.interfaces(faces_, part_ ? &*part_ : nullptr, index, read, veto);
            if (veto) throw std::runtime_error("Rejected Cartesian shell halo");
            if constexpr (order > 1)
                for (int i = 0; i < int(state_.size()); ++i) closure_.close(i, state_[i].u);

            double const h[] = {h_, .5 * h_};
            Scale const scales[] = {{dt / h[0], dt / (job_.ratio * h[0])},
                {dt / h[1], dt / (job_.ratio * h[1])}};
            if (job_.threshold > 1) {
                uniform(scales[0], delta, corrected);
            } else {
                std::copy_n(state_.begin(), trial_.size(), trial_.begin());
                for (int p = 0; p < patches(); ++p)
                    if (owns(p)) interior(p, scales[layout_[p].level], delta, corrected);

                for (auto const &e : faces_) {
                    int const p = e.left.patch, q = e.right.patch;
                    int const i = key(e.left), j = key(e.right);
                    int const l = layout_[p].level, r = layout_[q].level;
                    if (l != r && owns(p) != owns(q) &&
                        (state_[i].u != state_[j].u || state_[i].gas != state_[j].gas))
                        ++active;
                    // Both owners solve the same oriented subface. Its area
                    // is a quarter of the coarse face and the entire fine face.
                    bool const applied = face(i, j, e.axis, .5 * (h[l] + h[r]),
                        owns(p) ? (l < r ? scales[l].quarter() : scales[l]) : Scale{},
                        owns(q) ? (r < l ? scales[r].quarter() : scales[r]) : Scale{});
                    corrected += applied && owns(p);
                }
            }

            auto const stage = physics_.stage(dt);
            for (int p = 0; p < patches(); ++p) {
                if (!owns(p)) continue;
                auto const &[level, box] = layout_[p];
                double const weight = level ? .125 : 1.;
                int const end = offsets_[p] + box.volume();
                for (int i = offsets_[p]; i < end; ++i) {
                    auto &[u, g] = trial_[i];
                    auto const added = physics_.apply(u, g, job_.dust ? power_[i] : 0., time_, stage);
                    for (int k = 0; k < 3; ++k) delta[emission + k] += weight * added[k];
                    if (!(g[3] > 0 && g[5] > 0 && g.energyResidual(1 / g[3]) > 0 && admissible(u, false)))
                        throw std::runtime_error("Nonphysical Cartesian shell trial");
                    speed = std::max(speed, physics_.speed(g));
                }
            }
        } catch (std::exception const &) {
            if (!part_) throw;
            veto = true;
        }
        if (part_) {
            auto const vote = d::maximum({double(veto), speed, 0, 0});
            if (vote[0]) throw std::runtime_error("Rejected Cartesian shell step");
            speed = vote[1];
            traffic_.bytes = part_->bytes;
            traffic_.packets = part_->packets;
        }
        std::copy(trial_.begin(), trial_.end(), state_.begin());
        for (std::size_t i = 0; i < delta.size(); ++i) budget_[i] += delta[i];
        traffic_.active += active;
        traffic_.corrected += corrected;
        speed_ = speed;
        time_ += dt;
        ++steps_;
    }
};

}    // namespace problems::volume::shell
