// Owner-local finite-volume transport for the two periodic Cartesian
// M1 setups. The base and refined patches use the native gray state order.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string_view>
#include <utility>
#include <vector>

#include "amr_distribution.hpp"
#include "amr_partition.hpp"
#include "volume_radiation.hpp"

namespace problems::volume::adaptive_m1 {

namespace d = amr::distributed;
using Layout = std::vector<amr::PatchBox<3>>;
using Layers = std::vector<std::vector<M1>>;
using Cell = amr::Cell;
using Region = amr::Region<3>;
constexpr int limit = 128;

struct Job {
    int width, block;
    bool front, tree;
    double threshold, ratio, end;
    int interval = 0;
    bool movie = false;

    void serialize(auto& ar, unsigned) {
        ar & width & block & front & tree & threshold & ratio & end & interval & movie;
    }

    std::string_view name() const { return front ? "radiation_front" : "gaussian_pulse"; }

    void check() const {
        if (width < 4 || width > limit / 2 || block < 2 || block % 2 || width % block || interval < 0 ||
            amr::refinementRatio() != 2 || !(threshold > 0 && std::isfinite(threshold)) ||
            !(ratio >= 1 && std::isfinite(ratio) && end > 0 && std::isfinite(end) && end / ratio > 0))
            throw std::invalid_argument("Invalid Cartesian M1 AMR configuration");
    }
};

// The two analytic profiles are planar. Tag both sides of each jump
// in the initial energy relative to its peak, across the whole y-z plane.
// The standard layout builder buffers and clusters these tiles.
inline Layout layout(Job const& job, Setup const& base) {
    int const n = job.width, b = job.block;
    std::vector<std::vector<Index>> tags(1);
    auto const energy = [&](int i) { return base.initial(i, 0, 0).radiation[0]; };
    double peak = 0;
    for (int i = 0; i < n; ++i) peak = std::max(peak, energy(i));
    if (!(peak > 0 && std::isfinite(peak))) throw std::runtime_error("Invalid Cartesian M1 peak");
    std::array<bool, limit / 2> marked{};
    double prior = energy(n - 1);
    for (int i = 0; i < n; ++i) {
        double const u = energy(i);
        if (std::abs(u - prior) / peak >= job.threshold) {
            marked[(i ? i - 1 : n - 1) / b] = true;
            marked[i / b] = true;
        }
        prior = u;
    }
    for (int i = 0; i < n; i += b)
        if (marked[i / b])
            for (int j = 0; j < n; j += b)
                for (int k = 0; k < n; k += b) tags[0].push_back({i, j, k});
    auto const mode = job.tree ? amr::LayoutMode::octree : amr::LayoutMode::patch;
    return amr::makeLayout<3>(n, std::move(tags), mode, b);
}

inline bool valid(M1 const& u) {
    return std::ranges::all_of(u, [](double a) { return std::isfinite(a); }) && admissible(u, false);
}

// Subtract the physical flux of each cell from its outward numerical
// flux. These physical terms cancel over the closed cell, including all
// four subfaces of a coarse face. Equal neighbors cancel exactly.
// Return whether the native admissible-donor optical correction applied.
inline bool glf(M1 const& a, M1 const& b, int axis, double tau, double left, double right,
    M1* outA, M1* outB) {
    if (a == b) return false;
    auto const fa = fluxes(a, false)[axis], fb = fluxes(b, false)[axis];
    M1 jump;
    for (int f = 0; f < 4; ++f) jump[f] = b[f] - a[f];
    bool thick = false;
    if (tau > 1 && jump[0] != 0) {
        bool const forward = jump[0] < 0;
        double const loss = std::abs(jump[0]) * (1 - 1 / (tau * tau));
        M1 donor = forward ? a : b;
        add(donor, forward ? 1. : -1., forward ? fa : fb);
        isotropic(donor, -loss);
        if (admissible(donor, false)) {
            jump[0] += forward ? loss : -loss;
            thick = true;
        }
    }
    for (int f = 0; f < 4; ++f) {
        double const delta = fa[f] - fb[f];
        if (outA) (*outA)[f] += (0.5 * left) * (delta + jump[f]);
        if (outB) (*outB)[f] += (0.5 * right) * (delta - jump[f]);
    }
    return thick;
}

struct Traffic {
    std::size_t remote = 0, mixed = 0, bytes = 0, packets = 0;
    std::size_t active = 0, corrected = 0, vetoes = 0;
};

class Grid {
    Job job_;
    Layout layout_;
    std::vector<amr::Interface> interfaces_;
    std::optional<d::Partition<3>> part_;
    Layers state_, trial_;
    double chi_ = 0, maxStep_ = 0, time_ = 0;
    long long steps_ = 0;
    Traffic stats_;

    void interior(int p, double lambda) {
        auto const& [level, box] = layout_[p];
        auto const stride = box.strides();
        double const tau = chi_ / (job_.width << level);
        auto const& data = state_[p];
        auto& next = trial_[p];
        next = data;
        forEach(box, [&](Index const& x) {
            auto const i = box.flatten(x);
            for (int axis = 0; axis < 3; ++axis) {
                if (x[axis] + 1 == box.upperBound(axis)) continue;
                auto const j = i + stride[axis];
                stats_.corrected += glf(data[i], data[j], axis, tau, lambda, lambda, &next[i], &next[j]);
            }
        });
    }

    bool accepted(std::array<double, 4> local) const {
        auto const b = part_ ? d::maximum(local) : local;
        return !b[0] && b[1] == -b[2];
    }

    void prepare(Setup const& base, bool distributed) {
        auto const& job = job_;
        auto const opacity = base.opacity(0);
        if (base.material != Material::none || base.radial || opacity.kappa != 0 ||
            opacity.scattering != opacity.chi || base.length != 1 || base.timeUnit != 1)
            throw std::invalid_argument("Expected periodic Cartesian M1 scattering or vacuum");
        chi_ = opacity.chi;
        layout_ = layout(job, base);
        amr::ExchangePlanD<3> plan(layout_, job.width, amr::validateLayout(layout_, job.width, 1), false);
        if (distributed)
            part_.emplace(layout_, plan, d::partition(layout_, 1, d::sites(), false, AmrPartition::level));
        interfaces_ = std::move(plan.interfaces);
        for (auto const& e : interfaces_) {
            if (owns(e.left.patch) == owns(e.right.patch)) continue;
            ++stats_.remote;
            stats_.mixed += e.half >= 0;
        }
        int finest = 0;
        state_.resize(layout_.size());
        trial_.resize(layout_.size());
        for (int p = 0; p < patches(); ++p) {
            auto const& [level, box] = layout_[p];
            finest = std::max(finest, level);
            if (!owns(p)) {
                state_[p].resize(part_->interfaceCount(p));
                continue;
            }
            state_[p].resize(box.volume());
            trial_[p].resize(box.volume());
        }
        int const n = job.width << finest;
        maxStep_ = Box({n, n, n}, {1, 1, 1}).step() / (1 / job.ratio);
    }

public:
    explicit Grid(Job job, bool serial = false) : job_(job) {
        bool const distributed = !serial && d::sites() > 1;
        std::optional<Setup> base, fine;
        bool bad = false;
        double energy = 0;
        try {
            job.check();
            base.emplace(job.name(), 1, job.width);
            fine.emplace(job.name(), 1, 2 * job.width);
            // In the front problem this is the hot energy in local code units.
            energy = base->initial(job.width / 2, 0, 0).radiation[0];
            prepare(*base, distributed);
        } catch (...) {
            if (!distributed) throw;
            bad = true;
        }
        if (distributed) {
            // Exact integer keys for shape and output cadence. Vote even
            // when local shape or opacity validation failed before partition.
            double const shape = 128. * job.width + job.block;
            double const cadence = 8. * job.interval + 4 * job.movie + 2 * job.tree + job.front;
            std::array<double, 4> const settings{shape, cadence, job.threshold, job.ratio};
            bad |= settings != d::maximum(settings);
            auto const agree = d::maximum({double(bad), job.end, -job.end, energy});
            bad = agree[0] || agree[1] != -agree[2] || agree[3] != energy;
            if (d::maximum({double(bad), 0, 0, 0})[0])
                throw std::invalid_argument("Inconsistent Cartesian M1 setup");
        }
        initialize([&](int l, Index const& x) {
            auto const s = (l ? *fine : *base).initial(x[0], x[1], x[2]);
            M1 u;
            std::copy_n(s.radiation.begin(), 4, u.begin());
            return u;
        });
    }

    int patches() const { return int(layout_.size()); }
    bool owns(int p) const { return !part_ || part_->owns(p); }
    std::size_t owner(int p) const { return part_ ? part_->owner(p) : 0; }
    Layout const& mesh() const { return layout_; }
    Job const& job() const { return job_; }
    Traffic const& traffic() const { return stats_; }
    double time() const { return time_; }
    long long steps() const { return steps_; }
    double maxStep() const { return maxStep_; }

    M1 const& sample(int p, Index const& x) const {
        if (!owns(p)) throw std::logic_error("Cannot sample a nonlocal patch");
        return state_[p][layout_[p].box.flatten(x)];
    }

    void visit(auto const& fn) const {
        for (int p = 0; p < patches(); ++p) {
            if (!owns(p)) continue;
            auto const& [level, box] = layout_[p];
            forEach(box, [&](Index const& x) { fn(p, level, x, state_[p][box.flatten(x)]); });
        }
    }

    // Used also to test all axes with nonplanar perturbations. Bad input
    // on one owner leaves every accepted field unchanged.
    void initialize(auto const& profile) {
        bool bad = steps_ != 0;
        try {
            for (int p = 0; p < patches(); ++p) {
                if (!owns(p)) continue;
                auto const& [level, box] = layout_[p];
                forEach(box, [&](Index const& x) {
                    auto const u = profile(level, x);
                    bad |= !valid(u);
                    trial_[p][box.flatten(x)] = u;
                });
            }
        } catch (...) {
            bad = true;
        }
        if (!accepted({double(bad), 0, 0, 0}))
            throw std::invalid_argument("Invalid Cartesian M1 initial state");
        for (int p = 0; p < patches(); ++p)
            if (owns(p)) state_[p].swap(trial_[p]);
    }

    bool step(double dt, bool veto = false) {
        if (!accepted({double(!(dt > 0 && dt <= maxStep_ && dt / job_.ratio > 0 &&
                time_ + dt > time_ && std::isfinite(time_ + dt)) ||
                steps_ == std::numeric_limits<long long>::max()), dt, -dt, 0}))
            throw std::invalid_argument("Invalid Cartesian M1 step");

        double const h[] = {1. / job_.width, 0.5 / job_.width};
        double const lambda[] = {dt / (job_.ratio * h[0]), dt / (job_.ratio * h[1])};
        auto const work = [&] {
            for (int p = 0; p < patches(); ++p)
                if (owns(p)) interior(p, lambda[layout_[p].level]);
        };
        if (part_) {
            d::InteriorWork const overlap(work);
            // Partition checks packet sizes after exchange. If unpacking
            // fails, join the same vote as peers with completed trial fields.
            try {
                part_->halos<d::HaloStencil::interfaces>(0, layout_, 4, 0,
                    [&](Cell c, bool, auto const& transfer) {
                        for (auto& value : state_[c.patch][c.index]) transfer(value);
                    }, &overlap);
                for (int p = 0; p < patches(); ++p)
                    if (!owns(p))
                        for (auto const& u : state_[p]) veto |= !valid(u);
            } catch (std::exception const&) {
                veto = true;
            }
            stats_.bytes = part_->bytes;
            stats_.packets = part_->packets;
        } else work();

        if (!veto) for (auto const& e : interfaces_) {
            auto const [p, i] = e.left;
            auto const [q, j] = e.right;
            int const l = layout_[p].level, r = layout_[q].level;
            double const tau = 0.5 * (h[l] + h[r]) * chi_;
            if (e.half >= 0 && owns(p) != owns(q) && state_[p][i] != state_[q][j]) ++stats_.active;
            bool const applied = glf(state_[p][i], state_[q][j], e.axis, tau,
                lambda[l] * (l < r ? 0.25 : 1.), lambda[r] * (r < l ? 0.25 : 1.),
                owns(p) ? &trial_[p][i] : nullptr, owns(q) ? &trial_[q][j] : nullptr);
            stats_.corrected += applied && owns(p);
        }
        for (int p = 0; p < patches(); ++p) {
            if (!owns(p)) continue;
            for (auto& u : trial_[p]) {
                plane::scatter(u, dt * chi_ / job_.ratio);
                veto |= !valid(u);
            }
        }
        if (!accepted({double(veto), 0, 0, 0})) {
            ++stats_.vetoes;
            return false;
        }
        for (int p = 0; p < patches(); ++p)
            if (owns(p)) state_[p].swap(trial_[p]);
        time_ += dt;
        ++steps_;
        return true;
    }
};

}    // namespace problems::volume::adaptive_m1
