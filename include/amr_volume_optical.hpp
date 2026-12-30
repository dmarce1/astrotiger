// Synchronized FV1 transport on the rectangular Cartesian beam and shadow domains.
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

#include "amr_volume_optics.hpp"
#include "amr_volume_sphere.hpp"

namespace problems::volume::optical {

namespace d = amr::distributed;
namespace m = adaptive_m1;
using m::Cell;
using m::Layout;
using m::Region;

enum class Case { crossing, single, pair };

struct Job {
    int width, block;
    bool tree, one;
    double threshold, ratio, end;
    int interval;
    bool movie, full;
    Case problem;

    void serialize(auto& ar, unsigned) {
        ar & width & block & tree & one & threshold & ratio & end & interval & movie & full & problem;
    }

    bool crossing() const { return problem == Case::crossing; }
    std::string_view name() const {
        return crossing() ? "crossing_beams" : problem == Case::single ? "single_shadow" : "double_shadow";
    }
    std::string_view mode() const { return one ? "one_beam" : ""; }
    double stop() const { return end / ratio; }

    void check(int order) const {
        m::Job{width, block, false, tree, threshold, ratio, end, interval}.check();
        if (order < 1 || order > 4 || problem < Case::crossing || problem > Case::pair ||
            (problem == Case::single && order > 3) || (one && !crossing()) ||
            (!crossing() && ((3 * width + 2) / 5) % block) || (movie && full) ||
            !std::isfinite(stop() * ratio))
            throw std::invalid_argument("Invalid rectangular Cartesian optical AMR setup");
    }
};

// The tags are binary. Follow each enabled inlet and refine the axial
// column through the obscuring cloud. The rectangular patch layout joins
// runs along the direction of illumination. The octree keeps B^3 leaves.
inline Layout mesh(Job const& job, Index n) {
    int const b = job.block;
    int const axis = job.crossing() ? 1 : 0;
    int const across = 1 - axis;
    auto const tagged = [&](Index const& lo) {
        if (job.threshold > 1 || lo[2] / b != (n[2] / 2) / b) return false;
        if (!job.crossing()) return lo[1] / b == (n[1] / 2) / b;
        return lo[1] == 0 && (lo[0] / b == (n[0] / 4) / b ||
            (!job.one && lo[0] / b == (3 * n[0] / 4) / b));
    };
    Layout layout;
    Index lo{};
    for (lo[2] = 0; lo[2] < n[2]; lo[2] += b) {
        for (lo[across] = 0; lo[across] < n[across]; lo[across] += b) {
            lo[axis] = 0;
            while (lo[axis] < n[axis]) {
                bool const fine = tagged(lo);
                auto next = lo;
                next[axis] += b;
                if (!job.tree)
                    while (next[axis] < n[axis] && tagged(next) == fine) next[axis] += b;
                Index hi = next;
                hi[across] += b;
                hi[2] += b;
                if (!fine) {
                    layout.push_back({0, Region(lo, hi)});
                } else {
                    // Keep the transverse child blocks separate for level
                    // partitioning even if only one aperture is illuminated.
                    for (int child = 0; child < (job.tree ? 8 : 4); ++child) {
                        Index first{}, last{};
                        first[across] = 2 * lo[across] + (child & 1) * b;
                        first[2] = 2 * lo[2] + (child & 2) / 2 * b;
                        first[axis] = 2 * lo[axis] + (child / 4) * b;
                        for (int a = 0; a < 3; ++a) last[a] = first[a] + b;
                        if (!job.tree) last[axis] = 2 * hi[axis];
                        layout.push_back({1, Region(first, last)});
                    }
                }
                lo = next;
            }
        }
    }
    return layout;
}

// Same positive-face convention as ExchangePlanD, with independent
// periods in each direction. A coarse face touches four fine cells.
inline amr::ExchangePlanD<3> interfaces(Layout const& layout, Index n, std::array<bool, 3> periodic) {
    std::vector<Region> bounds;
    bounds.reserve(layout.size());
    for (auto const& [l, box] : layout) bounds.push_back(l ? box : amr::refine(box));
    amr::LayoutIndex<3> const index(bounds, 1);
    amr::ExchangePlanD<3> plan;
    for (int p = 0; p < int(layout.size()); ++p) {
        auto const& [l, box] = layout[p];
        for (int a = 0; a < 3; ++a) {
            int const edge = box.upperBound(a);
            bool const wrap = edge == (n[a] << l);
            if (wrap && !periodic[a]) continue;
            int const t = (a + 1) % 3, u = (a + 2) % 3;
            forEach(box.slice(a, edge - 1), [&](Index x) {
                Cell const left{p, int(box.flatten(x))};
                x[a] = wrap ? 0 : edge;
                int const q = index.locate(layout, l, x);
                auto const& [r, other] = layout[q];
                if (l < r) {
                    for (int k = 0; k < 4; ++k) {
                        Index y{2 * x[0], 2 * x[1], 2 * x[2]};
                        y[t] += k & 1;
                        y[u] += k >> 1;
                        // Even child patch bounds keep the quartet together.
                        plan.interfaces.push_back({left, {q, int(other.flatten(y))}, a, k});
                    }
                } else {
                    int const k = l == r ? -1 : (x[t] & 1) + 2 * (x[u] & 1);
                    if (l > r) for (int& coordinate : x) coordinate /= 2;
                    plan.interfaces.push_back({left, {q, int(other.flatten(x))}, a, k});
                }
            });
        }
    }
    return plan;
}

// M1 can develop a transverse flux. For M2 and higher, native align()
// explicitly restores the two-ray subspace after each accepted step.
// Omit only moments it sets identically to zero, never recompute weights.
template <class U>
inline constexpr auto fields = [] {
    if constexpr (m::momentOrder<U> == 1) return std::array{0, 1, 2, 3};
    else if constexpr (m::momentOrder<U> == 2) return std::array{0, 1, 2, 4, 5, 7};
    else if constexpr (m::momentOrder<U> == 3) return std::array{0, 1, 2, 4, 5, 7, 9, 10, 12, 14};
    else return std::array{0, 1, 2, 4, 5, 7, 9, 10, 12, 14, 16, 17, 19, 21, 23};
}();

using Budget = std::array<long double, 6>; // Signed x-/x+/y-/y+, absorption and underflow.

template <class U>
class Grid {
    static constexpr int order = m::momentOrder<U>;
    [[no_unique_address]] std::conditional_t<order == 1, m::FirstMoment, sphere::Closure<U>> closure_;
    Job job_;
    AmrOptics<U> optics_;
    Layout layout_;
    std::optional<d::Partition<3>> part_;
    std::vector<amr::Interface> faces_;
    std::vector<int> offsets_;
    std::vector<U> state_, trial_;
    std::vector<double> opacity_;
    m::Traffic stats_;
    Budget budget_{};
    double time_ = 0;
    long long steps_ = 0;

    int key(Cell c) const { return offsets_[c.patch] + c.index; }

    void prepare() {
        auto plan = interfaces(layout_, optics_.box.n, optics_.periodic);
        if (d::sites() > 1) {
            // Use the level-separated Morton partition when both levels
            // have enough leaves. The constant weight on each level
            // cancels in the cuts. Time stepping is always synchronous.
            auto const fine = std::size_t(std::count_if(layout_.begin(), layout_.end(),
                [](auto const& p) { return p.level == 1; }));
            bool const separate = std::min(fine, layout_.size() - fine) >= d::sites();
            part_.emplace(layout_, plan, d::partition(layout_, 1, d::sites(), separate, AmrPartition::level));
        }
        faces_ = std::move(plan.interfaces);
        for (auto const& f : faces_)
            if (owns(f.left.patch) != owns(f.right.patch)) {
                ++stats_.remote;
                stats_.mixed += f.half >= 0;
            }
        offsets_.resize(layout_.size());
        int count = 0;
        for (int p = 0; p < patches(); ++p)
            if (owns(p)) {
                offsets_[p] = count;
                count += layout_[p].box.volume();
            }
        trial_.resize(count);
        if (!job_.crossing()) {
            opacity_.resize(count);
            for (int p = 0; p < patches(); ++p)
                if (owns(p)) {
                    auto const& [l, box] = layout_[p];
                    forEach(box, [&](Index const& x) {
                        opacity_[offsets_[p] + box.flatten(x)] = optics_.opacity(x, l);
                    });
                }
        }
        for (int p = 0; p < patches(); ++p)
            if (!owns(p)) {
                offsets_[p] = count;
                count += part_->interfaceCount(p);
            }
        state_.resize(count);
        if constexpr (order > 1) closure_.tensor.resize(count);
    }

    void face(int i, int j, int a, double left, double right) {
        // Native opticalRun applies opacity only in its source step.
        m::glf(state_[i], state_[j], a, 0., left, right,
            left ? &trial_[i] : nullptr, right ? &trial_[j] : nullptr, closure_, i, j, false);
    }

    void interior(int p, Point const& lambda, double dt, Budget& delta) {
        auto const& [l, box] = layout_[p];
        auto const stride = box.strides();
        forEach(box, [&](Index const& x) {
            int const i = offsets_[p] + box.flatten(x);
            for (int a = 0; a < 3; ++a)
                if (x[a] + 1 < box.upperBound(a))
                    face(i, i + stride[a], a, lambda[a], lambda[a]);
        });
        for (int a = 0; a < 2; ++a) {
            if (optics_.periodic[a]) continue;
            auto const& h = optics_.box.h;
            double const area = h[1 - a] * h[2] / (1 << (2 * l));
            for (int sign : {-1, 1}) {
                int const edge = sign < 0 ? 0 : (optics_.box.n[a] << l) - 1;
                if (edge < box.lowerBound(a) || edge >= box.upperBound(a)) continue;
                forEach(box.slice(a, edge), [&](Index const& x) {
                    int const i = offsets_[p] + box.flatten(x);
                    auto const& u = state_[i];
                    auto const f = closure_.flux(u, a, i);
                    auto const outward = optics_.face(x, l, a, sign, u, f);
                    for (std::size_t k = 0; k < u.size(); ++k)
                        trial_[i][k] += lambda[a] * (sign * f[k] - outward[k]);
                    delta[2 * a + (sign > 0)] -= dt * area * outward[0];
                });
            }
        }
    }

public:
    explicit Grid(Job const& job)
      : job_(job)
      , optics_(job.name(), job.mode(), job.width)
      , layout_(mesh(job, optics_.box.n)) {
        prepare();
    }

    Job const& job() const { return job_; }
    Box const& base() const { return optics_.box; }
    int patches() const { return int(layout_.size()); }
    Layout const& layout() const { return layout_; }
    bool owns(int p) const { return !part_ || part_->owns(p); }
    std::size_t owner(int p) const { return part_ ? part_->owner(p) : 0; }
    m::Traffic const& traffic() const { return stats_; }
    Budget const& budget() const { return budget_; }
    double maxStep() const { return base().step() / (job_.threshold <= 1 ? 2 : 1); }
    double time() const { return time_; }
    long long steps() const { return steps_; }
    U const& sample(int p, Index const& x) const {
        return state_[offsets_[p] + layout_[p].box.flatten(x)];
    }

    void step(double tick) {
        auto const& h = base().h;
        double const dt = tick * job_.ratio;
        if (!(tick > 0 && time_ + tick > time_ && std::isfinite(dt)) ||
            steps_ == std::numeric_limits<long long>::max())
            throw std::runtime_error("Optical timestep stalled");
        Budget delta{};
        std::size_t active = 0;
        bool veto = false;
        try {
            if (part_) {
                part_->halos<d::HaloStencil::interfaces>(0, layout_, fields<U>.size(), 0,
                    [&](Cell c, bool, auto const& transfer) {
                        auto& u = state_[key(c)];
                        for (int k : fields<U>) transfer(u[k]);
                    });
                stats_.bytes = part_->bytes;
                stats_.packets = part_->packets;
            }
            if constexpr (order > 1)
                for (int i = 0; i < int(state_.size()); ++i) closure_.close(i, state_[i]);
            Point lambda[2];
            for (int a = 0; a < 3; ++a) {
                lambda[0][a] = tick / h[a];
                lambda[1][a] = 2 * lambda[0][a];
            }
            std::copy_n(state_.begin(), trial_.size(), trial_.begin());
            for (int p = 0; p < patches(); ++p)
                if (owns(p)) interior(p, lambda[layout_[p].level], dt, delta);
            for (auto const& e : faces_) {
                int const p = e.left.patch, q = e.right.patch;
                int const i = key(e.left), j = key(e.right);
                int const l = layout_[p].level, r = layout_[q].level;
                if (l != r && owns(p) != owns(q) && state_[i] != state_[j]) ++active;
                // The common GLF flux covers exactly a quarter of a
                // coarse face at a 2:1 cut, and a whole fine face.
                face(i, j, e.axis,
                    owns(p) ? lambda[l][e.axis] * (l < r ? .25 : 1.) : 0.,
                    owns(q) ? lambda[r][e.axis] * (r < l ? .25 : 1.) : 0.);
            }
            double const weight = job_.ratio * h[0] * h[1] * h[2];
            for (int p = 0; p < patches(); ++p) {
                if (!owns(p)) continue;
                auto const& [l, box] = layout_[p];
                int const end = offsets_[p] + box.volume();
                double const volume = weight / (1 << (3 * l));
                for (int i = offsets_[p]; i < end; ++i) {
                    auto const [absorbed, underflow] =
                        optics_.source(trial_[i], tick, opacity_.empty() ? 0. : opacity_[i]);
                    delta[4] += volume * absorbed;
                    delta[5] += volume * underflow;
                }
            }
        } catch (std::exception const&) {
            veto = true;
        }
        if (part_ ? d::maximum({double(veto), 0, 0, 0})[0] != 0 : veto)
            throw std::runtime_error("Nonrealizable Cartesian optical update");
        std::copy(trial_.begin(), trial_.end(), state_.begin());
        for (std::size_t i = 0; i < budget_.size(); ++i) budget_[i] += delta[i];
        stats_.active += active;
        time_ += tick;
        ++steps_;
    }
};

}    // namespace problems::volume::optical
