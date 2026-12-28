// Fixed, synchronous FV1 on periodic Cartesian leaves. Angular state
// and arithmetic order agree with PnCartesian::transport at degree one.
#pragma once

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_distribution.hpp"
#include "amr_partition.hpp"
#include "opacities.hpp"
#include "pn_cartesian.hpp"

namespace problems::cartesian_p1 {

namespace d = amr::distributed;
using Layout = std::vector<amr::PatchBox<3>>;
using Index = amr::PointD<3>;
using State = std::array<double, 4>;    // E, sqrt(3) times Fy, Fz, Fx
constexpr std::array component{3, 1, 2};

struct Traffic {
    std::size_t faces = 0, mixed = 0, active = 0, bytes = 0, packets = 0;
};

class Grid {
    struct Block {
        int first;
        Index side;
    };
    Layout layout_;
    std::optional<d::Partition<3>> part_;
    std::vector<Block> blocks_;
    std::vector<int> donor_;
    std::vector<std::array<int, 4>> subfaces_;
    std::vector<std::array<int, 2>> cuts_;
    std::vector<State> state_, trial_, ghosts_;
    std::array<double, 3> weight_;
    int width_, finest_ = 0, steps_ = 0;
    double ratio_, time_ = 0;
    Traffic traffic_;
    bool full_ = true;

    static bool transverse(State const& u) {
        // Only omit positive zero. Preserve even the sign of a negative zero.
        return (std::bit_cast<std::uint64_t>(u[1]) | std::bit_cast<std::uint64_t>(u[2])) != 0;
    }

    bool accept(bool good, bool any) {
        // Piggyback the next halo format on this generation's validity
        // vote. A veto leaves both the state and its wire format intact.
        if (part_) {
            auto const vote = d::maximum({double(!good), double(any), 0, 0});
            good = !vote[0];
            any = vote[1] != 0;
        }
        if (!good) return false;
        state_.swap(trial_);
        full_ = any;
        return true;
    }

    bool agreed(bool good, double value = 0) const {
        if (!part_) return good;
        auto const vote = d::maximum({double(!good), value, -value, 0});
        return !vote[0] && vote[1] == -vote[2];
    }

    int slot(amr::Cell c) const { return blocks_[c.patch].first + c.index; }

    // Strip the normal digit from a row-major index on either patch side.
    int side(int p, int i, int axis, bool upper) const {
        auto const& box = layout_[p].box;
        int const stride = int(box.strides()[axis]), span = int(box.span(axis));
        return blocks_[p].side[axis] + (upper ? int(box.volume()) / span : 0)
            + i / (stride * span) * stride + i % stride;
    }

    void connect(amr::Cell from, amr::Cell to, int axis, bool upper, int half) {
        if (!owns(from.patch)) return;
        int& target = donor_[side(from.patch, from.index, axis, upper)];
        if (layout_[from.patch].level < layout_[to.patch].level) {
            if (target == -1) {
                subfaces_.push_back({-1, -1, -1, -1});
                target = -1 - int(subfaces_.size());
            }
            subfaces_[-2 - target].at(half) = slot(to);
        } else {
            target = slot(to);
        }
    }

    void prepare(bool distributed) {
        if (width_ < 2 || width_ > 128 || amr::refinementRatio() != 2 ||
            !(ratio_ >= 1 && std::isfinite(ratio_)))
            throw std::invalid_argument("Invalid Cartesian P1 configuration");
        for (auto const& p : layout_) finest_ = std::max(finest_, p.level);
        if (layout_.empty() || finest_ > 1 || (width_ << finest_) > 128)
            throw std::invalid_argument("Invalid Cartesian P1 hierarchy");

        // Read the actual signed links, including the native rounding of
        // the real harmonic normalization on the three different axes.
        radiation::PnCartesian const angular(1);
        for (int axis = 0; axis < 3; ++axis) {
            State flux;
            angular.flux(State{1., 0., 0., 0.}, flux, axis);
            weight_[axis] = flux[component[axis]];
        }
        amr::ExchangePlanD<3> plan(layout_, width_, amr::validateLayout(layout_, width_, finest_), false);
        plan.index = {};
        if (distributed)
            part_.emplace(layout_, plan, d::partition(layout_, finest_, d::sites(), false));
        blocks_.resize(layout_.size());
        int count = 0, sides = 0;
        for (int p = 0; p < int(layout_.size()); ++p) {
            if (!owns(p)) continue;
            auto const& box = layout_[p].box;
            blocks_[p].first = count;
            count += int(box.volume());
            for (int axis = 0; axis < 3; ++axis) {
                blocks_[p].side[axis] = sides;
                sides += 2 * int(box.volume() / box.span(axis));
            }
        }
        int total = count;
        for (int p = 0; p < int(layout_.size()); ++p) {
            if (owns(p)) continue;
            blocks_[p].first = total;
            total += part_->interfaceCount(p);
        }
        donor_.assign(sides, -1);
        for (auto const& e : plan.interfaces) {
            connect(e.left, e.right, e.axis, true, e.half);
            connect(e.right, e.left, e.axis, false, e.half);
            if (owns(e.left.patch) && !owns(e.right.patch)) {
                ++traffic_.faces;
                if (e.half >= 0) cuts_.push_back({slot(e.left), slot(e.right)});
            }
        }
        traffic_.mixed = cuts_.size();
        if (std::ranges::find(donor_, -1) != donor_.end())
            throw std::logic_error("Missing Cartesian P1 face");
        for (auto const& face : subfaces_)
            if (std::ranges::find(face, -1) != face.end())
                throw std::logic_error("Missing Cartesian P1 subface");
        std::vector<amr::Interface>().swap(plan.interfaces);
        ghosts_.resize(total - count);
        state_.resize(count);
        trial_.resize(count);
    }

    State& cell(int i) {
        return i < int(state_.size()) ? state_[i] : ghosts_[i - state_.size()];
    }

    // Unit-speed Rusanov flux is linear. Averaging the four touching fine
    // states gives the area-weighted flux on the coarse side.
    State boundary(int target) {
        if (target >= 0) return cell(target);
        auto const& c = subfaces_[-2 - target];
        State mean;
        for (int f = 0; f < 4; ++f)
            mean[f] = .25 * ((cell(c[0])[f] + cell(c[1])[f]) +
                             (cell(c[2])[f] + cell(c[3])[f]));
        return mean;
    }

    static bool valid(State const& u) {
        return u[0] > 0 && std::ranges::all_of(u, [](double x) { return std::isfinite(x); }) &&
            u[1] * u[1] + u[2] * u[2] + u[3] * u[3] <= 3 * u[0] * u[0];
    }

    bool update(double h, bool& any) {
        double const damping = 1 / (1 + kGaussianOpacities.chi * h);
        bool good = true;
        for (int p = 0; p < int(layout_.size()); ++p) {
            if (!owns(p)) continue;
            auto const& [level, box] = layout_[p];
            auto const stride = box.strides();
            double const courant = h / (1. / (width_ << level));
            double const center = 1 - 3 * courant, half = .5 * courant;
            forEach(box, [&](Index const& x) {
                int const i = int(box.flatten(x)), j = blocks_[p].first + i;
                auto& out = trial_[j];
                for (int f = 0; f < 4; ++f) out[f] = center * state_[j][f];
                for (int a = 0; a < 3; ++a) {
                    auto const left = x[a] == box.lowerBound(a) ?
                        boundary(donor_[side(p, i, a, false)]) : state_[j - stride[a]];
                    auto const right = x[a] + 1 == box.upperBound(a) ?
                        boundary(donor_[side(p, i, a, true)]) : state_[j + stride[a]];
                    for (int f = 0; f < 4; ++f) out[f] += half * left[f] + half * right[f];
                    int const k = component[a];
                    double const scale = half * weight_[a];
                    out[0] = std::fma(scale, left[k] - right[k], out[0]);
                    out[k] = std::fma(scale, left[0] - right[0], out[k]);
                }
                for (int f = 1; f < 4; ++f) out[f] *= damping;
                good &= valid(out);
                any |= transverse(out);
            });
        }
        return good;
    }

public:
    Grid(int width, Layout layout, double ratio, bool serial = false)
      : layout_(std::move(layout)), width_(width), ratio_(ratio) {
        bool const distributed = !serial && d::sites() > 1;
        bool bad = false;
        try {
            prepare(distributed);
        } catch (...) {
            if (!distributed) throw;
            bad = true;
        }
        if (distributed) {
            auto const vote = d::maximum({double(bad), ratio, -ratio, double(width)});
            bad |= vote[0] || vote[1] != -vote[2] || vote[3] != width;
            if (d::maximum({double(bad), 0, 0, 0})[0])
                throw std::invalid_argument("Invalid Cartesian P1 owner setup");
        }
    }

    bool owns(int p) const { return !part_ || part_->owns(p); }
    Layout const& layout() const { return layout_; }
    Traffic const& traffic() const { return traffic_; }
    int steps() const { return steps_; }
    int finest() const { return finest_; }
    double time() const { return time_; }
    double limit() const { return .3 * (1. / (width_ << finest_)) * ratio_; }

    void visit(auto const& fn) const {
        for (int p = 0; p < int(layout_.size()); ++p) {
            if (!owns(p)) continue;
            auto const& [level, box] = layout_[p];
            forEach(box, [&](Index const& x) {
                fn(level, x, state_[blocks_[p].first + box.flatten(x)]);
            });
        }
    }

    bool initialize(auto const& profile) {
        bool good = !steps_, any = false;
        try {
            for (int p = 0; p < int(layout_.size()); ++p) {
                if (!owns(p)) continue;
                auto const& [level, box] = layout_[p];
                forEach(box, [&](Index const& x) {
                    auto& u = trial_[blocks_[p].first + box.flatten(x)];
                    u = profile(level, x);
                    good &= valid(u);
                    any |= transverse(u);
                });
            }
        } catch (...) {
            good = false;
        }
        return accept(good, any);
    }

    bool step(double dt, bool veto = false) {
        double const h = (1 / ratio_) * dt;
        if (!agreed(dt > 0 && dt <= limit() && time_ + dt > time_ && std::isfinite(time_ + dt) &&
                steps_ < std::numeric_limits<int>::max(), dt)) return false;
        bool any = false;
        std::size_t active = 0;
        try {
            if (part_) {
                part_->halos<d::HaloStencil::interfaces>(0, layout_, full_ ? 4 : 2, 0,
                    [&](amr::Cell c, bool, auto const& transfer) {
                        auto& u = cell(slot(c));
                        if (full_) {
                            for (auto& v : u) transfer(v);
                        } else {
                            transfer(u[0]);
                            transfer(u[3]);
                            if (!owns(c.patch)) u[1] = u[2] = 0.;
                        }
                    });
                traffic_.bytes = part_->bytes;
                traffic_.packets = part_->packets;
                if (!steps_) for (auto const& cut : cuts_)
                    active += cell(cut[0]) != cell(cut[1]);
            }
            veto |= !update(h, any);
        } catch (...) {
            veto = true;
        }
        if (!accept(!veto, any)) return false;
        if (!steps_) {
            traffic_.active = active;
            std::vector<std::array<int, 2>>().swap(cuts_);
        }
        time_ += dt;
        ++steps_;
        return true;
    }
};

}    // namespace problems::cartesian_p1
