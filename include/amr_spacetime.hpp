// Synchronized, periodic vacuum FO-CCZ4 pilot. The two patches meet at
// x = 1/2 and at the periodic seam. Only x varies, all tensors are 3D.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

#include "amr_distribution.hpp"
#include "fo_ccz4_dg.hpp"

namespace amr::spacetime {

enum class Placement { local, split, reversed };

// The local mode is a complete, communication-free one-owner reference.
// A distributed driver constructs the same layout and calls step in the
// same order on every locality, including owners without any patches.
class GaugeLine {
public:
    using State = fo_ccz4::State;
    using Element = std::array<State, 2>;

private:
    using Plan = ExchangePlanD<1>;
    using Trace = std::array<State, 2>; // two Gauss times at one spatial endpoint
    using Time = DgNodal<double, 1, 2, Quadrature::gaussLegendre>;
    using Space = DgNodal<double, 1, 2, Quadrature::gaussLobatto>;
    using Partition = distributed::Partition<1>;

    Plan::Layout layout_;
    Plan plan_;
    std::optional<Partition> partition_;
    std::array<int, 2> widths_{};
    std::array<std::vector<Element>, 2> cells_;
    // At most two incident faces per patch. Remote patches only need
    // the compact import slots, never their volume fields.
    std::array<std::array<Trace, 2>, 2> edges_{};
    bool ready_ = false;
    std::size_t steps_ = 0;

    static Plan::Layout makeLayout(int width, bool refine) {
        if (width < 4 || width % 2 || !fitsHierarchy<1>(width, refine ? 1 : 0)) {
            throw std::invalid_argument("FO-CCZ4 line needs two patches of at least two cells each");
        }
        int const n = width * (refine ? refinementRatio() : 1);
        return {{0, {0, width / 2}}, {int(refine), {n / 2, n}}};
    }

    // Specialize Dg<1,2> to a single linear space-time predictor. The
    // derivative on both Lobatto endpoints is (u_R - u_L)/h. The first
    // eleven columns of the principal matrices are zero.
    static fo_ccz4::Gradient derivative(State const &lo, State const &hi, double invH) {
        fo_ccz4::Gradient du{};
        for (std::size_t f = fo_ccz4::firstPde; f < lo.size(); ++f) {
            du[0][f] = invH * (hi[f] - lo[f]);
        }
        return du;
    }

    static void predict(Element &u, double invH, double dt, Trace &lo, Trace &hi) {
        auto const initial = derivative(u[0], u[1], invH);
        for (int p = 0; p < 2; ++p) {
            auto const rate = fo_ccz4::rhs(u[p], initial);
            auto &face = p ? hi : lo;
            for (int t = 0; t < 2; ++t) {
                double const scale = 0.5 * dt * (1 + Time::nodes[t]);
                for (std::size_t f = 0; f < rate.size(); ++f) {
                    face[t][f] = u[p][f] + scale * rate[f];
                }
            }
        }
        for (int t = 0; t < 2; ++t) {
            double const scale = 0.5 * dt * Time::weights[t];
            auto const du = derivative(lo[t], hi[t], invH);
            for (int p = 0; p < 2; ++p) {
                auto const rate = fo_ccz4::rhs(p ? hi[t] : lo[t], du);
                for (std::size_t f = 0; f < rate.size(); ++f) {
                    u[p][f] += scale * rate[f];
                }
            }
        }
    }

    // Orient both traces in increasing x, including the periodic seam.
    // Integrate the two distinct HLLEM path fluctuations at the same
    // times. Each side lifts with its own mass (Eq. 34, arXiv:1707.09910).
    static void face(Trace const &left, Trace const &right, State *l, State *r,
        double leftScale, double rightScale) {
        for (int t = 0; t < 2; ++t) {
            auto const jump = fo_ccz4::fluctuations(left[t], right[t], 0);
            auto lift = [t](State &u, State const &delta, double scale) {
                scale *= Time::weights[t] / Space::weights[0];
                for (std::size_t f = fo_ccz4::firstPde; f < u.size(); ++f) {
                    u[f] -= scale * delta[f];
                }
            };
            if (l) lift(*l, jump.left, leftScale);
            if (r) lift(*r, jump.right, rightScale);
        }
    }

    void interior(int p, double dt) {
        // Stream the corrector through the patch, keeping just the
        // previous high trace and the two outgoing predictions.
        auto &u = cells_[p];
        double const invH = widths_[p];
        Trace low, high[2];
        for (std::size_t i = 0; i < u.size(); ++i) {
            auto &l = i ? low : edges_[p][0];
            auto &r = i + 1 == u.size() ? edges_[p][1] : high[i % 2];
            predict(u[i], invH, dt, l, r);
            if (i) {
                face(high[(i - 1) % 2], low, &u[i - 1][1], &u[i][0], dt * invH, dt * invH);
            }
        }
    }

    Trace &trace(Cell c) {
        // A patch with >=2 cells never uses the same donor for both ends.
        // Partition remaps only imports, to compact indices in wire order.
        int const index = owns(c.patch) ? int(c.index != 0) : c.index;
        return edges_[c.patch].at(index);
    }

    static void project(State &u) {
        fo_ccz4::project(u);
        if (!std::all_of(u.begin(), u.end(), [](double x) { return std::isfinite(x); })) {
            throw std::domain_error("Invalid FO-CCZ4 owner state");
        }
    }

    void correct(double dt) {
        if (partition_) {
            partition_->halos<distributed::HaloStencil::interfaces>(0, layout_, 2 * State{}.size(), 0,
                [&](Cell c, bool, auto transfer) {
                    for (auto &node : trace(c)) {
                        for (auto &v : node) transfer(v);
                    }
                });
        }
        for (auto const &f : plan_.interfaces) {
            auto const l = f.left, r = f.right;
            face(trace(l), trace(r), owns(l.patch) ? &cells_[l.patch][l.index][1] : nullptr,
                owns(r.patch) ? &cells_[r.patch][r.index][0] : nullptr,
                dt * widths_[l.patch], dt * widths_[r.patch]);
        }
        for (auto &patch : cells_) {
            for (auto &u : patch) {
                for (auto &node : u) project(node);
            }
        }
    }

    void fill(auto const &field) {
        for (int p : {0, 1}) {
            auto &patch = cells_[p];
            for (std::size_t i = 0; i < patch.size(); ++i) {
                for (int j = 0; j < 2; ++j) {
                    double const x = (layout_[p].box.lowerBound(0) + i + j) / double(widths_[p]);
                    patch[i][j] = field(x);
                    project(patch[i][j]);
                }
            }
        }
    }

public:
    GaugeLine(int width, bool refine, Placement placement)
      : layout_(makeLayout(width, refine))
      , plan_(layout_, width, validateLayout(layout_, width), false)
      , widths_{width, layout_[1].box.upperBound(0)} {
        if (placement != Placement::local && distributed::sites() > 1) {
            std::size_t const a = placement == Placement::reversed ? 1 : 0;
            // Both widths are bounded by fitsHierarchy. Agree on widths
            // and orientation before constructing peer plans.
            double const tag = 2. * widths_[1] + a;
            auto const shape = distributed::maximum({double(width), -double(width), tag, -tag});
            if (shape[0] != -shape[1] || shape[2] != -shape[3]) {
                throw std::invalid_argument("Inconsistent FO-CCZ4 owner layout");
            }
            partition_.emplace(layout_, plan_, std::vector<std::size_t>{a, 1 - a});
        }
        for (int p : {0, 1}) {
            if (owns(p)) cells_[p].resize(layout_[p].box.volume());
        }
    }

    bool owns(int p) const { return !partition_ || partition_->owns(p); }
    std::size_t bytes() const { return partition_ ? partition_->bytes : 0; }
    std::size_t packets() const { return partition_ ? partition_->packets : 0; }
    std::size_t steps() const { return steps_; }
    int remoteMixed() const {
        return std::count_if(plan_.interfaces.begin(), plan_.interfaces.end(),
            [&](auto const &f) { return f.half >= 0 && owns(f.left.patch) != owns(f.right.patch); });
    }

    void initialize(auto const &field) {
        ready_ = false;
        steps_ = 0;
        if (partition_) partition_->bytes = partition_->packets = 0;
        bool failed = false;
        try {
            fill(field);
        } catch (...) {
            if (!partition_) throw;
            failed = true;
        }
        if (partition_ && distributed::maximum({double(failed), 0., 0., 0.})[0]) {
            throw std::runtime_error("FO-CCZ4 owner initialization failed");
        }
        ready_ = true;
    }

    std::span<Element const> patch(int p) const {
        if (!ready_) throw std::logic_error("Uninitialized FO-CCZ4 line");
        return cells_.at(p);
    }

    void visit(auto const &observe) const {
        if (!ready_) throw std::logic_error("Uninitialized FO-CCZ4 line");
        for (int p : {0, 1}) {
            auto const &patch = cells_[p];
            for (std::size_t i = 0; i < patch.size(); ++i) {
                observe(p, layout_[p].box.lowerBound(0) + int(i), widths_[p], patch[i]);
            }
        }
    }

    // An in-place failed step requires reinitialization. Agree on dt and
    // predictor success before any peer enters the trace exchange. Likewise
    // propagate a failed interface solve or projection to idle sites.
    void step(double dt) {
        bool ok = ready_ && dt > 0 && std::isfinite(dt);
        ready_ = false;
        if (ok) {
            try {
                for (int p : {0, 1}) {
                    if (owns(p)) interior(p, dt);
                }
            } catch (...) {
                if (!partition_) throw;
                ok = false;
            }
        }
        if (partition_) {
            auto const vote = distributed::maximum({ok ? dt : 0., ok ? -dt : 0., 0., 0.});
            ok = vote[0] > 0 && vote[0] == -vote[1];
        }
        if (!ok) throw std::invalid_argument("Invalid or unsynchronized FO-CCZ4 predictor");
        try {
            correct(dt);
        } catch (...) {
            if (!partition_) throw;
            ok = false;
        }
        if (partition_ && distributed::maximum({double(!ok), 0., 0., 0.})[0]) {
            throw std::runtime_error("FO-CCZ4 owner corrector failed");
        }
        ++steps_;
        ready_ = true;
    }
};

} // namespace amr::spacetime
