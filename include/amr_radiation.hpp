// First-order finite-volume moments on periodic slab and cube patches.
#pragma once

#include <algorithm>
#include <bit>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "amr_exchange.hpp"
#include "amr_faces.hpp"
#include "amr_parallel.hpp"
#include "m2_closure.hpp"
#include "m3_closure.hpp"
#include "radiation_state.hpp"

namespace amr {

template <class State, int D = 3>
class Radiation {
    static constexpr bool m1 = std::is_same_v<State, RadiationState<double, D>>;
    static_assert((D == 1 && m1) || (D == 3 && (m1 ||
        std::is_same_v<State, radiation::M2> || std::is_same_v<State, radiation::M3>)));
    static constexpr int energy = m1 ? D : 0;
    static constexpr int children = 1 << D;
    using Point = PointD<D>;
    using Layout = std::vector<PatchBox<D>>;
    using Layers = std::vector<std::vector<State>>;

    int width_, levels_;
    LayoutMode mode_;
    int block_;
    Layout layout_;
    ExchangePlanD<D> plan_;
    FaceSchedule faces_;
    Layers current_, pending_;
    size_t updates_ = 0;
    int fineSteps_ = 0;

    // Copy the parent mean or conservatively collapse all descendants.
    // The old grid may span several more levels than the new one.
    State sample(int level, Point x) const {
        Cell const c = plan_.locate(layout_, level, x);
        if (layout_[c.patch].level <= level) {
            return current_[c.patch][c.index];
        }
        State result;
        result.fill(0.);
        for (int child = 0; child < children; ++child) {
            auto const value = sample(level + 1, childPoint(x, child));
            for (size_t f = 0; f < result.size(); ++f) {
                result[f] += value[f] / children;
            }
        }
        return result;
    }

    void install(Layout next, auto const& initial) {
        ExchangePlanD<D> plan(next, width_, validateLayout(next, width_, levels_), false);
        // Reuse the storage of completed updates as the transfer destination.
        pending_.resize(next.size());
        forPatches(next.size(), [&](size_t p) {
            auto const& [level, box] = next[p];
            auto& values = pending_[p];
            values.resize(box.volume());
            forEach(box, [&](Point x) { values[box.flatten(x)] = initial(level, x); });
        });
        plan_ = std::move(plan);
        faces_.clear();
        layout_ = std::move(next);
        current_.swap(pending_);
        pending_.resize(layout_.size());
    }

    // HLL for M1 and unit-speed Lax-Friedrichs for the higher moments,
    // matching the corresponding uniform finite-volume solvers.
    static State flux(State const& a, State const& b, int axis, double tau) {
        if constexpr (m1) {
            return solveRiemannProblem(a, b, axis, tau);
        } else {
            auto const physical = [axis](State const& u) {
                if constexpr (std::is_same_v<State, radiation::M2>) {
                    return radiation::m2Flux(u, axis);
                } else {
                    return radiation::m3Flux(u, axis);
                }
            };
            auto result = physical(a);
            auto const right = physical(b);
            for (size_t f = 0; f < result.size(); ++f) {
                result[f] = 0.5 * ((result[f] + a[f]) + (right[f] - b[f]));
            }
            return result;
        }
    }

    static void apply(State& a, State& b, State const& face, double left, double right) {
        for (size_t f = 0; f < face.size(); ++f) {
            a[f] -= left * face[f];
            b[f] += right * face[f];
        }
    }

    // Backward Euler for stationary isotropic scattering. The trace of
    // the second moment is E, so only the traceless part relaxes.
    static void scatter(State& u, double damping) {
        if constexpr (m1) {
            for (int d = 0; d < D; ++d) {
                u[d] *= damping;
            }
        } else {
            for (size_t f = 1; f < u.size(); ++f) {
                u[f] *= damping;
            }
            double const isotropic = (1 - damping) * u[0] / 3;
            u[4] += isotropic;
            u[7] += isotropic;
        }
    }

    static void interior(Region<D> const& box, int axes, std::vector<State> const& old,
        std::vector<State>& next, double courant, double tau) {
        next = old;
        for (int d = 0; d < axes; ++d) {
            int const stride = box.strides()[d];
            forEach(box.shrink(d, {0, 1}), [&](Point x) {
                int const i = box.flatten(x), j = i + stride;
                apply(next[i], next[j], flux(old[i], old[j], d, tau), courant, courant);
            });
        }
    }

public:
    static constexpr int dimensions = D;

    Radiation(int width, int levels, LayoutMode mode = LayoutMode::patch, int block = 4)
      : width_(width)
      , levels_(levels)
      , mode_(mode)
      , block_(block) {
        if (levels < 0 || levels > 14 || width < 2 || width > (32768 >> levels) ||
            block < 2 || block % 2 || width % block) {
            throw std::invalid_argument("Invalid radiation AMR base, block size or finest width");
        }
    }

    void initialize(auto const& initial) {
        install(makeLayout<D>(width_, {}, mode_, block_),
            [&](int, Point x) { return initial(x); });
    }

    size_t size() const { return layout_.size(); }
    PatchBox<D> const& region(size_t p) const { return layout_[p]; }
    std::vector<State> const& state(size_t p) const { return current_[p]; }
    int lastFineSteps() const { return fineSteps_; }
    size_t lastCellUpdates() const { return updates_; }

    bool adapt(double threshold, double energyScale = 0) {
        if (!levels_) {
            return false;
        }
        if (!(threshold > 0 && std::isfinite(threshold) && energyScale >= 0)) {
            throw std::invalid_argument("Invalid radiation refinement criterion");
        }
        // One marker per cell avoids appending six copies of each jump.
        std::vector<std::vector<unsigned char>> marks(size());
        auto const mark = [&](Cell a, Cell b) {
            double const ua = current_[a.patch][a.index][energy];
            double const ub = current_[b.patch][b.index][energy];
            double const jump = std::abs(ub - ua) / (energyScale > 0 ? energyScale : std::max(ua, ub));
            if (jump >= 0.5 * threshold) {
                unsigned char const action = jump >= threshold ? 2 : 1;
                for (auto c : {a, b}) {
                    auto& flag = marks[c.patch][c.index];
                    flag = std::max(flag, action);
                }
            }
        };
        forPatches(size(), [&](size_t p) {
            auto const& box = layout_[p].box;
            marks[p].resize(box.volume());
            for (int d = 0; d < D; ++d) {
                int const stride = box.strides()[d];
                forEach(box.shrink(d, {0, 1}), [&](Point x) {
                    int const i = box.flatten(x);
                    mark({int(p), i}, {int(p), i + stride});
                });
            }
        });
        faces_.forFaces(layout_, plan_.interfaces,
            [&](Interface const& face, size_t) { mark(face.left, face.right); });
        std::vector<std::vector<Point>> tags(levels_);
        for (size_t p = 0; p < size(); ++p) {
            auto const& [level, box] = layout_[p];
            forEach(box, [&](Point x) {
                auto const action = marks[p][box.flatten(x)];
                if (action && level > 0) {
                    tags[level - 1].push_back(parent(x));
                }
                if (action == 2 && level < levels_) {
                    tags[level].push_back(x);
                }
            });
        }
        marks.clear();
        auto next = makeLayout<D>(width_, std::move(tags), mode_, block_);
        if (std::equal(next.begin(), next.end(), layout_.begin(), layout_.end(),
                [](auto const& a, auto const& b) { return a.level == b.level && a.box == b.box; })) {
            return false;
        }
        install(std::move(next), [&](int l, Point x) { return sample(l, x); });
        return true;
    }

    // c=1 on the unit slab or [-1,1]^3. Keep the reference CFL and
    // dimensionality of each uniform driver, including the planar front.
    double advance(double remaining, TimeStepping method, double chi, double ratio, bool planar,
        auto const& check) {
        if (layout_.empty() || !(remaining > 0 && chi >= 0 && ratio >= 1)) {
            throw std::invalid_argument("Invalid radiation hierarchy or time step");
        }
        int const axes = planar ? 1 : D;
        int lo = levels_, hi = 0;
        for (auto const& patch : layout_) {
            lo = std::min(lo, patch.level);
            hi = std::max(hi, patch.level);
        }
        bool const local = method == TimeStepping::subcycle && lo < hi;
        auto const dx = [&](int l) { return (D == 1 ? 1. : 2.) / (width_ << l); };
        int const base = local ? lo : hi;
        double const cfl = D == 1 ? 0.4 : 0.8 / axes;
        double const dt = std::min(remaining, cfl * dx(base) * ratio);
        auto const step = [&](int l) { return (dt / ratio) / (local ? 1 << (l - lo) : 1); };
        fineSteps_ = 1 << (hi - base);
        updates_ = 0;
        for (auto const& patch : layout_) {
            updates_ += size_t(patch.box.volume()) * (local ? 1 << (patch.level - lo) : 1);
        }
        auto const first = [&](unsigned tick) {
            return local && tick ? hi - std::countr_zero(tick) : lo;
        };
        for (int tick = 0; tick < fineSteps_; ++tick) {
            int const start = first(tick), finish = first(tick + 1);
            forPatches(size(), [&](size_t p) {
                auto const& [level, box] = layout_[p];
                if (level >= start) {
                    interior(box, axes, current_[p], pending_[p], step(level) / dx(level),
                        chi * dx(level));
                }
            });
            // Hold the coarse mean fixed while its two child steps finish.
            // The coarse weight is the fine subface area divided by the
            // coarse volume, i.e. 1/2^D of the fine weight in both geometries.
            faces_.forFaces(layout_, plan_.interfaces, [&](Interface const& face, size_t) {
                auto const [a, i] = face.left;
                auto const [b, j] = face.right;
                int const left = layout_[a].level, right = layout_[b].level;
                int const level = std::max(left, right);
                if (level < start || face.axis >= axes) {
                    return;
                }
                double const tau = 0.5 * chi * (dx(left) + dx(right));
                auto const value = flux(current_[a][i], current_[b][j], face.axis, tau);
                double const c = step(level) / dx(level);
                apply(pending_[a][i], pending_[b][j], value,
                    left < right ? c / children : c, right < left ? c / children : c);
            });
            forPatches(size(), [&](size_t p) {
                int const level = layout_[p].level;
                if (level >= finish) {
                    double const damping = 1 / (1 + chi * step(level));
                    for (auto& u : pending_[p]) {
                        if (chi > 0) {
                            scatter(u, damping);
                        }
                        check(u);
                    }
                    current_[p].swap(pending_[p]);
                }
            });
        }
        return dt;
    }
};

}    // namespace amr
