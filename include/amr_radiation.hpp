// First-order finite-volume moments on periodic slab and cube patches.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <optional>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "amr_apex.hpp"
#include "amr_distribution.hpp"
#include "amr_exchange.hpp"
#include "amr_faces.hpp"
#include "amr_parallel.hpp"
#include "amr_partition.hpp"
#include "amr_ratio.hpp"
#include "gray_scattering.hpp"
#include "m2_closure.hpp"
#include "m3_closure.hpp"
#include "m4_closure.hpp"
#include "radiation_problems.hpp"
#include "radiation_state.hpp"

namespace amr {

template <class State, int D = 3>
class Radiation {
    template <class Gas>
    friend class RadiationHydro;    // Reuse the spatial index and inactive transport buffer.

    // Slab P1 and M1 both store (F, E). ADL selects the state's own face solver.
    static constexpr bool twoMoment = std::is_same_v<State, RadiationState<double, D>> ||
        (D == 1 && std::is_same_v<State, problems::P1State<double, 1>>);
    static_assert((D == 1 && twoMoment) || (D == 3 && (twoMoment ||
        std::is_same_v<State, radiation::M2> || std::is_same_v<State, radiation::M3> ||
        std::is_same_v<State, radiation::M4>)));
    static constexpr int energy = twoMoment ? D : 0;
    static constexpr int maxLevels = 14;
    using Point = PointD<D>;
    using Layout = std::vector<PatchBox<D>>;
    using Layers = std::vector<std::vector<State>>;

    int width_, levels_;
    LayoutMode mode_;
    int block_;
    Layout layout_;
    ExchangePlanD<D> plan_;
    FaceSchedule faces_;
    std::optional<distributed::Partition<D>> partition_;
    bool sharedFaces_ = false;
    bool vote_ = false;
    bool overlap_ = false;
    Layers current_, pending_;
    // Only patches taking multiple steps need a third buffer.
    Layers rollback_;
    size_t updates_ = 0;
    int fineSteps_ = 0;

    // Every owner enters the same exchanges, even if it has no active
    // patches at this tick. A failed closure must stop all peers together.
    void checkedStep(int start, auto const& interiors, auto const& update) {
        if (!vote_) {
            interiors();
            update();
            return;
        }
        std::exception_ptr failure;
        try {
            // Inactive coarse states stay cached until their next step.
            distributed::InteriorWork const work(interiors);
            if (sharedFaces_) partition_->halos(start, layout_, State{}.size(), 0,
                [&](Cell c, bool, auto const& transfer) {
                    for (double& value : current_[c.patch][c.index]) {
                        transfer(value);
                    }
                }, overlap_ ? &work : nullptr);
            if (!sharedFaces_ || !overlap_) {
                interiors();
            }
            update();
        } catch (...) {
            failure = std::current_exception();
        }
        if (distributed::maximum({failure ? 1. : 0., 0, 0, 0})[0]) {
            if (failure) {
                std::rethrow_exception(failure);
            }
            throw std::runtime_error("Radiation step failed on another locality");
        }
    }

    // Copy the parent mean or conservatively collapse all descendants.
    // The old grid may span several more levels than the new one.
    State sample(int level, Point x) const {
        Cell const c = plan_.locate(layout_, level, x);
        if (layout_[c.patch].level <= level) {
            return current_[c.patch][c.index];
        }
        State result;
        result.fill(0.);
        int const children = refinementPower(D);
        double const weight = 1. / children;
        for (int child = 0; child < children; ++child) {
            auto const value = sample(level + 1, childPoint(x, child));
            for (size_t f = 0; f < result.size(); ++f) {
                result[f] += value[f] * weight;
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
        rollback_.clear();
        plan_ = std::move(plan);
        faces_.clear();
        layout_ = std::move(next);
        current_.swap(pending_);
        pending_.resize(layout_.size());
    }

    // Upwind for P1 and HLL for M1.
    static State flux(State const& a, State const& b, int axis, double tau) requires twoMoment {
        return solveRiemannProblem(a, b, axis, tau);
    }

    using Tensor = std::conditional_t<std::is_same_v<State, radiation::M2>, radiation::ThirdMoment,
        std::conditional_t<std::is_same_v<State, radiation::M3>, radiation::FourthMoment,
            radiation::FifthMoment>>;

    static Tensor close(State const& u) requires (!twoMoment) {
        if constexpr (std::is_same_v<State, radiation::M2>) return radiation::closeM2(u);
        else if constexpr (std::is_same_v<State, radiation::M3>) return radiation::closeM3(u);
        else return radiation::closeM4(u);
    }

    static State physical(State const& u, Tensor const& q, int axis) requires (!twoMoment) {
        if constexpr (std::is_same_v<State, radiation::M2>) return radiation::m2Flux(u, q, axis);
        else if constexpr (std::is_same_v<State, radiation::M3>) return radiation::m3Flux(u, q, axis);
        else return radiation::m4Flux(u, q, axis);
    }

    // Unit-speed Lax-Friedrichs. Keep both half sums in their original order.
    static State flux(State const& a, State const& b, int axis,
        Tensor const& qa, Tensor const& qb) requires (!twoMoment) {
        auto result = physical(a, qa, axis);
        auto const right = physical(b, qb, axis);
        for (size_t f = 0; f < result.size(); ++f) {
            // For a streaming beam F can equal U near the range limit.
            result[f] = (0.5 * result[f] + 0.5 * a[f]) + (0.5 * right[f] - 0.5 * b[f]);
        }
        return result;
    }

    static void apply(State& a, State& b, State const& face, double courant) {
        for (size_t f = 0; f < face.size(); ++f) {
            double const transfer = courant * face[f];
            a[f] -= transfer;
            b[f] += transfer;
        }
    }

    // Backward Euler for stationary isotropic scattering. The trace of
    // the second moment is E, so only the traceless part relaxes.
    static void scatter(State& u, radiation::ScatteringFactors factors) {
        if constexpr (twoMoment) {
            for (int d = 0; d < D; ++d) {
                u[d] *= factors.damping;
            }
        } else {
            for (size_t f = 1; f < u.size(); ++f) {
                u[f] *= factors.damping;
            }
            double const scattered = factors.fraction * u[0];
            double const isotropic = scattered / 3;
            u[4] += isotropic;
            u[7] += isotropic;
            if constexpr (std::is_same_v<State, radiation::M4>) {
                radiation::addIsotropicFourth(u, scattered);
            }
        }
    }

    static void interior(Region<D> const& box, int axes, std::vector<State> const& old,
        std::vector<State>& next, double courant, double tau) requires twoMoment {
        next = old;
        for (int d = 0; d < axes; ++d) {
            int const stride = box.strides()[d];
            forEach(box.shrink(d, {0, 1}), [&](Point x) {
                int const i = box.flatten(x), j = i + stride;
                apply(next[i], next[j], flux(old[i], old[j], d, tau), courant);
            });
        }
    }

    // A compact ghost already uses dense interface indices. For an owned box
    // keep the two x ends, then the perimeter of each intervening yz plane.
    // An edge or corner shared by several axes has just one slot.
    struct Boundary {
        std::vector<Tensor> values;
        int plane = 0, last = 0, row = 0, ring = 0;

        Tensor const& at(int i) const {
            if (i < plane || !plane) return values[i];
            if (i >= last) return values[plane + (i - last)];
            int const x = i / plane, yz = i % plane;
            int const base = 2 * plane + (x - 1) * ring;
            if (yz < row) return values[base + yz];
            if (yz >= plane - row) return values[base + 2 * row + (yz - plane)];
            return values[base + 2 * row + 2 * (yz / row - 1) + (yz % row != 0)];
        }

        void fit(std::vector<State> const& old) {
            values.clear();
            values.reserve(old.size());
            for (auto const& u : old) values.push_back(close(u));
        }
    };

    static void interior(Region<D> const& box, int axes, std::vector<State> const& old,
        std::vector<State>& next, double courant, Boundary& boundary) requires (!twoMoment) {
        int const nx = box.span(0), ny = box.span(1), nz = box.span(2);
        bool const all = nx <= 2 || (axes == 3 && (ny <= 2 || nz <= 2));
        Boundary scratch;
        auto& patch = all ? boundary : scratch;
        patch.fit(old);
        auto const& q = patch.values;
        next = old;
        for (int d = 0; d < axes; ++d) {
            int const stride = box.strides()[d];
            forEach(box.shrink(d, {0, 1}), [&](Point x) {
                int const i = box.flatten(x), j = i + stride;
                apply(next[i], next[j], flux(old[i], old[j], d, q[i], q[j]), courant);
            });
        }
        if (all) return;
        int const plane = ny * nz;
        boundary.plane = plane;
        boundary.last = (nx - 1) * plane;
        boundary.row = nz;
        boundary.ring = axes == 1 ? 0 : 2 * (ny + nz - 2);
        auto& out = boundary.values;
        out.clear();
        out.reserve(2 * plane + (nx - 2) * boundary.ring);
        auto const append = [&](int first, int n) {
            out.insert(out.end(), q.begin() + first, q.begin() + first + n);
        };
        append(0, plane);
        append(boundary.last, plane);
        if (axes == 1) return;
        for (int i = plane; i < boundary.last; i += plane) {
            append(i, nz);
            append(i + plane - nz, nz);
            for (int j = i + nz; j < i + plane - nz; j += nz) {
                out.push_back(q[j]);
                out.push_back(q[j + nz - 1]);
            }
        }
    }

public:
    static constexpr int dimensions = D;

    Radiation(int width, int levels, LayoutMode mode = LayoutMode::patch, int block = 4)
      : width_(width)
      , levels_(levels)
      , mode_(mode)
      , block_(block) {
        if (levels < 0 || levels > maxLevels || width < 2 || !fitsHierarchy<D>(width, levels) ||
            block < 2 || block % 2 || width % block) {
            throw std::invalid_argument("Invalid radiation AMR base, block size or finest width");
        }
    }

    void initialize(auto const& initial) {
        if (partition_) {
            throw std::logic_error("Initialize radiation on the console mesh");
        }
        install(makeLayout<D>(width_, {}, mode_, block_),
            [&](int, Point x) { return initial(x); });
    }

    // A worker retains only its local cells and the unique incoming face
    // states. Regridding and diagnostics use the synchronized console mesh.
    // On single-worker localities, independent interiors hide much of the
    // wait. Multi-worker runs showed no consistent gain on MrCharlie.
    Radiation(int width, int levels, Layout layout, bool planar, bool subcycle,
        bool overlap = patchWorkers() == 1)
      : Radiation(width, levels, LayoutMode::patch, 2) {
        installPartition(std::move(layout), planar, subcycle, overlap, false);
    }

    // A resident mesh retains its level index for independent mesh
    // intersections and its layout policy across owner changes.
    Radiation(int width, int levels, LayoutMode mode, int block, Layout layout, bool subcycle)
      : Radiation(width, levels, mode, block) {
        installPartition(std::move(layout), false, subcycle, patchWorkers() == 1, true);
    }

private:
    void installPartition(Layout layout, bool planar, bool subcycle, bool overlap, bool keepIndex) {
        overlap_ = overlap;
        layout_ = std::move(layout);
        plan_ = ExchangePlanD<D>(layout_, width_, validateLayout(layout_, width_, levels_), false);
        if (!keepIndex) plan_.index = {};
        if (planar && D > 1) {
            std::erase_if(plan_.interfaces, [](Interface const& face) { return face.axis != 0; });
        }
        // Decide globally before Partition discards faces belonging to
        // other ranks. A cut transverse to a planar beam needs no exchange.
        auto owners = distributed::partition<D>(layout_, levels_, distributed::sites(), subcycle);
        sharedFaces_ = std::ranges::any_of(plan_.interfaces, [&](Interface const& face) {
            return owners[face.left.patch] != owners[face.right.patch];
        });
        // Even an empty resident owner must observe a rejected step.
        vote_ = sharedFaces_ || (keepIndex && distributed::sites() > 1);
        partition_.emplace(layout_, plan_, std::move(owners));
        plan_.interfaces.shrink_to_fit();
        current_.resize(size());
        pending_.resize(size());
        for (size_t p = 0; p < size(); ++p) {
            current_[p].resize(owns(p) ? layout_[p].box.volume() : partition_->ghostCount(p));
        }
    }

public:
    int baseWidth() const { return width_; }
    int maxLevel() const { return levels_; }
    // Available on serial and resident meshes. Transient transport
    // workers release their lookup after planning the halo exchange.
    LayoutIndex<D> const &spatialIndex() const { return plan_.index; }
    size_t owner(size_t p) const { return partition_ ? partition_->owner(p) : 0; }
    Layout const& layout() const { return layout_; }
    bool owns(size_t p) const { return !partition_ || partition_->owns(p); }
    size_t payloadBytes() const { return partition_ ? partition_->bytes : 0; }
    size_t packets() const { return partition_ ? partition_->packets : 0; }
    size_t size() const { return layout_.size(); }
    PatchBox<D> const& region(size_t p) const { return layout_[p]; }
    std::vector<State>& state(size_t p) { return current_[p]; }
    std::vector<State> const& state(size_t p) const { return current_[p]; }
    int lastFineSteps() const { return fineSteps_; }
    size_t lastCellUpdates() const { return updates_; }

    // The owner of each endpoint tags only its own cells. The other
    // endpoint can be a compact ghost, so exchange just the scalar energy.
    void visitEnergyFaces(auto const &visit) {
        if (!partition_) throw std::logic_error("Missing radiation partition");
        if (sharedFaces_) {
            partition_->halos(0, layout_, 1, 0, [&](Cell c, bool, auto const &copy) {
                copy(current_[c.patch][c.index][energy]);
            });
        }
        for (size_t p = 0; p < size(); ++p) {
            if (!owns(p)) continue;
            auto const &box = layout_[p].box;
            for (int d = 0; d < D; ++d) {
                int const stride = box.strides()[d];
                forEach(box.shrink(d, {0, 1}), [&](Point x) {
                    int const i = box.flatten(x);
                    visit(Cell{int(p), i}, Cell{int(p), i + stride});
                });
            }
        }
        for (auto const &face : plan_.interfaces) visit(face.left, face.right);
    }

    bool adapt(double threshold, double energyScale = 0) {
        if (partition_) {
            throw std::logic_error("Gather radiation patches before adapting");
        }
        if (!levels_) {
            return false;
        }
        if (!(threshold > 0 && std::isfinite(threshold) && energyScale >= 0 &&
                std::isfinite(energyScale))) {
            throw std::invalid_argument("Invalid radiation refinement criterion");
        }
        // One marker per cell avoids appending six copies of each jump.
        std::vector<std::vector<unsigned char>> marks(size());
        auto const mark = [&](Cell a, Cell b) {
            double const ua = current_[a.patch][a.index][energy];
            double const ub = current_[b.patch][b.index][energy];
            if (ua == ub) {
                return;    // Includes two adjacent vacuum cells.
            }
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

    // c=1. Default to the unit slab or [-1,1]^3. Keep the reference CFL and
    // dimensionality of each uniform driver, including the planar front.
    double advance(double remaining, TimeStepping method, double chi, double ratio, bool planar,
        auto const& check, double time = 0., double length = D == 1 ? 1. : 2.) {
        OCTOII_APEX_PHASE(advanceTime, "radiation.advance");
        if (layout_.empty() || !(length > 0 && std::isfinite(length) &&
                remaining > 0 && chi >= 0 && ratio >= 1 &&
                std::isfinite(remaining) && std::isfinite(chi) && std::isfinite(ratio))) {
            throw std::invalid_argument("Invalid radiation hierarchy or time step");
        }
        int const axes = planar ? 1 : D;
        int lo = levels_, hi = 0;
        for (auto const& patch : layout_) {
            lo = std::min(lo, patch.level);
            hi = std::max(hi, patch.level);
        }
        bool const local = method == TimeStepping::subcycle && lo < hi;
        auto const dx = [&](int l) { return length / (width_ * refinementPower(l)); };
        int const base = local ? lo : hi;
        double const cfl = D == 1 ? 0.4 : 0.8 / axes;
        double const dt = std::min(remaining, cfl * dx(base) * ratio);
        if (!(time + dt > time)) {
            throw std::runtime_error("Adaptive radiation step stalled");
        }
        // Patches at a level share these factors for the entire coarse step.
        // Preserve the uniform solver's rounding of the scattering denominator.
        struct LevelStep {
            double spacing, courant, coarseCourant;
            radiation::ScatteringFactors scattering;
            int stride;    // Fine ticks per update at this level.
        };
        std::array<LevelStep, maxLevels + 1> factors;
        double const reduced = dt / ratio;
        double const volumeFraction = lo < hi ? 1. / refinementPower(D) : 1.;
        for (int l = lo; l <= hi; ++l) {
            double const step = local ? reduced / refinementPower(l - lo) : reduced;
            double const spacing = dx(l);
            double const courant = step / spacing;
            factors[l] = {spacing, courant, courant * volumeFraction,
                radiation::scatteringFactors(chi * step),
                local ? refinementPower(hi - l) : 1};
        }
        int const ticks = factors[lo].stride;
        if (local) {
            rollback_.resize(size());
        }
        auto const first = [&](int tick) {
            return local ? firstActiveLevel(tick, lo, hi) : lo;
        };
        // Discard derived data on return or rollback. Inactive coarse cells
        // keep their boundary tensors until the next start of their level.
        struct Empty {};
        std::conditional_t<twoMoment, Empty, std::vector<Boundary>> boundary;
        // Interior faces read only owned current states and write pending
        // states. Imported current states are needed by interfaces below.
        auto const interiors = [&](int start) {
            OCTOII_APEX_PHASE(interiorTime, "radiation.interior");
            // Allocate inside checkedStep so a failure participates in the vote.
            if constexpr (!twoMoment) boundary.resize(size());
            forPatches(size(), [&](size_t p) {
                auto const& [level, box] = layout_[p];
                if (level >= start && owns(p)) {
                    auto const& step = factors[level];
                    if constexpr (twoMoment) {
                        interior(box, axes, current_[p], pending_[p], step.courant, chi * step.spacing);
                    } else {
                        interior(box, axes, current_[p], pending_[p], step.courant, boundary[p]);
                    }
                }
            });
        };
        auto const update = [&](int start, int finish) {
            OCTOII_APEX_PHASE(facesTime, "radiation.faces");
            // Ghost indices are unique per receiving locality. Wait for the
            // import to finish, even when interiors overlapped the exchange.
            if constexpr (!twoMoment) {
                if (sharedFaces_) {
                    forPatches(size(), [&](size_t p) {
                        if (!owns(p) && layout_[p].level >= start && !current_[p].empty())
                            boundary[p].fit(current_[p]);
                    });
                }
            }
            // The two increments use the same fine subface and time interval.
            // Dividing by the coarse volume scales its weight by r^-D.
            // During subcycling, hold the coarse state fixed over r fine steps.
            faces_.forFaces(layout_, plan_.interfaces, [&](Interface const& face, size_t) {
                auto const [a, i] = face.left;
                auto const [b, j] = face.right;
                int const left = layout_[a].level, right = layout_[b].level;
                int const level = std::max(left, right);
                if (level < start || face.axis >= axes) {
                    return;
                }
                auto const value = [&] {
                    if constexpr (twoMoment) {
                        double const tau = 0.5 * chi * (factors[left].spacing + factors[right].spacing);
                        return flux(current_[a][i], current_[b][j], face.axis, tau);
                    } else {
                        return flux(current_[a][i], current_[b][j], face.axis,
                            boundary[a].at(i), boundary[b].at(j));
                    }
                }();
                auto const &step = factors[level];
                // Both owners solve a shared face in the same orientation.
                // Apply only the local increment, avoiding a return message.
                if (owns(a)) {
                    double const factor = left < right ? step.coarseCourant : step.courant;
                    for (size_t f = 0; f < value.size(); ++f) {
                        pending_[a][i][f] -= factor * value[f];
                    }
                }
                if (owns(b)) {
                    double const factor = right < left ? step.coarseCourant : step.courant;
                    for (size_t f = 0; f < value.size(); ++f) {
                        pending_[b][j][f] += factor * value[f];
                    }
                }
            });
            OCTOII_APEX_NEXT(facesTime, "radiation.source");
            forPatches(size(), [&](size_t p) {
                int const level = layout_[p].level;
                if (level >= finish && owns(p)) {
                    auto const scattering = factors[level].scattering;
                    for (auto& u : pending_[p]) {
                        if (chi > 0) {
                            scatter(u, scattering);
                        }
                        check(u);
                    }
                }
            });
        };
        size_t updates = 0;
        for (int tick = 0; tick < ticks; ++tick) {
            int const start = first(tick), finish = first(tick + 1);
            try {
                checkedStep(start, [&] { interiors(start); }, [&] { update(start, finish); });
            } catch (...) {
                // Earlier fine ticks may already have committed. Restore
                // only patches that completed at least one such tick.
                for (size_t p = 0; tick && p < size(); ++p) {
                    if (owns(p) && tick >= factors[layout_[p].level].stride) {
                        current_[p].swap(rollback_[p]);
                    }
                }
                throw;
            }
            // Swap only after every participating patch has passed its check.
            for (size_t p = 0; p < size(); ++p) {
                auto const& [level, box] = layout_[p];
                if (level >= finish) {
                    updates += box.volume();
                    if (owns(p)) {
                        if (tick + 1 < ticks && tick + 1 == factors[level].stride) {
                            current_[p].swap(rollback_[p]);
                        }
                        current_[p].swap(pending_[p]);
                    }
                }
            }
        }
        fineSteps_ = ticks;
        updates_ = updates;
        return dt;
    }
};

}    // namespace amr
