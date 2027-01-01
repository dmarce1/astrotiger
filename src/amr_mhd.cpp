#include <algorithm>
#include <array>
#include <atomic>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <exception>
#include <experimental/simd>
#include <iterator>
#include <limits>
#include <memory>
#include <stdexcept>
#include <tuple>
#include <unordered_map>
#include <utility>

#include "amr_collectives.hpp"
#include "amr_mhd.hpp"
#include "amr_ownership.hpp"
#include "amr_partition.hpp"
#include "amr_simd.hpp"
#include "amr_transfer.hpp"
#ifdef OCTOII_CUDA
#include "cuda_backend.hpp"
#include "cuda_mhd_basis.hpp"
#include "cuda_mhd_faces.hpp"
#include "cuda_mhd_schedule.hpp"
#endif
#include "dg/dg_transforms.hpp"
#include "runge_kutta.hpp"
#include "weno_mhd.hpp"

namespace amr {
namespace {
    constexpr auto lobatto = Quadrature::gaussLobatto;
    struct BadState : std::runtime_error {
        BadState()
          : std::runtime_error("Nonphysical patch MHD state") {}
    };

    template <int D, int Q>
    constexpr int stride(int d) {
        return ipow(Q, D - 1 - d);
    }

    template <int D, int Q>
    constexpr int tensorIndex(int m) {
        int t = 0;
        for (int l : dg_detail::gradedPowers<D, Q - 1>[m])
            t = Q * t + l;
        return t;
    }

    // Evaluate the full magnetic polynomial at Lobatto points, including a
    // half-face mapped to its parent. The top normal mode is absent from the
    // fluid basis but needed on the two sides of every mortar.
    template <int D, int Q>
    auto evaluate(std::array<double, ipow(Q, D)> modes, int half = -1) {
        using Mat = dg_detail::QuadratureMatrices<Q, Q, lobatto>;
        static constexpr auto child = [] {
            std::array<dg_detail::Matrix<Q>, 2> m{};
            for (int side = 0; side < 2; ++side)
                for (int i = 0; i < Q; ++i)
                    for (int k = 0; k < Q; ++k)
                        m[side][i][k] =
                            dg_detail::legendre(k, (Mat::Points::nodes[i] + 2 * side - 1) / 2);
            return m;
        }();
        // Fixed strides let the small tangential sweeps run in place.
#pragma GCC unroll 3
        for (int d = 0; d < D; ++d) {
            int const s = stride<D, Q>(d), lines = ipow(Q, d);
            auto *x = modes.data();
            if (half < 0)
                dg_detail::sweep<Mat::synthesis>(lines, s, x, x);
            else if (half & (1 << d))
                dg_detail::sweep<child[1]>(lines, s, x, x);
            else
                dg_detail::sweep<child[0]>(lines, s, x, x);
        }
        return modes;
    }

    int facePart(int axis, int d, int subface) {
        int const tangent = d - int(d > axis);
        if (refinementRatio() == 2)
            return (subface >> tangent) & 1;
        return subface / refinementPower(tangent) % refinementRatio();
    }
    int faceChild(int axis, int sign, int subface) {
        int const r = refinementRatio();
        int const lower = refinementPower(axis);
        int const normal = sign > 0 ? r - 1 : 0;
        return subface % lower + (normal + r * (subface / lower)) * lower;
    }
}    // namespace

template <int D, int N>
MHD<D, N>::MHD(int width, int levels, LayoutMode mode, int blockSize, double magneticDiffusivity)
  : first_(0)
  , last_(0)
  , width_(width)
  , levels_(levels)
  , mode_(mode)
  , blockSize_(blockSize)
  , ct_(State::useCT())
  , diffusivity_(magneticDiffusivity) {
    if (!(std::isfinite(diffusivity_) && diffusivity_ >= 0))
        throw std::invalid_argument("Magnetic diffusivity must be finite and nonnegative");
    auto const &hydro = getOptions().hydro;
    if (diffusivity_ && (!ct_ || hydro.reconstruction != "modal" || hydro.integrator != "rk"))
        throw std::invalid_argument("Resistive MHD requires modal DG, CT and RK");
    // Restarts bypass makeLayout and use blockSize to bound the patch count.
    if (width < 2 || !fitsHierarchy<D>(width, levels) ||
        blockSize < 2 || blockSize % 2 || width % blockSize)
        throw std::invalid_argument("Invalid patch MHD domain");
}

template <int D, int N>
size_t MHD<D, N>::cells() const {
    size_t n = 0;
    for (auto const &b : layout_)
        n += b.box.volume();
    return n;
}

template <int D, int N>
size_t MHD<D, N>::coarseFineFaces() const {
    return std::ranges::count_if(plan_.interfaces, [](auto const &f) { return f.half >= 0; });
}

template <int D, int N>
void MHD<D, N>::configure(Layout const &layout) {
#ifdef OCTOII_CUDA
    scratch_.value.reset();
#endif
    local_ = {};
    owners_.clear();
    ownerSites_ = 0;
    traffic_ = {};
    lastFineSteps_ = 0;
    lastCellUpdates_ = 0;
    prediction_.clear();
    predictorA_.clear();
    saved_.clear();
    savedA_.clear();
    rhs_.clear();
    emf_.clear();
    auto index = validateLayout(layout, width_, levels_);
    if (mode_ == LayoutMode::octree) {
        for (auto const &patch : layout)
            for (int d = 0; d < D; ++d)
                if (blockSize_ < 2 || patch.box.span(d) != blockSize_ ||
                    patch.box.lowerBound(d) % blockSize_)
                    throw std::invalid_argument("MHD tree requires aligned fixed-size blocks");
    }
    // The limiter reads only cell averages by location. The CT edge map
    // and the face solver do not need a second table of limiter ghosts.
    plan_ = ExchangePlanD<D>(layout, width_, std::move(index), false);
    layout_ = layout;
    u_.resize(size());
    if (ct_) {
        a_.resize(size());
        if (levels_ && refinementRatio() != 2 && childMaps_.empty()) {
            childMaps_.reserve(refinementRatio());
            for (int i = 0; i < refinementRatio(); ++i)
                childMaps_.emplace_back(i, refinementRatio());
        }
        buildEdges();
    }
}

// Four incident quadrants define one electric edge. Find its first
// coarsest owner before emitting any finer segments. Interior hanging
// edges are constrained by a coarse face and have no independent solve.
template <int D, int N>
void MHD<D, N>::buildEdges() {
    edges_.clear();
    int const r = refinementRatio();
    for (int p = 0; p < int(size()); ++p) {
        auto const &[level, box] = region(p);
        int const n = width_ * refinementPower(level);
        forEach(box, [&](Point const &x) {
            for (int i = 0; i < D; ++i)
                for (int j = i + 1; j < D; ++j) {
                    for (int corner = 0; corner < 4; ++corner) {
                        // A quadrant bit identifies the incident cell whose
                        // upper endpoint in that direction touches the edge.
                        auto const incident = [&](int q) {
                            Point y = x;
                            y[i] = (x[i] + (corner & 1) - (q & 1) + n) % n;
                            y[j] = (x[j] + (corner >> 1) - (q >> 1) + n) % n;
                            return y;
                        };
                        std::array<Cell, 4> cells;
                        int owner = -1;
                        for (int q = 0; q < 4; ++q) {
                            cells[q] = plan_.locate(layout_, level, incident(q));
                            int const delta = region(cells[q].patch).level - level;
                            if (delta < 0) {
                                owner = -1;
                                break;
                            }
                            if (!delta && owner < 0) {
                                owner = q;
                                if (owner != corner)
                                    break;
                            }
                        }
                        if (owner != corner)
                            continue;
                        for (int q = 0; q < 4; ++q) {
                            int const slot = Basis::index(i, j, N * (q & 1), N * (q >> 1));
                            if (region(cells[q].patch).level == level) {
                                edges_.push_back({cells[q], slot, -1});
                                continue;
                            }
                            auto const y = incident(q);
                            Point z;
                            z[i] = r * y[i] + (r - 1) * (q & 1);
                            z[j] = r * y[j] + (r - 1) * (q >> 1);
                            if constexpr (D == 2) {
                                edges_.push_back({plan_.locate(layout_, level + 1, z), slot, -1});
                            } else {
                                for (int k = 0; k < r; ++k) {
                                    z[3 - i - j] = r * y[3 - i - j] + k;
                                    edges_.push_back({plan_.locate(layout_, level + 1, z), slot, k});
                                }
                            }
                        }
                    }
                }
        });
    }
}

template <int D, int N>
void MHD<D, N>::synchronize(
    Potentials &values, TraceAction action, int level, bool mixedOnly) const {
    bool const electric = action == TraceAction::electric || action == TraceAction::hanging;
    // Checkpoint validation uses the same trace map without modifying data.
    // A patchwise gauge offset can pass a curl-only check, then pollute B
    // when the next stage imposes the shared potential.
    auto const transfer = [action](auto source, auto destination) {
        if (action == TraceAction::verify) {
            for (int k = 0; k < Basis::depth; ++k) {
                double const tol = 128 * std::numeric_limits<double>::epsilon() *
                    std::max(1., std::abs(source[k]));
                if (!(std::abs(source[k] - destination[k]) <= tol))
                    throw std::runtime_error("Incompatible potential traces in AMR checkpoint");
            }
        } else {
            std::copy_n(source, Basis::depth, destination);
        }
    };
    using Line = std::array<double, Basis::depth>;
    // A single face flux supplies both same-level traces during evolution.
    // On remapping choose the same copy even when roundoff differs.
    if (!electric && !mixedOnly)
        faces([&](Interface const &f) {
            if (f.half >= 0 || (level >= 0 && region(f.left.patch).level != level))
                return;
            auto const &l = values[f.left.patch][f.left.index];
            auto &r = values[f.right.patch][f.right.index];
            for (int t = 0; t < D; ++t)
                if (t != f.axis) {
                    for (int m = 1; m < N; ++m) {
                        auto const idx = [&](int e) {
                            return f.axis < t ? Basis::index(f.axis, t, e, m) :
                                                Basis::index(t, f.axis, m, e);
                        };
                        transfer(l.begin() + idx(N), r.begin() + idx(0));
                    }
                }
        });
    // For A the coarsest trace is authoritative. For dA/dt accumulate
    // one quarter from each quadrant, integrating split segments first.
    size_t first = 0;
    while (action != TraceAction::hanging && first < edges_.size()) {
        size_t end = first;
        Line common{};
        int quadrants = 0;
        int lowest = levels_ + 1, highest = -1;
        while (quadrants < 4) {
            auto const &e = edges_[end++];
            if (e.completesQuadrant())
                ++quadrants;
            auto const &p = values[e.cell.patch][e.cell.index];
            if (!electric) {
                int const l = region(e.cell.patch).level;
                highest = std::max(highest, l);
                if (l <= lowest) {
                    lowest = l;
                    std::copy_n(p.begin() + e.slot, Basis::depth, common.begin());
                }
            } else {
                Line term;
                std::copy_n(p.begin() + e.slot, Basis::depth, term.begin());
                if constexpr (D == 3)
                    if (e.half >= 0)
                        term = restrictChild<1, N>(term, e.half);
                for (int k = 0; k < Basis::depth; ++k)
                    common[k] += 0.25 * term[k];
            }
        }
        if (!electric && ((level >= 0 && highest != level) || (mixedOnly && highest == lowest))) {
            first = end;
            continue;
        }
        for (; first < end; ++first) {
            auto const &e = edges_[first];
            if (level >= 0 && region(e.cell.patch).level != level)
                continue;
            auto line = common;
            if constexpr (D == 3)
                if (e.half >= 0)
                    line = prolong<1, N>(line, e.half);
            auto &p = values[e.cell.patch][e.cell.index];
            transfer(line.begin(), p.begin() + e.slot);
        }
    }

    // Constrain the complete tangential potential, including all hanging
    // edges. Differentiating along the face now gives the *same polynomial*
    // for B_n on either side, rather than just the same integrated flux.
    for (auto const &f : plan_.interfaces)
        if (f.half >= 0) {
            bool const left = region(f.left.patch).level < region(f.right.patch).level;
            Cell const coarse = left ? f.left : f.right, fine = left ? f.right : f.left;
            if (level >= 0 && region(fine.patch).level != level)
                continue;
            int const child = faceChild(f.axis, left ? 1 : -1, f.half);
            auto &dst = values[fine.patch][fine.index];
            for (int t = 0; t < D; ++t)
                if (t != f.axis) {
                    auto const sub = Basis::prolongTrace(
                        values[coarse.patch][coarse.index], f.axis, t, child, childMaps_);
                    for (int m = 0; m <= N; ++m) {
                        int const e = left ? 0 : N;
                        int const idx = f.axis < t ? Basis::index(f.axis, t, e, m) :
                                                    Basis::index(t, f.axis, m, e);
                        transfer(sub.begin() + m * Basis::depth, dst.begin() + idx);
                    }
                }
        }
}

template <int D, int N>
double MHD<D, N>::increment(Cell c, int f, int m, double s) const {
    auto const &a = prediction_[c.patch][c.index][f];
    if constexpr (N == 3) {
        if (m == 0) {
            return s * (a[0] + s * a[linear]);
        }
    }
    return s * a[m];
}

template <int D, int N>
auto MHD<D, N>::modes(Cell c) const -> Modes {
    Modes result;
    for (int f = 0; f < F; ++f) {
        result[f] = fieldModes(c, f);
    }
    return result;
}

template <int D, int N>
auto MHD<D, N>::fieldModes(Cell c, int f, double s) const -> std::array<double, M> {
    std::array<double, M> result;
    for (int m = 0; m < M; ++m) {
        result[m] = u_[c.patch][f][m][c.index];
    }
    // Only the evolved fields are requested at predictor times. CT
    // reconstructs its full magnetic polynomial separately in magnetic().
    if (s != 0) {
        for (int m = 0; m < linear; ++m) {
            result[m] += increment(c, f, m, s);
        }
    }
    return result;
}

template <int D, int N>
auto MHD<D, N>::magnetic(Cell c, double s) const -> Magnetic {
    if (ct_) {
        // A batch worker receives the already frozen potential in a_.
        auto const &base = s != 0 && ticks(c.patch) > 1 && !predictorA_.empty() ? predictorA_ : a_;
        auto field = Basis::curl(base[c.patch][c.index], background_, h(c.patch));
        if (s != 0) {
            for (int d = 0; d < D; ++d) {
                for (int m = 0; m < linear; ++m) {
                    field[d][tensorIndex<D, Q>(m)] += increment(c, 5 + d, m, s);
                }
            }
        }
        return field;
    }
    Magnetic field{};
    for (int d = 0; d < D; ++d)
        for (int m = 0; m < M; ++m)
            field[d][tensorIndex<D, Q>(m)] = u_[c.patch][5 + d][m][c.index];
    return field;
}

template <int D, int N>
void MHD<D, N>::projectMagnetic(int active, bool finishStage) {
    if (!ct_)
        return;
    forPatches(size(), [&](int p) {
        if (active >= 0 && region(p).level != active)
            return;
        for (int c = 0; c < region(p).box.volume(); ++c) {
            auto const b = magnetic({p, c});
            // Close the RT2 modes after the shared potential traces are
            // final. Never filter a checkpoint, transfer or rollback.
            if constexpr (D == 3 && N == 3)
                if (finishStage)
                    Basis::minimizeInteriorEnergy(a_[p][c], b, h(p));
            for (int d = 0; d < D; ++d)
                for (int m = 0; m < M; ++m)
                    u_[p][5 + d][m][c] = b[d][tensorIndex<D, Q>(m)];
        }
        for (auto &m : u_[p][State::kPsi])
            m = 0.;
    });
}

template <int D, int N>
void MHD<D, N>::initialize(Profile const &initial, VectorPotential const &potential,
    Position const &background, bool limited) {
    setLimited(limited);
    background_ = background;
    configure(makeLayout<D>(width_, {}, mode_, blockSize_));
    forPatches(size(), [&](int p) {
        auto const &box = region(p).box;
        double const dx = h(p);
        for (auto &field : u_[p])
            for (auto &row : field)
                row.resize(box.volume());
        if (ct_)
            a_[p].resize(box.volume());
        forEach(box, [&](Point const &x) {
            int const c = box.flatten(x);
            Position center;
            for (int d = 0; d < D; ++d)
                center[d] = (x[d] + 0.5) * dx;
            if (ct_)
                a_[p][c] = Basis::project(potential, center, dx);
            std::array<std::array<double, ipow(N, D)>, F> samples;
            for (int q = 0; q < ipow(N, D); ++q) {
                auto y = getQuadraturePoint<double, D, N, Quadrature::gaussLegendre>(q);
                for (int d = 0; d < D; ++d)
                    y[d] = center[d] + 0.5 * dx * y[d];
                auto const state = initial(y);
                for (int f = 0; f < F; ++f)
                    samples[f][q] = state[f];
            }
            for (int f = 0; f < F; ++f)
                if (!staggered(f)) {
                    auto const a = dgAnalyze<double, D, N>(samples[f]);
                    for (int m = 0; m < M; ++m)
                        u_[p][f][m][c] = a[m];
                }
        });
    });
    if (ct_)
        synchronize(a_, TraceAction::potential);
    projectMagnetic();
    if (limited_)
        limit();
    checkNodes();
}

template <int D, int N>
void MHD<D, N>::restore(Layout const &layout, std::span<Fields> fields, bool,
    Position const &background, Potentials potentials, RestoreProjection projection) {
    MHD restored(width_, levels_, mode_, blockSize_, diffusivity_);
    restored.ct_ = ct_;
    restored.weno_ = weno_;
    restored.limited_ = limited_;
    restored.background_ = background;
    restored.configure(layout);
    if (fields.size() != layout.size() || (ct_ && potentials.size() != layout.size()))
        throw std::invalid_argument("Missing MHD checkpoint patches");
    for (size_t p = 0; p < layout.size(); ++p) {
        size_t const count = layout[p].box.volume();
        if (ct_ && potentials[p].size() != count)
            throw std::invalid_argument("Invalid potential count");
        for (auto const &field : fields[p])
            for (auto const &row : field)
                if (row.size() != count)
                    throw std::invalid_argument("Invalid MHD checkpoint cell count");
        restored.u_[p] = std::move(fields[p]);
    }
    restored.a_ = std::move(potentials);
    if (ct_)
        restored.synchronize(restored.a_, TraceAction::verify);
    // A valid normal trace alone cannot detect a changed mean background.
    // Validate the redundant magnetic projection before using the curl.
    if (ct_)
        for (int p = 0; p < int(layout.size()); ++p)
            for (int c = 0; c < layout[p].box.volume(); ++c) {
                if (projection == RestoreProjection::retainValidated)
                    for (int m = 0; m < M; ++m)
                        if (restored.u_[p][State::kPsi][m][c] != 0)
                            throw std::runtime_error("Nonzero CT psi in AMR checkpoint");
                auto const b = restored.magnetic({p, c});
                for (int d = 0; d < D; ++d)
                    for (int m = 0; m < M; ++m) {
                        double const computed = b[d][tensorIndex<D, Q>(m)];
                        double const stored = restored.u_[p][5 + d][m][c];
                        double const tol = 256 * std::numeric_limits<double>::epsilon() *
                            std::max(1., std::abs(computed));
                        if (!std::isfinite(computed) || !std::isfinite(stored) ||
                            std::abs(computed - stored) > tol)
                            throw std::runtime_error(
                                "Inconsistent magnetic projection in AMR checkpoint");
                    }
            }
    // The RT2 energy correction changes only unresolved modes in exact
    // arithmetic. Repeating the curl afterwards can still round the saved
    // low modes differently. Keep the validated v18 endpoint bit for bit.
    if (projection == RestoreProjection::recompute)
        restored.projectMagnetic();
    // Keep the absolute trace tolerance and allow roundoff in the two
    // independently evaluated traces, on the scale of each face node.
    if (ct_ && !(restored.normalJump(256 * std::numeric_limits<double>::epsilon()) < 1.e-9))
        throw std::runtime_error("Incompatible magnetic traces in AMR checkpoint");
    restored.checkNodes();
    *this = std::move(restored);
}

template <int D, int N>
auto MHD<D, N>::sample(int level, Point x) const -> Sample {
    auto const c = plan_.locate(layout_, level, x);
    int const source = region(c.patch).level;
    Sample result;
    if (source > level) {
        int const children = refinementPower(D);
        for (int child = 0; child < children; ++child) {
            auto const fine = sample(level + 1, childPoint(x, child));
            for (int f = 0; f < F; ++f)
                if (!staggered(f)) {
                    auto const v = restrictChild<D, N>(fine.u[f], child);
                    for (int m = 0; m < M; ++m)
                        result.u[f][m] += v[m];
                }
            if (ct_) {
                auto const v = Basis::restrictChild(fine.a, child, childMaps_);
                for (size_t k = 0; k < v.size(); ++k)
                    result.a[k] += v[k];
            }
        }
    } else {
        result.u = modes(c);
        if (ct_)
            result.a = a_[c.patch][c.index];
        for (int l = source + 1; l <= level; ++l) {
            auto descendant = x;
            int const scale = refinementPower(level - l);
            for (auto &k : descendant)
                k /= scale;
            int const child = childIndex(descendant);
            for (int f = 0; f < F; ++f)
                if (!staggered(f))
                    result.u[f] = prolong<D, N>(result.u[f], child);
            if (ct_)
                result.a = Basis::prolong(result.a, child, childMaps_);
        }
    }
    return result;
}

template <int D, int N>
bool MHD<D, N>::regrid(Layout const &layout, std::function<void()> const &beforeChange) {
    if (std::equal(layout_.begin(), layout_.end(), layout.begin(), layout.end(),
            [](auto const &a, auto const &b) { return a.level == b.level && a.box == b.box; })) {
        return false;
    }
    if (beforeChange)
        beforeChange();
    // Prolong only freshly reconstructed polynomials. Callers may have
    // modified the public state since the last step or checkpoint.
    if (weno_)
        checkNodes();
    MHD target(width_, levels_, mode_, blockSize_, diffusivity_);
    target.ct_ = ct_;
    target.weno_ = weno_;
    target.limited_ = limited_;
    target.background_ = background_;
    target.configure(layout);
    forPatches(layout.size(), [&](size_t p) {
        auto const &[level, box] = layout[p];
        auto &u = target.u_[p];
        for (auto &field : u)
            for (auto &row : field)
                row.resize(box.volume());
        if (ct_)
            target.a_[p].resize(box.volume());
        forEach(box, [&](Point const &x) {
            auto const cell = sample(level, x);
            int const c = box.flatten(x);
            for (int f = 0; f < F; ++f)
                for (int m = 0; m < M; ++m)
                    u[f][m][c] = cell.u[f][m];
            if (ct_)
                target.a_[p][c] = cell.a;
        });
    });
    if (ct_)
        target.synchronize(target.a_, TraceAction::potential);
    target.projectMagnetic();
    target.checkNodes();
    *this = std::move(target);
    return true;
}

template <int D, int N>
auto MHD<D, N>::nodes(Cell c, double s) const -> Nodes {
    Nodes values{};
    for (int f = 0; f < F; ++f)
        if (!staggered(f))
            values[f] = dgSynthesize<double, D, N, lobatto>(fieldModes(c, f, s));
    if (ct_) {
        auto const b = magnetic(c, s);
        for (int d = 0; d < D; ++d)
            values[5 + d] = evaluate<D, Q>(b[d]);
    }
    return values;
}

template <int D, int N>
auto MHD<D, N>::trace(Cell c, int axis, int side, int half, double s) const -> Face {
    Face result{};
    auto const face = dg::toFace(axis, side);
    for (int f = 0; f < F; ++f)
        if (!staggered(f)) {
            auto v = dgTrace<double, D, N>(face, fieldModes(c, f, s));
            if (half >= 0)
                v = prolong<D - 1, N>(v, half);
            result[f] = dgSynthesize<double, D - 1, N, lobatto>(v);
        }
    if (ct_) {
        auto const b = magnetic(c, s);
        for (int d = 0; d < D; ++d) {
            auto const v = dgTrace<double, D, Q, Degree::tensor>(face, b[d]);
            result[5 + d] = half >= 0 && !childMaps_.empty() ?
                Basis::evaluateTrace(v, half, childMaps_) : evaluate<D - 1, Q>(v, half);
        }
    }
    return result;
}

template <int D, int N>
double MHD<D, N>::maxMagneticDivergence() const {
    double worst = 0;
    for (int p = 0; p < int(size()); ++p)
        for (int c = 0; c < region(p).box.volume(); ++c) {
            auto const field = magnetic({p, c});
            std::array<double, ipow(Q, D)> div{};
            for (int d = 0; d < D; ++d) {
                int const s = stride<D, Q>(d);
                for (int m = 0; m < int(div.size()); ++m) {
                    int const k = m / s % Q;
                    for (int l = k - 1; l >= 0; l -= 2)
                        div[m + (l - k) * s] += (2 * l + 1) * field[d][m];
                }
            }
            for (double v : div) {
                if (!std::isfinite(v))
                    return std::numeric_limits<double>::infinity();
                worst = std::max(worst, std::abs(v) * 2 / h(p));
            }
        }
    return worst;
}

template <int D, int N>
double MHD<D, N>::maxNormalJump() const {
    return normalJump(0);
}

template <int D, int N>
void MHD<D, N>::measureCT(typename CTChecks::Maxima &maxima) const {
    ++maxima.count;
    maxima.divergence = std::max(maxima.divergence, maxMagneticDivergence());
    maxima.jump = std::max(maxima.jump, normalJump(0, &maxima.coarseFineJump));
}

template <int D, int N>
double MHD<D, N>::normalJump(double relativeTolerance, double *coarseFine) const {
    double worst = 0;
    faces([&](Interface const &f) {
        int const d = f.axis;
        auto const side = [&](Cell c, int sign, Cell other) {
            int const half = region(c.patch).level < region(other.patch).level ? f.half : -1;
            if (!ct_ && half >= 0 && refinementRatio() != 2) {
                // GLM evolves every magnetic component in the ordinary fluid basis.
                auto const v = dgTrace<double, D, N>(dg::toFace(d, sign), fieldModes(c, 5 + d));
                return dgSynthesize<double, D - 1, N, lobatto>(prolong<D - 1, N>(v, half));
            }
            auto const v =
                dgTrace<double, D, Q, Degree::tensor>(dg::toFace(d, sign), magnetic(c)[d]);
            return half >= 0 && !childMaps_.empty() ?
                Basis::evaluateTrace(v, half, childMaps_) : evaluate<D - 1, Q>(v, half);
        };
        auto const l = side(f.left, 1, f.right), r = side(f.right, -1, f.left);
        for (size_t q = 0; q < l.size(); ++q) {
            double const jump = std::abs(l[q] - r[q]);
            double const scale = std::max(std::abs(l[q]), std::abs(r[q]));
            double const residual = std::isfinite(jump) ? jump - relativeTolerance * scale :
                                                         std::numeric_limits<double>::infinity();
            worst = std::max(worst, residual);
            if (coarseFine && f.half >= 0)
                *coarseFine = std::max(*coarseFine, residual);
        }
    });
    return worst;
}

template <int D, int N>
std::array<double, 8> MHD<D, N>::totals() const {
    std::array<double, 8> result{};
    for (int p = 0; p < int(size()); ++p) {
        double const dx = h(p);
        double const volume = D == 2 ? dx * dx : dx * dx * dx;
        for (int f = 0; f < 8; ++f)
            result[f] += u_[p][f][0].sum() * volume;
    }
    return result;
}

// Keep the template definitions together for the explicit instantiations below.
#include "amr_mhd/ohmic.ipp"
#include "amr_mhd/flux.ipp"
#include "amr_mhd/device.ipp"
#include "amr_mhd/admissibility.ipp"
#include "amr_mhd/owner_faces.ipp"
#include "amr_mhd/owner_edges.ipp"
#include "amr_mhd/patch_terms.ipp"
#include "amr_mhd/stepping.ipp"

template <int D, int N>
bool MHD<D, N>::adapt(double threshold, std::function<void()> const &beforeChange) {
    if (levels_ == 0) {
        return false;
    }
    if (!(threshold > 0 && std::isfinite(threshold))) {
        throw std::invalid_argument("AMR threshold must be finite and positive");
    }
    std::vector<std::vector<Point>> tags(levels_);
    auto const tag = [&](Cell cell, bool refine) {
        auto const &[level, box] = region(cell.patch);
        Point x;
        int i = cell.index;
        for (int d = D - 1; d >= 0; --d) {
            int const n = int(box.span(d));
            x[d] = box.lowerBound(d) + i % n;
            i /= n;
        }
        // Keep existing refinement for weaker jumps than those that trigger it.
        if (level > 0) {
            tags[level - 1].push_back(parent(x));
        }
        if (refine && level < levels_) {
            tags[level].push_back(x);
        }
    };
    auto const compare = [&](Cell a, Cell b) {
        auto const &u = state(a.patch);
        auto const &v = state(b.patch);
        auto const jump = [&](double l, double r) { return std::abs(r - l) / std::max(l, r); };
        double const indicator =
            std::max(jump(u.getDensity()[0][a.index], v.getDensity()[0][b.index]),
                jump(u.getEnergy()[0][a.index], v.getEnergy()[0][b.index]));
        if (indicator >= 0.5 * threshold) {
            tag(a, indicator >= threshold);
            tag(b, indicator >= threshold);
        }
    };
    faces([&](Interface const &face) { compare(face.left, face.right); });
    return regrid(makeLayout<D>(width_, std::move(tags), mode_, blockSize_), beforeChange);
}

template class MHD<2, 2>;
template class MHD<2, 3>;
template class MHD<3, 3>;
}    // namespace amr
