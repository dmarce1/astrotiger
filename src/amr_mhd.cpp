#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <iterator>
#include <limits>
#include <memory>
#include <stdexcept>
#include <tuple>
#include <utility>

#include "amr_collectives.hpp"
#include "amr_mhd.hpp"
#include "amr_partition.hpp"
#include "amr_simd.hpp"
#include "amr_transfer.hpp"
#ifdef ASTROTIGER_CUDA
#include "cuda_backend.hpp"
#include "cuda_mhd_basis.hpp"
#include "cuda_mhd_faces.hpp"
#include "cuda_mhd_schedule.hpp"
#endif
#include "dg/dg_transforms.hpp"
#include "runge_kutta.hpp"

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

    int faceBit(int axis, int d, int half) {
        return (half >> (d - int(d > axis))) & 1;
    }
    int faceChild(int axis, int sign, int half) {
        int const lo = (1 << axis) - 1;
        return (half & lo) | ((half & ~lo) << 1) | ((sign > 0) << axis);
    }
}    // namespace

template <int D, int N>
MHD<D, N>::MHD(int width, int levels, LayoutMode mode, int blockSize)
  : first_(0)
  , last_(0)
  , width_(width)
  , levels_(levels)
  , mode_(mode)
  , blockSize_(blockSize)
  , ct_(State::useCT()) {
    // Restarts bypass makeLayout and use blockSize to bound the patch count.
    if (levels < 0 || levels > 14 || width < 2 || width > (32768 >> levels) ||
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
#ifdef ASTROTIGER_CUDA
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
        buildEdges();
    }
}

// Four incident quadrants define one electric edge. A coarse edge in
// 3D can have two fine segments in a quadrant. Interior hanging edges
// are dependent on a coarse face and never own an independent solve.
template <int D, int N>
void MHD<D, N>::buildEdges() {
    edges_.clear();
    for (int p = 0; p < int(size()); ++p) {
        auto const &[level, box] = region(p);
        int const n = width_ << level;
        forEach(box, [&](Point const &x) {
            for (int i = 0; i < D; ++i)
                for (int j = i + 1; j < D; ++j) {
                    for (int corner = 0; corner < 4; ++corner) {
                        // Quadrant bits indicate that the incident cell is
                        // on the low side (its upper endpoint meets the edge).
                        std::array<Edge, 8> members;
                        int count = 0, owner = -1;
                        for (int q = 0; q < 4; ++q) {
                            Point y = x;
                            y[i] = (x[i] + (corner & 1) - (q & 1) + n) % n;
                            y[j] = (x[j] + (corner >> 1) - (q >> 1) + n) % n;
                            auto const cell = plan_.locate(layout_, level, y);
                            int const delta = region(cell.patch).level - level;
                            if (delta < 0) {
                                owner = -1;
                                break;
                            }
                            int const slot = Basis::index(i, j, N * (q & 1), N * (q >> 1));
                            if (!delta) {
                                if (owner < 0)
                                    owner = q;
                                if (owner != corner)
                                    break;
                                members[count++] = {cell, slot, -1};
                            } else {
                                Point z = childPoint(y, ((q & 1) << i) | ((q >> 1) << j));
                                if constexpr (D == 2) {
                                    members[count++] = {
                                        plan_.locate(layout_, level + 1, z), slot, -1};
                                } else {
                                    for (int side = 0; side < 2; ++side) {
                                        z[3 - i - j] = 2 * y[3 - i - j] + side;
                                        members[count++] = {
                                            plan_.locate(layout_, level + 1, z), slot, side};
                                    }
                                }
                            }
                        }
                        if (owner == corner)
                            edges_.insert(edges_.end(), members.begin(), members.begin() + count);
                    }
                }
        });
    }
}

template <int D, int N>
void MHD<D, N>::synchronize(
    Potentials &values, TraceAction action, int level, bool mixedOnly) const {
    bool const electric = action == TraceAction::electric;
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
    while (first < edges_.size()) {
        size_t end = first;
        Line common{};
        int quadrants = 0;
        int lowest = levels_ + 1, highest = -1;
        while (quadrants < 4) {
            auto const &e = edges_[end++];
            if (e.half != 0)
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
                        values[coarse.patch][coarse.index], f.axis, t, child);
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
    Position const &background, Potentials potentials) {
    MHD restored(width_, levels_, mode_, blockSize_);
    restored.ct_ = ct_;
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
                auto const b = restored.magnetic({p, c});
                for (int d = 0; d < D; ++d)
                    for (int m = 0; m < M; ++m) {
                        double const computed = b[d][tensorIndex<D, Q>(m)];
                        double const stored = restored.u_[p][5 + d][m][c];
                        double const tol = 256 * std::numeric_limits<double>::epsilon() *
                            std::max(1., std::abs(computed));
                        if (!(std::abs(computed - stored) <= tol))
                            throw std::runtime_error(
                                "Inconsistent magnetic projection in AMR checkpoint");
                    }
            }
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
        for (int child = 0; child < (1 << D); ++child) {
            auto const fine = sample(level + 1, childPoint(x, child));
            for (int f = 0; f < F; ++f)
                if (!staggered(f)) {
                    auto const v = restrictChild<D, N>(fine.u[f], child);
                    for (int m = 0; m < M; ++m)
                        result.u[f][m] += v[m];
                }
            if (ct_) {
                auto const v = Basis::restrictChild(fine.a, child);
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
            for (auto &k : descendant)
                k >>= level - l;
            int const child = childIndex(descendant);
            for (int f = 0; f < F; ++f)
                if (!staggered(f))
                    result.u[f] = prolong<D, N>(result.u[f], child);
            if (ct_)
                result.a = Basis::prolong(result.a, child);
        }
    }
    return result;
}

template <int D, int N>
bool MHD<D, N>::regrid(Layout const &layout) {
    if (std::equal(layout_.begin(), layout_.end(), layout.begin(), layout.end(),
            [](auto const &a, auto const &b) { return a.level == b.level && a.box == b.box; })) {
        return false;
    }
    MHD target(width_, levels_, mode_, blockSize_);
    target.ct_ = ct_;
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
            result[5 + d] = evaluate<D - 1, Q>(v, half);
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
            for (double v : div)
                worst = std::max(worst, std::abs(v) * 2 / h(p));
        }
    return worst;
}

template <int D, int N>
double MHD<D, N>::maxNormalJump() const {
    return normalJump(0);
}

template <int D, int N>
double MHD<D, N>::normalJump(double relativeTolerance) const {
    double worst = 0;
    faces([&](Interface const &f) {
        int const d = f.axis;
        auto const side = [&](Cell c, int sign, Cell other) {
            int const half = region(c.patch).level < region(other.patch).level ? f.half : -1;
            return evaluate<D - 1, Q>(
                dgTrace<double, D, Q, Degree::tensor>(dg::toFace(d, sign), magnetic(c)[d]), half);
        };
        auto const l = side(f.left, 1, f.right), r = side(f.right, -1, f.left);
        for (size_t q = 0; q < l.size(); ++q) {
            double const jump = std::abs(l[q] - r[q]);
            double const scale = std::max(std::abs(l[q]), std::abs(r[q]));
            if (!std::isfinite(jump))
                worst = std::numeric_limits<double>::infinity();
            else
                worst = std::max(worst, jump - relativeTolerance * scale);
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

// Project the physical induction flux onto interior potential moments.
// Each edge receives minus one physical flux per incident cell. The
// two incident numerical fluxes are added below, before averaging.
template <int D, int N>
template <bool ader>
void MHD<D, N>::volume(Cell c, bool edgeOnly, int tick) {
    int const span = ader && !ct_ ? ticks(c.patch) : 1;
    double const s0 = ader ? fraction(c.patch, tick, span, 0) : 0;
    double const s1 = ader ? fraction(c.patch, tick, span, 1) : 0;
    auto const values = nodes(c, s0);
    Nodes other;
    if constexpr (ader) {
        other = nodes(c, s1);
    }
    auto &r = rhs_[c.patch];
    double const scale = (2 * span) / h(c.patch);
    using Table = DgModeTable<double, D, N, Degree::total>;
    using Rule = dg_detail::QuadratureMatrices<N, Q, lobatto>;
    for (int i = 0; i < D; ++i) {
        Nodes flux;
        if (edgeOnly) {
            // An idle neighbor contributes only the physical induction
            // flux at shared edges. Avoid its fluid residual and EOS.
            cell_simd::forEachPack<double, ipow(Q, D)>([&]<typename V>(size_t q) {
                auto const load = [&](int f) { return cell_simd::load<V>(&values[f][q]); };
                auto const rho = load(3);
                if (!std::experimental::all_of(rho > 0))
                    throw BadState{};
                V const invRho = 1 / rho;
                for (int j = i + 1; j < D; ++j)
                    cell_simd::store(&flux[5 + j][q],
                        load(5 + j) * (load(i) * invRho) - load(j) * (load(5 + i) * invRho));
            });
        } else {
            cell_simd::forEachPack<double, ipow(Q, D)>([&]<typename V>(size_t q) {
                auto const u = simd_detail::loadNode<Node<V>>(values, q);
                if constexpr (ader) {
                    auto const v = simd_detail::loadNode<Node<V>>(other, q);
                    if (!u.sanityCheck() || !v.sanityCheck()) {
                        throw BadState{};
                    }
                    auto average = u.flux(i, ch_);
                    auto const right = v.flux(i, ch_);
                    for (int f = 0; f < F; ++f) {
                        average[f] = 0.5 * (average[f] + right[f]);
                    }
                    simd_detail::storeNode(flux, q, average);
                } else {
                    simd_detail::storeNode(flux, q, u.flux(i, ch_));
                }
            });
            for (int f = 0; f < F; ++f)
                if (!staggered(f)) {
                    auto const v = dgAnalyzeDerivative<double, D, N, lobatto>(i, flux[f]);
                    for (int m = 0; m < int(v.size()); ++m)
                        r[f][Table::pairs[i][m].high][c.index] += scale * v[m];
                }
        }
        if (!ct_)
            continue;
        for (int j = i + 1; j < D; ++j) {
            auto &e = emf_[c.patch][c.index];
            auto const &x = flux[5 + j];
            int const sk = D == 3 ? stride<D, N>(3 - i - j) : 0;
            int const tk = D == 3 ? stride<D, Q>(3 - i - j) : 0;
            if (!edgeOnly) {
                auto const v = dgAnalyze<double, D, N, lobatto, Degree::tensor>(x);
                for (int a = 1; a < N; ++a)
                    for (int b = 1; b < N; ++b) {
                        int const start = (a - 1) * stride<D, N>(i) + (b - 1) * stride<D, N>(j);
                        for (int k = 0; k < Basis::depth; ++k)
                            e[Basis::index(i, j, a, b, k)] = v[start + k * sk];
                    }
            }
            for (int a : {0, N})
                for (int b : {0, N}) {
                    int const start = a * stride<D, Q>(i) + b * stride<D, Q>(j);
                    if constexpr (D == 2)
                        e[Basis::index(i, j, a, b)] = -x[start];
                    else
                        for (int k = 0; k < N; ++k)
                            for (int q = 0; q < Q; ++q)
                                e[Basis::index(i, j, a, b, k)] -=
                                    double(Rule::analysis[k][q]) * x[start + q * tk];
                }
        }
    }
    if (!ct_) {
        for (int m = 0; m < M; ++m) {
            double psi = u_[c.patch][State::kPsi][m][c.index];
            if constexpr (ader) {
                if (m < linear) {
                    psi += 0.5 * (increment(c, State::kPsi, m, s0) + increment(c, State::kPsi, m, s1));
                }
            }
            r[State::kPsi][m][c.index] -= span * State::kDamping * ch_ / h(c.patch) * psi;
        }
    }
}

namespace {
    // Rows 0..N-1 integrate against the full face's normalized Legendre
    // tests. The two child rules include the tangential half-width Jacobian.
    template <int N>
    constexpr auto faceRules = [] {
        constexpr int Q = N + 1;
        using Rule = dg_detail::Rule<Q, lobatto>;
        std::array<std::array<std::array<double, Q>, N>, 3> rules{};
        for (int part = 0; part < 3; ++part)
            for (int k = 0; k < N; ++k)
                for (int q = 0; q < Q; ++q) {
                    auto const x = Rule::nodes[q];
                    auto const y = part == 0 ? x : (x + 2 * part - 3) / 2;
                    rules[part][k][q] = double(
                        (k + 0.5L) * Rule::weights[q] * dg_detail::legendre(k, y) / (part ? 2 : 1));
                }
        return rules;
    }();
}    // namespace

template <int D, int N>
template <bool ader>
void MHD<D, N>::interface(Interface const &f, Register *reg, double weight,
    bool leftActive, bool rightActive, int tick) {
    int const i = f.axis;
    int const delta = region(f.right.patch).level - region(f.left.patch).level;
    int const span = ader && !ct_ ? std::min(ticks(f.left.patch), ticks(f.right.patch)) : 1;
    if constexpr (ader) {
        if (tick % span) {
            return;
        }
    }
    auto const solve = [&](int point) {
        double const tl = ader ? fraction(f.left.patch, tick, span, point) : 0;
        double const tr = ader ? fraction(f.right.patch, tick, span, point) : 0;
        auto l = trace(f.left, i, 1, delta > 0 ? f.half : -1, tl);
        auto const r = trace(f.right, i, -1, delta < 0 ? f.half : -1, tr);
        simd_detail::faceFlux<Node>(l, l, r, [&](auto left, auto right, size_t) {
            if (!left.sanityCheck() || !right.sanityCheck()) {
                throw BadState{};
            }
            if (ct_) {
                if constexpr (ader) {
                    // Independent cell predictions can disagree on B_n.
                    // Supply one normal field without changing gas pressure.
                    auto const bn = 0.5 * (left[5 + i] + right[5 + i]);
                    auto const reconcile = [&](auto &u) {
                        auto const b = u[5 + i];
                        u[4] += 0.5 * (bn - b) * (bn + b);
                        u[5 + i] = bn;
                    };
                    reconcile(left);
                    reconcile(right);
                } else {
#ifndef NDEBUG
                    using std::abs;
                    using std::max;
                    using V = typename decltype(right)::value_type;
                    assert(std::experimental::all_of(abs(left[5 + i] - right[5 + i]) <=
                        1.e-10 * max(V(1), abs(left[5 + i]))));
#endif
                    right[5 + i] = left[5 + i];
                }
            }
            return solveRiemannProblem(left, right, i, ch_);
        });
        return l;
    };
    auto flux = solve(0);
    if constexpr (ader) {
        auto const next = solve(1);
        for (int n = 0; n < F; ++n) {
            for (size_t q = 0; q < flux[n].size(); ++q) {
                flux[n][q] = 0.5 * (flux[n][q] + next[n][q]);
            }
        }
    }

    applyFlux(f, flux, reg, weight, leftActive, rightActive, span);
}

template <int D, int N>
void MHD<D, N>::applyFlux(Interface const &f, Face const &flux, Register *reg, double weight,
    bool leftActive, bool rightActive, int span) {
    int const i = f.axis;
    int const delta = region(f.right.patch).level - region(f.left.patch).level;
    // The same mortar solve supplies both conservative lifts.
    if (leftActive || rightActive)
        for (int n = 0; n < F; ++n)
            if (!staggered(n)) {
                auto const modal = dgAnalyze<double, D - 1, N, lobatto>(flux[n]);
                if (reg)
                    for (size_t m = 0; m < modal.size(); ++m)
                        (*reg)[n][m] += weight * modal[m];
                auto const apply = [&](Cell c, int sign, bool coarse) {
                    auto const a = coarse ? restrictChild<D - 1, N>(modal, f.half) : modal;
                    auto const lift = dgLift<double, D, N>(dg::toFace(i, sign), a);
                    double const scale = -2 * sign * span / h(c.patch);
                    for (int m = 0; m < M; ++m)
                        rhs_[c.patch][n][m][c.index] += scale * lift[m];
                };
                if (leftActive)
                    apply(f.left, 1, delta > 0);
                if (rightActive)
                    apply(f.right, -1, delta < 0);
            }
    if (!ct_)
        return;
    for (int j = 0; j < D; ++j)
        if (j != i) {
            auto const &x = flux[5 + j];
            // k is the direction along the edge in 3D.
            int const sj = D == 3 && j < 3 - i - j ? Q : 1;
            int const sk = sj == 1 ? Q : 1;
            auto const add = [&](Cell c, int side, bool coarse) {
                auto &e = emf_[c.patch][c.index];
                int const part = coarse ? 1 + faceBit(i, j, f.half) : 0;
                auto const &w = faceRules<N>[part];
                for (int k = 0; k < Basis::depth; ++k) {
                    std::array<double, Q> line{};
                    if constexpr (D == 2)
                        line = x;
                    else {
                        int const segment = coarse ? 1 + faceBit(i, 3 - i - j, f.half) : 0;
                        for (int a = 0; a < Q; ++a)
                            for (int b = 0; b < Q; ++b)
                                line[a] += faceRules<N>[segment][k][b] * x[a * sj + b * sk];
                    }
                    auto const put = [&](int m, double value) {
                        if (i < j)
                            e[Basis::index(i, j, side, m, k)] += value;
                        else
                            e[Basis::index(j, i, m, side, k)] -= value;
                    };
                    // Only a subface touching an exterior endpoint contributes
                    // to its electric edge. Interior hanging edges are slaves.
                    if (part != 2)
                        put(0, line[0]);
                    if (part != 1)
                        put(N, line[N]);
                    for (int m = 1; m < N; ++m) {
                        double sum = 0;
                        for (int q = 0; q < Q; ++q)
                            sum += w[m - 1][q] * line[q];
                        put(m, sum);
                    }
                }
            };
            add(f.left, N, delta > 0);
            add(f.right, 0, delta < 0);
        }
}

// Basis, topology and allocations belong to one solver layout. A CFL
// state is valid only until the first derivative of the same advance.
template <int D, int N>
struct MHD<D, N>::Workspace {
#ifdef ASTROTIGER_CUDA
    int index = -1;
    std::unique_ptr<astro_cuda::mhd::Device<D, N>> device;
    std::vector<std::vector<Cell>> batches;
    std::vector<double> packed;
    bool wantStages = false, assessed = false, staged = false, canLimit = true;
    bool subcyclingReady = false;

    void invalidate() {
        if (device)
            device->invalidate();
    }
#endif
};

template <int D, int N>
void MHD<D, N>::release(Workspace *workspace) {
    delete workspace;
}

#ifdef ASTROTIGER_CUDA
namespace {
    // The streaming fallback splits oversize patches only at multiples
    // of this bound. A full resident layout has no internal batch cuts.
    constexpr int batchLimit = 4096;

    bool deviceInterior(Interface const &f, bool single) {
        return f.left.patch == f.right.patch && f.right.index > f.left.index &&
            (single || f.left.index / batchLimit == f.right.index / batchLimit);
    }
}    // namespace

// Convert topology to compact offsets only once per complete device layout.
// No values from the evolving solution enter this exchange plan.
template <int D, int N>
void MHD<D, N>::prepareStages(Workspace &work) const {
    using Gpu = astro_cuda::mhd::Device<D, N>;
    astro_cuda::mhd::StagePlan plan;
    auto const &packed = work.batches.front();
    plan.levels.resize(last_ - first_ + 2);
    for (auto const &cell : packed)
        ++plan.levels[region(cell.patch).level - first_ + 1];
    for (size_t i = 1; i < plan.levels.size(); ++i)
        plan.levels[i] += plan.levels[i - 1];
    std::vector<int> start(size());
    for (int i = 0; i < int(packed.size()); ++i)
        if (!packed[i].index)
            start[packed[i].patch] = i;
    auto const id = [&](Cell c) { return start[c.patch] + c.index; };
    if (ct_) {
        auto const offset = [&](Cell c) { return id(c) * Gpu::ctSize + (8 - D) * M; };
        faces([&](Interface const &f) {
            for (int t = 0; t < D; ++t) {
                if (t == f.axis)
                    continue;
                auto const index = [&](int side, int m) {
                    return f.axis < t ? Basis::index(f.axis, t, side, m) :
                                        Basis::index(t, f.axis, m, side);
                };
                if (f.half < 0) {
                    for (int m = 1; m < N; ++m)
                        plan.copies.push_back({offset(f.left) + index(N, m),
                            offset(f.right) + index(0, m)});
                } else {
                    bool const left = region(f.left.patch).level < region(f.right.patch).level;
                    int const src = offset(left ? f.left : f.right) + index(left ? N : 0, 0);
                    int const dst = offset(left ? f.right : f.left) + index(left ? 0 : N, 0);
                    int const step = index(0, 1) - index(0, 0);
                    plan.hanging.push_back({src, dst, step, faceBit(f.axis, t, f.half),
                        D == 3 ? faceBit(f.axis, 3 - f.axis - t, f.half) : 0});
                }
            }
        });
        astro_cuda::mhd::scheduleTraces<N>(plan);
        plan.members.reserve(edges_.size());
        size_t first = 0;
        while (first < edges_.size()) {
            int const begin = int(first);
            int lowest = levels_ + 1, source = -1;
            for (int quadrants = 0; quadrants < 4;) {
                auto const &edge = edges_[first++];
                if (edge.half != 0)
                    ++quadrants;
                int const slot = offset(edge.cell) + edge.slot;
                plan.members.push_back({slot, edge.half});
                int const level = region(edge.cell.patch).level;
                if (level <= lowest) {
                    lowest = level;
                    source = slot;
                }
            }
            plan.groups.push_back({begin, int(first), source});
        }
    }
    if constexpr (D == 2 && N == 2) {
        // setLimited may change between steps, so retain only the donor
        // indices. Restricted means are evaluated from current stage data.
        plan.stencils.resize(packed.size());
        for (int p = 0; p < int(size()); ++p) {
            auto const &[level, box] = region(p);
            int const n = width_ << level;
            forEach(box, [&](Point const &x) {
                auto &stencil = plan.stencils[start[p] + box.flatten(x)];
                for (int d = 0; d < D; ++d)
                    for (int side = 0; side < 2; ++side) {
                        Point y = x;
                        y[d] = (x[d] + n + (side ? 1 : -1)) % n;
                        Cell const donor = plan_.locate(layout_, level, y);
                        if (region(donor.patch).level <= level) {
                            stencil.donor[d][side] = id(donor);
                        } else {
                            stencil.donor[d][side] = -1 - int(plan.fine.size());
                            auto &fine = plan.fine.emplace_back();
                            for (int j = 0; j < 4; ++j) {
                                Cell const child = plan_.locate(layout_, level + 1, childPoint(y, j));
                                if (region(child.patch).level != level + 1)
                                    work.canLimit = false;
                                fine.cells[j] = id(child);
                            }
                        }
                    }
            });
        }
    }
    work.device->prepare(plan,
        astro_cuda::mhd::makeFacePlan<D, N>(layout_, plan_.interfaces, packed, ct_));
    work.staged = true;
}

template <int D, int N>
void MHD<D, N>::prepareLocalStages(Workspace &work) const {
    // Reuse the host topology walk without allocating its stage histories,
    // rollback fields or flux registers. Only mixed rings need dense output.
    Subcycling rings;
    markInterfaces(rings);
    astro_cuda::mhd::SubcyclePlan plan;
    auto const &packed = work.batches.front();
    std::vector<int> start(size());
    for (auto const [p, c] : packed) {
        if (!c)
            start[p] = int(plan.mask.size());
        plan.mask.push_back(rings.mask[p][c]);
    }
    auto const index = [&](Cell c) { return start[c.patch] + c.index; };
    std::vector<int> donor(ct_ ? packed.size() : 0);
    static_assert(Basis::K * Basis::block <= 64 * Basis::depth);
    for (int l = first_; l < last_; ++l) {
        auto const &band = rings.bands[l];
        plan.bands.push_back({int(plan.coarse.size()), int(band.coarse.size()),
            int(plan.fine.size()), int(band.fine.size())});
        for (auto const c : band.coarse) {
            if (ct_)
                donor[index(c)] = int(plan.coarse.size());
            plan.coarse.push_back({index(c), {}});
        }
        for (auto const c : band.fine)
            plan.fine.push_back(index(c));
        for (auto const &edge : band.shared) {
            int const line = edge.index / Basis::depth;
            plan.coarse[donor[index(edge.cell)]].shared[line / 32] |= 1u << (line % 32);
        }
    }
    work.device->prepareLocal(plan);
    work.subcyclingReady = true;
}

template <int D, int N>
bool MHD<D, N>::residentStep(Workspace &work, double dt) {
    if (!work.device->retained(0) || (limited_ && !work.canLimit) ||
        astro_cuda::deviceIndex() != work.index)
        return false;
    astro_cuda::mhd::Parameters params{State::adiabaticIndex(), ch_, State::kDamping, {}, ct_,
        getOptions().hydro.mhdSolver == RiemannSolver::hlld};
    std::copy(background_.begin(), background_.end(), params.background);
    bool const local = lastFineSteps_ > 1;
    bool const ader = getOptions().hydro.integrator == "ader";
    if (local && !ader && !work.subcyclingReady)
        prepareLocalStages(work);
    if (!work.device->advance(params, dt, limited_, work.packed.data(), local, ader))
        return false;
    // Commit only after all stages, including hanging traces, passed.
    // The host curl is derived once for public access and diagnostics.
    auto const *value = work.packed.data();
    for (auto const [p, c] : work.batches.front()) {
        for (int f = 0; f < F; ++f)
            if (!staggered(f))
                for (int m = 0; m < M; ++m)
                    u_[p][f][m][c] = *value++;
        if (ct_) {
            std::copy_n(value, Basis::K * Basis::block, a_[p][c].begin());
            value += Basis::K * Basis::block;
        }
    }
    projectMagnetic();
    return true;
}

template <int D, int N>
bool MHD<D, N>::deviceTerms(Workspace &work, int first, int last, Position *speed) {
    if (!owners_.empty()) {
        return false;
    }
    using namespace astro_cuda::mhd;
    using Gpu = Device<D, N>;
    if (work.index < 0)
        return false;
    int const current = astro_cuda::deviceIndex();
    if (current != work.index || (work.device && work.wantStages && !work.assessed)) {
        bool const want = work.wantStages;
        work = {};
        work.wantStages = want;
        work.index = current;
    }
    int const width = ct_ ? Gpu::ctSize : Gpu::glmSize;
    if (!work.device) {
        static auto const basis = makeBasis<D, N>(evaluate<D, Q>);
        size_t const count = cells();
        bool const whole = work.wantStages &&
            Gpu::fits(count, plan_.interfaces.size(), ct_, last_ > first_);
        int const capacity = int(whole ? count : std::min<size_t>(batchLimit, count));
        auto device = Gpu::create(basis, capacity);
        // The synchronous upload finishes before the compact result
        // replaces it. The last double carries the validation status.
        work.packed.resize(capacity * width + 1);
        work.batches.clear();
        std::vector<Geometry<D>> geometry;
        geometry.reserve(capacity);
        auto flush = [&] {
            device->addBatch(geometry.data(), int(geometry.size()), ct_);
            geometry.clear();
        };
        // Pack in level order once. A subcycle then selects a contiguous
        // slice of complete patch segments, including on mixed-level batches.
        for (int level = 0; level <= levels_; ++level) {
            for (int p = 0; p < int(size()); ++p) {
                if (region(p).level != level)
                    continue;
                auto const &box = region(p).box;
                auto const strides = box.strides();
                for (int base = 0; base < box.volume();) {
                    int const length = std::min(capacity, int(box.volume()) - base);
                    if (int(geometry.size()) + length > capacity)
                        flush();
                    if (geometry.empty())
                        work.batches.emplace_back();
                    auto &batch = work.batches.back();
                    for (int k = 0; k < length; ++k) {
                        int const c = base + k;
                        batch.push_back({p, c});
                        auto &x = geometry.emplace_back();
                        x.inverseH = 1 / h(p);
                        x.period = 1 << (last_ - level);
                        for (int i = 0; i < D; ++i) {
                            int const s = strides[i];
                            auto const digit = (c / s) % box.span(i);
                            x.next[i] = s < length - k && digit + 1 < box.span(i) ? s : 0;
                            x.previous[i] = k >= s && digit > 0 ? s : 0;
                        }
                    }
                    base += length;
                }
            }
        }
        if (!geometry.empty())
            flush();
        work.device = std::move(device);
        if (whole)
            prepareStages(work);
        work.assessed = work.wantStages;
    }
    auto &device = *work.device;
    auto *packed = work.packed.data();
    if (speed)
        device.invalidate();
    Parameters params{State::adiabaticIndex(), ch_, State::kDamping, {}, ct_,
        getOptions().hydro.mhdSolver == RiemannSolver::hlld};
    std::copy(background_.begin(), background_.end(), params.background);
    for (size_t b = 0; b < work.batches.size(); ++b) {
        auto const &batch = work.batches[b];
        auto const offset = [&](int level) {
            auto const pos = std::lower_bound(batch.begin(), batch.end(), level,
                [&](Cell entry, int l) { return region(entry.patch).level < l; });
            return int(pos - batch.begin());
        };
        int const start = first < 0 ? 0 : offset(first);
        int const n = (first < 0 ? int(batch.size()) : offset(last + 1)) - start;
        if (!n)
            continue;
        auto const *map = batch.data() + start;
        bool const reuse = !speed && n == int(batch.size()) && device.retained(b);
        if (!reuse) {
            auto *value = packed;
            for (int t = 0; t < n; ++t) {
                auto const [p, c] = map[t];
                for (int f = 0; f < F; ++f)
                    if (!staggered(f))
                        for (int m = 0; m < M; ++m)
                            *value++ = u_[p][f][m][c];
                if (ct_)
                    value = std::copy(a_[p][c].begin(), a_[p][c].end(), value);
            }
            assert(value == packed + n * width);
        }
        Position bounds{};
        bool const accepted = device.applyPacked(b, start, n, reuse ? nullptr : packed,
            params, speed ? nullptr : packed, speed ? bounds.data() : nullptr);
        if (speed) {
            if (!accepted) {
                device.invalidate();
                return false;
            }
            for (int i = 0; i < D; ++i)
                (*speed)[i] = std::max((*speed)[i], bounds[i]);
        } else {
            for (int t = 0; t < n; ++t) {
                auto const [p, c] = map[t];
                if (!accepted) {
                    // A successful batch overwrites every active residual.
                    // Only a rejected batch needs zeroing before the host adds terms.
                    for (int f = 0; f < F; ++f) {
                        if (!staggered(f)) {
                            for (auto &row : rhs_[p][f]) {
                                row[c] = 0.;
                            }
                        }
                    }
                    if (ct_) {
                        emf_[p][c] = {};
                    }
                    volume(map[t]);
                    continue;
                }
                auto const *value = packed + t * width;
                for (int f = 0; f < F; ++f)
                    if (!staggered(f))
                        for (int m = 0; m < M; ++m)
                            rhs_[p][f][m][c] = *value++;
                if (ct_)
                    std::copy_n(value, Basis::K * Basis::block, emf_[p][c].begin());
            }
            // Accepted batches already include all interior lifts. Rebuild
            // just a rejected batch on the CPU in the same interface order.
            if (accepted)
                continue;
            for (int i = 0; i < D; ++i)
                for (int t = 0; t < n; ++t) {
                    auto const [p, c] = map[t];
                    auto const &box = region(p).box;
                    int const s = box.strides()[i];
                    if (s < n - t && map[t + s].patch == p && (c / s) % box.span(i) + 1 < box.span(i))
                        interface({map[t], map[t + s], i, -1});
                }
        }
    }
    // Subsequent stage updates, prolongation, limiting and reflux run on
    // the host. Nothing from an earlier CFL pass may survive those writes.
    if (!speed)
        device.invalidate();
    return true;
}
#endif

template <int D, int N>
template <typename Visit>
void MHD<D, N>::visitFluxNodes(int active, Visit const &visit, bool tracesOnly) const {
    if (!tracesOnly) {
        forPatches(size(), [&](int p) {
            if (active < 0 || region(p).level == active) {
                for (int c = 0; c < region(p).box.volume(); ++c) {
                    visit(Cell{p, c}, nodes({p, c}));
                }
            }
        });
    }

    // The fine traces already use native Lobatto nodes. On the coarse
    // side the Riemann solver also samples between the native nodes.
    for (auto const &f : plan_.interfaces) {
        if (f.half < 0)
            continue;
        bool const left = region(f.left.patch).level < region(f.right.patch).level;
        Cell const coarse = left ? f.left : f.right;
        if (active < 0 || region(coarse.patch).level == active)
            visit(coarse, trace(coarse, f.axis, left ? 1 : -1, f.half));
    }
}

template <int D, int N>
void MHD<D, N>::checkNodes(int active) {
    auto const checkPhysical = []<size_t count>(Cell, Values<count> const &values) {
        cell_simd::forEachPack<double, count>([&]<typename V>(size_t q) {
            if (!simd_detail::loadNode<Node<V>>(values, q).sanityCheck())
                throw BadState{};
        });
    };
    std::atomic<bool> limited{false};
    visitFluxNodes(active, [&]<size_t count>(Cell cell, Values<count> const &values) {
        auto &fields = u_[cell.patch];
        State mean;
        for (int f = 0; f < F; ++f)
            mean[f] = fields[f][0][cell.index];
        if (!mean.sanityCheck())
            throw BadState{};
        double theta = 1;
        bool safe = true;
        auto const check = [&]<typename V>(size_t q) {
            if (!safe)
                return;
            auto const trial = simd_detail::loadNode<Node<V>>(values, q);
            Node<V> anchor;
            for (int f = 0; f < F; ++f)
                anchor[f] = mean[f];
            auto const good = trial.interior(anchor);
            if (std::experimental::all_of(good))
                return;
            // A cold CT cell can support its mean field but not the local
            // magnetic energy. Only troubled nodes need a modified anchor.
            if (ct_)
                for (int d = 0; d < D; ++d)
                    std::experimental::where(!good, anchor[5 + d]) = trial[5 + d];
            // The limited bilinear potential gives an affine curl. Keep
            // the linear part of its magnetic energy in the anchor, so
            // only |B - mean(B)|^2 / 2 is taken from the gas. In a cold
            // cell a constant total energy can fail even at zero slope.
            if (ct_ && limited_)
                for (int d = 0; d < D; ++d)
                    anchor[4] += mean[5 + d] * (anchor[5 + d] - mean[5 + d]);
            if (!anchor.sanityCheck()) {
                safe = false;
                return;
            }
            auto const scale = findPositivityPreservingTheta(anchor, trial);
            if constexpr (std::experimental::is_simd_v<V>)
                theta = std::min(theta, hmin(scale));
            else
                theta = std::min(theta, scale);
        };
        // One troubled node otherwise forces every lane through 24 bisections.
        if (D == 2 && N == 2 && limited_) {
            for (size_t q = 0; q < count && safe; ++q)
                check.template operator()<double>(q);
        } else {
            cell_simd::forEachPack<double, count>(check);
        }
        if (!safe) {
            // Rescaling toward an unsafe anchor is invalid even at another node.
            checkPhysical(cell, values);
            return;
        }
        if (theta < 1) {
            limited.store(true, std::memory_order_relaxed);
            for (int f = 0; f < F; ++f)
                if (!staggered(f))
                    for (int m = 1; m < M; ++m)
                        fields[f][m][cell.index] *= theta;
            if (ct_ && limited_)
                for (int m = 1; m < M; ++m)
                    for (int d = 0; d < D; ++d)
                        fields[4][m][cell.index] +=
                            (1 - theta) * mean[5 + d] * fields[5 + d][m][cell.index];
        }
    });
    // With a fixed curl, a later reduction toward the mean need not
    // preserve positivity at a previously checked node.
    if (limited.load(std::memory_order_relaxed) && ct_)
        visitFluxNodes(active, checkPhysical);
}

template <int D, int N>
double MHD<D, N>::timeStep(Workspace &work) {
    Position speed{};
    double dx = 1;
    for (int p = 0; p < int(size()); ++p)
        dx = std::min(dx, h(p));
    bool tracesOnly = false;
    bool complete = false;
#ifdef ASTROTIGER_CUDA
    tracesOnly = deviceTerms(work, -1, -1, &speed);
    complete = tracesOnly && work.staged;
    if (!tracesOnly)
        speed = {};
#endif
    // Only the streaming path leaves hanging traces for the host.
    std::vector<Position> speeds(tracesOnly ? 0 : size());
    auto const visit = [&]<size_t count>(Cell c, Values<count> const &values) {
        auto &local = tracesOnly ? speed : speeds[c.patch];
        cell_simd::forEachPack<double, count>([&]<typename V>(size_t q) {
            using std::max;
            auto const u = simd_detail::loadNode<Node<V>>(values, q);
            auto const pressure = u.getPressure();
            for (int d = 0; d < D; ++d) {
                auto const waves = u.eigenvalues(d, pressure);
                auto const bound = max(waves.upper(), -waves.lower());
                if constexpr (std::experimental::is_simd_v<V>)
                    local[d] = max(local[d], hmax(bound));
                else
                    local[d] = max(local[d], bound);
            }
        });
    };
    if (!complete)
        visitFluxNodes(-1, visit, tracesOnly);
    for (auto const &patch : speeds) {
        for (int d = 0; d < D; ++d) {
            speed[d] = std::max(speed[d], patch[d]);
        }
    }
    ch_ = ct_ ? 0 : std::ranges::max(speed);
    double rate = State::kDamping * ch_;
    for (double s : speed)
        rate += (2 * N - 1) * std::max(s, ch_);
    return dx / rate;
}

// Restrict only the zeroth mode. Loading even an unused neighbor slope
// through sample() would race the patch task currently limiting that slope.
template <int D, int N>
auto MHD<D, N>::neighborMean(int level, Point x, int tick) const -> State {
    Cell const t = plan_.locate(layout_, level, x);
    State avg{};
    if (region(t.patch).level > level) {
        for (int child = 0; child < (1 << D); ++child) {
            auto const fine = neighborMean(level + 1, childPoint(x, child), tick);
            for (int f = 0; f < F; ++f) {
                avg[f] += fine[f] / (1 << D);
            }
        }
        return avg;
    }
    double const s = tick ? double(tick % ticks(t.patch)) / ticks(t.patch) : 0;
    for (int f = 0; f < F; ++f) {
        avg[f] = u_[t.patch][f][0][t.index];
        if (s != 0 && !staggered(f)) {
            avg[f] += increment(t, f, 0, s);
        }
    }
    return avg;
}

template <int D, int N>
void MHD<D, N>::limit(int active, int tick) {
    // P1 vortex runs. Bound the fluid slopes by neighboring averages.
    // All reads are of means, which are unchanged by the limiter.
    using Table = DgModeTable<double, D, N, Degree::total>;
    forPatches(size(), [&](int p) {
        if (active >= 0 && region(p).level != active)
            return;
        auto const &[level, box] = region(p);
        int const n = width_ << level;
        forEach(box, [&](Point const &x) {
            int const c = box.flatten(x);
            for (int d = 0; d < D; ++d) {
                auto neighbor = [&](int sign) {
                    Point y = x;
                    y[d] = (y[d] + n + sign) % n;
                    return neighborMean(level, y, tick);
                };
                auto const left = neighbor(-1), right = neighbor(1);
                for (int f = 0; f < F; ++f)
                    if (!staggered(f)) {
                        auto &field = u_[p][f];
                        double const center = field[0][c];
                        auto &s = field[Table::pairs[d][0].high][c];
                        double const sign = std::copysign(1., s);
                        s = sign *
                            std::max(0.,
                                std::min({std::abs(s), 0.5 * sign * (center - left[f]),
                                    0.5 * sign * (right[f] - center)}));
                    }
            }
        });
    });
    if constexpr (D == 2 && N == 2) {
        if (!ct_)
            return;
        // Bilinear potential keeps all four edge flux integrals while
        // removing oscillatory magnetic slopes on the shock-limited path.
        forPatches(size(), [&](int p) {
            if (active < 0 || region(p).level == active) {
                for (auto &a : a_[p]) {
                    for (int i : {0, N}) {
                        a[Basis::index(0, 1, i, 1)] =
                            0.5 * (a[Basis::index(0, 1, i, 0)] + a[Basis::index(0, 1, i, N)]);
                        a[Basis::index(0, 1, 1, i)] =
                            0.5 * (a[Basis::index(0, 1, 0, i)] + a[Basis::index(0, 1, N, i)]);
                    }
                    a[Basis::index(0, 1, 1, 1)] =
                        0.5 * (a[Basis::index(0, 1, 0, 1)] + a[Basis::index(0, 1, N, 1)]);
                }
            }
        });
        synchronize(a_, TraceAction::potential, active);
        projectMagnetic(active);
    }
}

// Jobs contain the evolved fields and, for CT, the potential instead of
// its redundant curl. A waiting ADER parent already has a partial residual.
// Continue its floating-point sum in the original order on the owner.
template <int D, int N>
size_t MHD<D, N>::termStride(bool waiting) const {
    size_t const fluid = (ct_ ? F - D - 1 : F) * M;
    return (waiting ? 2 : 1) * fluid + (ct_ ? std::tuple_size_v<Potential> : 0);
}

template <int D, int N>
void MHD<D, N>::packTerms(size_t p, std::vector<double> &out, bool result, int tick) const {
    auto const append = [&](Fields const &fields) {
        for (int f = 0; f < F; ++f) {
            if (!staggered(f)) {
                for (auto const &mode : fields[f]) {
                    out.insert(out.end(), std::begin(mode), std::end(mode));
                }
            }
        }
    };
    bool const waiting = tick >= 0 && tick % ticks(p) != 0;
    append(result ? rhs_[p] : u_[p]);
    if (ct_) {
        auto const &patch = result ? emf_[p] : (waiting ? predictorA_[p] : a_[p]);
        for (auto const &cell : patch) {
            out.insert(out.end(), cell.begin(), cell.end());
        }
    }
    if (!result && waiting) {
        append(rhs_[p]);
    }
}

template <int D, int N>
void MHD<D, N>::unpackTerms(size_t p, std::span<double const> &in, bool result, int tick) {
    size_t const n = region(p).box.volume();
    auto const read = [&](auto &row) {
        if (in.size() < row.size()) {
            throw std::runtime_error("Truncated distributed MHD batch");
        }
        std::copy_n(in.data(), row.size(), std::begin(row));
        in = in.subspan(row.size());
    };
    bool const waiting = tick >= 0 && tick % ticks(p) != 0;
    auto const fluid = [&](Fields &fields, bool load) {
        for (int f = 0; f < F; ++f) {
            if (!staggered(f)) {
                for (auto &row : fields[f]) {
                    if (row.size() != n) {
                        row.resize(n);
                    }
                    if (load) {
                        read(row);
                    }
                }
            }
        }
    };
    fluid(result ? rhs_[p] : u_[p], true);
    if (ct_) {
        auto &patch = result ? emf_[p] : a_[p];
        patch.resize(n);
        for (auto &cell : patch) {
            read(cell);
        }
        if (!result) {
            emf_[p].resize(n);
        }
    }
    if (!result) {
        fluid(rhs_[p], waiting);
    }
}

template <int D, int N>
std::vector<double> MHD<D, N>::remoteTerms(distributed::MagneticJob job) {
    if (job.dimensions != D || job.order != N || job.shape.empty() || job.shape.size() % (D + 1) ||
        job.shape.size() / (D + 1) > size_t(std::numeric_limits<int>::max())) {
        throw std::invalid_argument("Invalid distributed MHD patch sizes");
    }
    MHD mesh(job.width, job.finest, LayoutMode::patch, 2);
    if (!std::has_single_bit(unsigned(job.fineSteps)) || job.fineSteps <= 0 ||
        job.fineSteps > (1 << job.finest) || job.tick < -1 || job.tick >= job.fineSteps) {
        throw std::invalid_argument("Invalid distributed MHD stage clock");
    }
    mesh.last_ = job.finest;
    mesh.lastFineSteps_ = job.fineSteps;
    mesh.ch_ = job.cleaningSpeed;
    std::copy_n(job.background.begin(), D, mesh.background_.begin());
    // Only relative offsets enter the volume and internal face kernels.
    // No global index, halo map, edge map, or rollback copies on a worker.
    size_t remaining = job.data.size();
    for (size_t i = 0; i < job.shape.size(); i += D + 1) {
        int const level = job.shape[i];
        if (level < 0 || level > job.finest) {
            throw std::invalid_argument("Invalid distributed MHD patch level");
        }
        Point hi;
        for (int d = 0; d < D; ++d) {
            hi[d] = job.shape[i + 1 + d];
            if (hi[d] < 1 || hi[d] > (job.width << level)) {
                throw std::invalid_argument("Invalid distributed MHD patch extent");
            }
        }
        Region<D> const box(hi);
        layout_detail::checkPatchSize(box);
        mesh.layout_.push_back({level, box});
        bool const waiting = job.tick >= 0 && job.tick % mesh.ticks(int(mesh.size() - 1)) != 0;
        size_t const stride = mesh.termStride(waiting);
        if (size_t(box.volume()) > remaining / stride) {
            throw std::runtime_error("Truncated distributed MHD input");
        }
        remaining -= size_t(box.volume()) * stride;
    }
    if (remaining) {
        throw std::runtime_error("Unused distributed MHD input");
    }
    mesh.u_.resize(mesh.size());
    mesh.rhs_.resize(mesh.size());
    if (mesh.ct_) {
        mesh.a_.resize(mesh.size());
        mesh.emf_.resize(mesh.size());
    }
    if (job.tick >= 0) {
        mesh.prediction_.resize(mesh.size());
    }
    std::span<double const> input(job.data);
    for (size_t p = 0; p < mesh.size(); ++p) {
        mesh.unpackTerms(p, input, false, job.tick);
    }
    // Reuse the received buffer for the reply. An empty reply is reserved
    // for a physical rejection and triggers the usual whole-interval retry.
    job.data.clear();
    try {
        forPatches(mesh.size(), [&](int p) {
            mesh.interiorTerms(p, job.tick, job.fineDt, true);
        });
    } catch (BadState const &) {
        return {};
    }
    for (size_t p = 0; p < mesh.size(); ++p) {
        mesh.packTerms(p, job.data, true, job.tick);
    }
    return std::move(job.data);
}

template <int D, int N>
void MHD<D, N>::interiorTerms(int p, int tick, double fineDt, bool remote) {
    bool const ader = tick >= 0;
    bool const start = !ader || tick % ticks(p) == 0;
    int const n = region(p).box.volume();
    if (start) {
        for (auto &field : rhs_[p]) {
            for (auto &mode : field) {
                mode = 0.;
            }
        }
    }
    if (ct_) {
        std::ranges::fill(emf_[p], Potential{});
    }
    if (ader) {
        if (start || remote) {
            prediction_[p].resize(n);
            if (!remote && ct_ && ticks(p) > 1) {
                predictorA_[p] = a_[p];
            }
        }
        for (int c = 0; c < n; ++c) {
            if (start || remote) {
                predict({p, c}, ticks(p) * fineDt);
            }
            volume<true>({p, c}, false, tick);
        }
        interiorFaces(p, [&](Interface const &face) {
            interface<true>(face, nullptr, 0, true, true, tick);
        });
    } else {
        for (int c = 0; c < n; ++c) {
            volume({p, c});
        }
        interiorFaces(p, [&](Interface const &face) { interface(face); });
    }
}

template <int D, int N>
void MHD<D, N>::patchTerms(int first, int last, int tick, double fineDt) {
    auto const active = [&](size_t p) {
        int const level = region(p).level;
        return level >= first && level <= last && (tick < 0 || ct_ || tick % ticks(p) == 0);
    };
    if (owners_.empty()) {
        forPatches(size(), [&](int p) {
            if (active(p)) {
                interiorTerms(p, tick, fineDt);
            }
        });
        return;
    }

    auto const count = ownerSites_;
    std::vector<distributed::MagneticJob> jobs(count);
    std::vector<size_t> sizes(count);
    for (size_t p = 0; p < size(); ++p) {
        if (owners_[p] && active(p)) {
            auto const &[level, box] = region(p);
            auto &shape = jobs[owners_[p]].shape;
            shape.push_back(level);
            for (int d = 0; d < D; ++d) {
                shape.push_back(box.span(d));
            }
            bool const waiting = tick >= 0 && tick % ticks(p) != 0;
            sizes[owners_[p]] += box.volume() * termStride(waiting);
            traffic_.cells += box.volume();
        }
    }
    for (size_t i = 1; i < count; ++i) {
        auto &job = jobs[i];
        job.dimensions = D;
        job.order = N;
        job.width = width_;
        job.finest = last_;
        job.fineSteps = lastFineSteps_;
        job.tick = tick;
        job.fineDt = fineDt;
        job.cleaningSpeed = ch_;
        std::copy_n(background_.begin(), D, job.background.begin());
        job.data.reserve(sizes[i]);
    }
    for (size_t p = 0; p < size(); ++p) {
        if (owners_[p] && active(p)) {
            packTerms(p, jobs[owners_[p]].data, false, tick);
        }
    }
    auto const replies = distributed::magneticBatches(std::move(jobs), traffic_, [&] {
        forPatches(size(), [&](int p) {
            if (!active(p)) {
                return;
            }
            if (!owners_[p]) {
                interiorTerms(p, tick, fineDt);
            } else if (tick >= 0 && tick % ticks(p) == 0) {
                // Recompute predictors on the one-cell skin for the shared
                // mortars and slope limiter, keeping them off the wire.
                auto const &box = region(p).box;
                prediction_[p].resize(box.volume());
                if (ct_ && ticks(p) > 1) {
                    predictorA_[p] = a_[p];
                }
                forEach(box, [&](Point const &x) {
                    for (int d = 0; d < D; ++d) {
                        if (x[d] == box.lowerBound(d) || x[d] + 1 == box.upperBound(d)) {
                            predict({p, int(box.flatten(x))}, ticks(p) * fineDt);
                            break;
                        }
                    }
                });
            }
        });
    });
    std::vector<std::span<double const>> input(count);
    for (size_t i = 1; i < count; ++i) {
        input[i] = std::span<double const>(replies[i]);
    }
    for (size_t p = 0; p < size(); ++p) {
        if (owners_[p] && active(p)) {
            if (replies[owners_[p]].empty()) {
                throw BadState{};
            }
            unpackTerms(p, input[owners_[p]], true, tick);
        }
    }
    for (auto const &rest : input) {
        if (!rest.empty()) {
            throw std::runtime_error("Unused distributed MHD residuals");
        }
    }
}

template <int D, int N>
void MHD<D, N>::stage(Workspace &work, double dt, double weight) {
#ifdef ASTROTIGER_CUDA
    if (deviceTerms(work, -1, -1, nullptr)) {
        faces<true>([&](Interface const &f) {
            if (!deviceInterior(f, work.batches.size() == 1)) {
                interface(f);
            }
        });
    } else
#endif
    {
        patchTerms(first_, last_);
        for (auto const &face : plan_.interfaces) {
            interface(face);
        }
    }
    if (ct_)
        synchronize(emf_, TraceAction::electric);
    update(-1, -1, dt, weight);
    finishStage(-1);
}

template <int D, int N>
void MHD<D, N>::update(int first, int last, double step, double weight) {
    forPatches(size(), [&](int p) {
        int const l = region(p).level;
        if (first >= 0 && (l < first || l > last))
            return;
        double const dt = first < 0 ? step : std::ldexp(step, first - l);
        for (int f = 0; f < F; ++f)
            if (!staggered(f))
                for (int m = 0; m < M; ++m)
                    simd_detail::update(u_[p][f][m], saved_[p][f][m], rhs_[p][f][m], dt, weight);
        if (ct_)
            for (int c = 0; c < region(p).box.volume(); ++c)
                simd_detail::update(a_[p][c], savedA_[p][c], emf_[p][c], dt, weight);
    });
}

template <int D, int N>
void MHD<D, N>::finishStage(int level, int tick) {
    if (limited_) {
        limit(level, tick);
    } else if (ct_) {
        synchronize(a_, TraceAction::potential, level);
        projectMagnetic(level, true);
    }
    checkNodes(level);
}

// Mark both rings of a level interface once per layout. The corner-only
// neighbors contribute to the CT edge even without a mixed Riemann face.
template <int D, int N>
void MHD<D, N>::markInterfaces(Subcycling &work) const {
    work.bands.resize(last_ + 1);
    work.mask.resize(size());
    for (size_t p = 0; p < size(); ++p)
        work.mask[p].resize(region(p).box.volume());
    auto mark = [&](Cell c, int l) {
        auto &flag = work.mask[c.patch][c.index];
        auto &band = work.bands[l];
        if (region(c.patch).level == l) {
            if (!(flag & 1))
                band.coarse.push_back(c);
            flag |= 1;
        } else {
            if (!(flag & 2))
                band.fine.push_back(c);
            flag |= 2;
        }
    };
    for (auto const &face : plan_.interfaces)
        if (face.half >= 0) {
            int const i = face.axis;
            bool const left = region(face.left.patch).level < region(face.right.patch).level;
            Cell const c = left ? face.left : face.right;
            int const l = region(c.patch).level;
            mark(c, l);
            mark(left ? face.right : face.left, l);
            // Exactly one subface per parent face lists its interior moments.
            if (ct_ && face.half == 0)
                for (int j = 0; j < D; ++j)
                    if (i != j)
                        for (int m = 1; m < N; ++m)
                            for (int k = 0; k < Basis::depth; ++k) {
                                int const e = left ? N : 0;
                                int const index = i < j ? Basis::index(i, j, e, m, k) :
                                                          Basis::index(j, i, m, e, k);
                                work.bands[l].shared.push_back({c, index, 0, 0});
                            }
        }
    for (size_t i = 0; i < edges_.size();) {
        size_t const start = i;
        int lo = last_, hi = first_;
        for (int q = 0; q < 4;) {
            auto const &e = edges_[i++];
            int const l = region(e.cell.patch).level;
            lo = std::min(lo, l);
            hi = std::max(hi, l);
            if (e.half != 0)
                ++q;
        }
        if (lo == hi)
            continue;
        for (size_t j = start; j < i; ++j) {
            auto const &e = edges_[j];
            mark(e.cell, lo);
            // Bits 0 and 1 mark the two donor rings. The remaining bits
            // select high faces incident on this mixed edge, separately
            // for a coarse donor (2..4) and a fine donor (5..7).
            bool const coarse = region(e.cell.patch).level == lo;
            work.mask[e.cell.patch][e.cell.index] |=
                Basis::upperFaces(e.slot) << (coarse ? 2 : 5);
            if (coarse)
                for (int k = 0; k < Basis::depth; ++k)
                    work.bands[lo].shared.push_back({e.cell, e.slot + k, 0, 0});
        }
    }
}

template <int D, int N>
void MHD<D, N>::prepareSubcycling() {
    auto &work = local_;
    if (!work.bands.empty())
        return;
    markInterfaces(work);
    work.rollback.resize(size());
    if (ct_)
        work.rollbackA.resize(size());
    work.flux.resize(coarseFineFaces());
    size_t const stride = ct_ ? (F - D - 1) * M + std::tuple_size_v<Potential> : F * M;
    size_t n = 0;
    for (auto &band : work.bands) {
        for (auto &data : band.dense)
            data.resize(band.coarse.size() * stride);
        n = std::max(n, band.fine.size());
    }
    work.temporary.resize(n * stride);
}

// Stage zero starts every descendant step sharing this time. Later
// derivatives evaluate just one level and the two adjacent boundary rings.
// A fine substep needs the coarse-coarse face terms in the four-quadrant
// EMF. No inactive cell advances its fluid state during this evaluation.
template <int D, int N>
void MHD<D, N>::derivatives(Workspace &work, int first, int last, double dt, int stage) {
    auto const selected = [&](Cell c) {
        int const l = region(c.patch).level;
        if (l >= first && l <= last)
            return true;
        auto const mask = local_.mask[c.patch][c.index];
        return ct_ && ((l == first - 1 && (mask & 1)) || (l == last + 1 && (mask & 2)));
    };
#ifdef ASTROTIGER_CUDA
    bool const offload = deviceTerms(work, first, last, nullptr);
#else
    constexpr bool offload = false;
#endif
    if (!offload) {
        patchTerms(first, last);
    }
    double const b = N == 2 ? 0.5 : (stage == 2 ? 2. / 3 : 1. / 6);
    size_t index = 0;
    auto const solve = [&](Interface const &face) {
        if (face.half < 0) {
            int const l = region(face.left.patch).level;
            bool const active = l >= first && l <= last;
            if (!active) {
                // Two donors can be adjacent along a hanging line whose
                // electric field will be overwritten by the parent trace.
                // Only actual four-quadrant edges need this Riemann solve.
                if (!ct_ || l < first - 1 || l > last + 1)
                    return;
                auto const mask = local_.mask[face.left.patch][face.left.index];
                if (!(mask & (1u << (face.axis + (l < first ? 2 : 5)))))
                    return;
                assert(selected(face.right));
            }
#ifdef ASTROTIGER_CUDA
            if (offload && active && deviceInterior(face, work.batches.size() == 1))
                return;
#endif
            interface(face, nullptr, 0, active, active);
            return;
        }
        int const l = std::min(region(face.left.patch).level, region(face.right.patch).level);
        auto &reg = local_.flux[index++];
        if (l < first - 1 || l > last)
            return;
        // Register the fine time integral minus the provisional parent
        // integral. At a joint start they share a solve, dt_f=dt_c/2.
        double weight = dt * b;
        if (l >= first) {
            if (stage == 0) {
                reg = {};
                weight = -std::ldexp(weight, first - l - 1);
            } else
                weight = -weight;
        }
        bool const left = region(face.left.patch).level == l;
        interface(face, &reg, weight, left ? l >= first : l < last, left ? l < last : l >= first);
    };
    // Only inactive CT donors and any faces cut by CUDA batch boundaries
    // remain. Each donor patch finishes its volumes before its own faces.
    if (offload || (ct_ && (first > first_ || last < last_))) {
        forPatches(size(), [&](int p) {
            int const l = region(p).level;
            if (offload && l >= first && l <= last) {
                interiorFaces(p, solve);
            } else if (ct_ && (l == first - 1 || l == last + 1)) {
                for (int c = 0; c < region(p).box.volume(); ++c) {
                    if (selected({p, c})) {
                        emf_[p][c] = {};
                        volume({p, c}, true);
                    }
                }
                interiorFaces(p, solve);
            }
        });
    }
    for (auto const &face : plan_.interfaces) {
        solve(face);
    }
    if (ct_)
        synchronize(emf_, TraceAction::electric);
}

template <int D, int N>
void MHD<D, N>::reflux(int level) {
    size_t index = 0;
    for (auto const &face : plan_.interfaces)
        if (face.half >= 0) {
            auto const &reg = local_.flux[index++];
            int const sign =
                region(face.left.patch).level < region(face.right.patch).level ? 1 : -1;
            Cell const c = sign > 0 ? face.left : face.right;
            if (region(c.patch).level != level)
                continue;
            for (int f = 0; f < F; ++f)
                if (!staggered(f)) {
                    auto const modes = restrictChild<D - 1, N>(reg[f], face.half);
                    auto const lift = dgLift<double, D, N>(dg::toFace(face.axis, sign), modes);
                    for (int m = 0; m < M; ++m)
                        u_[c.patch][f][m][c.index] -= 2 * sign / h(c.patch) * lift[m];
                }
        }
}

template <int D, int N>
void MHD<D, N>::saveRates(int level, int stage, double dt) {
    auto &band = local_.bands[level];
    boundaryDofs(band.coarse, [&](size_t i, double const &, double const &, double rate) {
        band.dense[stage][i] = dt * rate;
    });
}

// Stage-matched SSPRK interpolation, Hoang et al. (2019) eq. (3.3).
// A shared trace is an independent unknown on the fine clock. Integrate
// its parent representation with the same Shu-Osher weights and EMF as
// the fine subfaces, including both halves of every split edge.
template <int D, int N>
void MHD<D, N>::parentStage(int level, int next, bool secondHalf, double dt, double weight) {
    auto &band = local_.bands[level - 1];
    bool const beginning = weight == 0;
    bool const endpoint = next == N;
    double k0 = 0, k1 = 0;
    if constexpr (N == 2)
        k0 = secondHalf ? 1. : 0.5;
    else if (next == 1) {
        k0 = secondHalf ? 5. / 8 : 0.5;
        k1 = secondHalf ? 3. / 8 : 0;
    } else if (next == 2) {
        k0 = secondHalf ? 7. / 16 : 3. / 16;
        k1 = secondHalf ? 5. / 16 : 1. / 16;
    } else {
        k0 = 3. / 8;
        k1 = 1. / 8;
    }
    for (auto &s : band.shared) {
        auto const [p, c] = s.cell;
        if (beginning)
            s.base = savedA_[p][c][s.index];
        else
            s.value = s.base + weight * ((a_[p][c][s.index] - s.base) + dt * emf_[p][c][s.index]);
    }
    auto &data = band.dense;
    boundaryDofs(band.coarse, [&](size_t i, double &value, double base, double const &) {
        if (beginning)
            data.back()[i] = value;
        if (secondHalf && endpoint)
            value = data.back()[i];
        else {
            value = base + k0 * data[0][i];
            if constexpr (N == 3)
                value += k1 * data[1][i];
        }
    });
    if (!beginning)
        for (auto &s : band.shared) {
            a_[s.cell.patch][s.cell.index][s.index] = s.value;
            if (endpoint && !secondHalf)
                s.base = s.value;
        }
}

// A joint Euler derivative already put fine donors at U + dt_f L.
// For the provisional coarse Euler solve extrapolate to U + 2 dt_f L.
// At the next (half-time) stage use the original fine Euler state.
// Restrict changes to the adjacent ring and restore it before recursion.
template <int D, int N>
void MHD<D, N>::provisional(int level, Prediction operation) {
    auto const &fine = local_.bands[level].fine;
    auto &tmp = local_.temporary;
    boundaryDofs(fine, [&](size_t i, double &v, double base, double const &) {
        if (operation == Prediction::restore)
            v = tmp[i];
        else {
            tmp[i] = v;
            if (operation == Prediction::euler)
                v += v - base;
        }
    });
    if (ct_ && operation != Prediction::restore)
        synchronize(a_, TraceAction::potential, level + 1, true);
}

template <int D, int N>
void MHD<D, N>::startSteps(Workspace &work, int level, double dt) {
    // A second half-step starts at a new synchronized time for all
    // descendants. Keep the outer interval's rollback snapshot intact.
    if (level > first_)
        for (size_t p = 0; p < size(); ++p)
            if (region(p).level >= level) {
                for (int f = 0; f < F; ++f)
                    if (!staggered(f))
                        saved_[p][f] = u_[p][f];
                if (ct_)
                    savedA_[p] = a_[p];
            }
    derivatives(work, level, last_, dt, 0);
    for (int l = level; l < last_; ++l)
        saveRates(l, 0, std::ldexp(dt, level - l));
    update(level, last_, dt, 1);
}

// All starting levels have already taken their first Euler stage. First
// complete the provisional parent RK polynomial, then advance its children
// twice. The parent limiter sees the corrected conservative endpoint.
template <int D, int N>
void MHD<D, N>::finishStep(Workspace &work, int level, double dt, bool secondHalf) {
    if (level > first_)
        parentStage(level, 1, secondHalf, dt, secondHalf ? 1 : 0);
    for (int s = 1; s < N; ++s) {
        finishStage(level);
        if (level < last_)
            provisional(level, s == 1 ? Prediction::euler : Prediction::midpoint);
        derivatives(work, level, level, dt, s);
        if (level < last_) {
            provisional(level, Prediction::restore);
            if (s == 1 && N == 3)
                saveRates(level, s, dt);
        }
        double const weight = N == 2 ? 0.5 : (s == 1 ? 0.25 : 2. / 3);
        update(level, level, dt, weight);
        if (level > first_)
            parentStage(level, s + 1, secondHalf, dt, weight);
    }
    if (level < last_) {
        finishStep(work, level + 1, 0.5 * dt, false);
        startSteps(work, level + 1, 0.5 * dt);
        finishStep(work, level + 1, 0.5 * dt, true);
        reflux(level);
    }
    finishStage(level);
    // Limiting the parent replaces its face-interior potential. Update the
    // dependent children before the next group of levels starts together.
    if (limited_ && ct_ && level < last_) {
        synchronize(a_, TraceAction::potential, level + 1, true);
        projectMagnetic(level + 1);
        checkNodes(level + 1);
    }
}

// Continuous local ADER prediction in the style of Balsara et al.
// (2009), arXiv:0811.2200. The first Picard integral is s*dt*L(U).
// For N=3 integrate the linear-in-time change of L on that predictor.
// Total degree two leaves only a spatial constant multiplying s^2.
template <int D, int N>
void MHD<D, N>::predict(Cell c, double dt) {
    static_assert(N == 2 || N == 3);
    using Table = DgModeTable<double, D, N, Degree::total>;
    auto const derivative = [&](double s) {
        auto const values = nodes(c, s);
        TimeModes result{};
        double const scale = dt / h(c.patch);
        for (int d = 0; d < D; ++d) {
            Nodes flux;
            cell_simd::forEachPack<double, ipow(Q, D)>([&]<typename V>(size_t q) {
                auto const u = simd_detail::loadNode<Node<V>>(values, q);
                if (!u.sanityCheck()) {
                    throw BadState{};
                }
                simd_detail::storeNode(flux, q, u.flux(d, ch_));
            });
            for (int f = 0; f < F; ++f) {
                auto const modal = dgAnalyze<double, D, N, lobatto>(flux[f]);
                for (int m = 0; m < linear; ++m) {
                    // P1' = P0 and P2' = 3 P1.
                    auto const [high, inverse] = Table::pairs[d][m];
                    result[f][m] -= (2 * scale / inverse) * modal[high];
                }
            }
        }
        if (!ct_) {
            auto const psi = dgAnalyze<double, D, N, lobatto>(values[State::kPsi]);
            for (int m = 0; m < linear; ++m) {
                result[State::kPsi][m] -= scale * State::kDamping * ch_ * psi[m];
            }
        }
        return result;
    };
    auto &q = prediction_[c.patch][c.index];
    q = derivative(0.);
    if constexpr (N == 3) {
        auto const end = derivative(1.);
        for (int f = 0; f < F; ++f) {
            q[f][linear] = 0.5 * (end[f][0] - q[f][0]);
        }
    }
}

template <int D, int N>
int MHD<D, N>::ticks(int p) const {
    return lastFineSteps_ == 1 ? 1 : 1 << (last_ - region(p).level);
}

template <int D, int N>
double MHD<D, N>::fraction(int p, int tick, int span, int point) const {
    // Two-point Gauss rule on the overlap of the two local time intervals.
    constexpr double offset = 0.28867513459481288225;
    int const period = ticks(p);
    return (tick % period + span * (point == 0 ? 0.5 - offset : 0.5 + offset)) / period;
}

template <int D, int N>
void MHD<D, N>::aderStep(double dt) {
    prediction_.resize(size());
    if (ct_ && lastFineSteps_ > 1) {
        predictorA_.resize(size());
    }
    double const fineDt = dt / lastFineSteps_;
    for (int tick = 0; tick < lastFineSteps_; ++tick) {
        patchTerms(first_, last_, tick, fineDt);
        for (auto const &face : plan_.interfaces) {
            interface<true>(face, nullptr, 0, true, true, tick);
        }
        // A constrained electric edge belongs to all four quadrants. Keep
        // its quadrature and its circulation on the finest clock, even when
        // one of those cells uses a longer fluid predictor. GLM has no such
        // constraint and integrates each face on its own overlap interval.
        if (ct_) {
            synchronize(emf_, TraceAction::electric);
        }
        forPatches(size(), [&](int p) {
            if (ct_) {
                for (size_t c = 0; c < a_[p].size(); ++c) {
                    auto &a = a_[p][c];
                    simd_detail::update(a, a, emf_[p][c], fineDt, 1.);
                }
            }
            if ((tick + 1) % ticks(p) == 0) {
                for (int f = 0; f < F; ++f) {
                    if (!staggered(f)) {
                        for (int m = 0; m < M; ++m) {
                            auto &row = u_[p][f][m];
                            simd_detail::update(row, row, rhs_[p][f][m], fineDt, 1.);
                        }
                    }
                }
            }
        });
        if (tick + 1 == lastFineSteps_) {
            finishStage(-1);
        } else {
            for (int level = first_ + 1; level <= last_; ++level) {
                if ((tick + 1) % (1 << (last_ - level)) == 0) {
                    finishStage(level, tick + 1);
                }
            }
        }
    }
}

template <int D, int N>
double MHD<D, N>::advance(double time, double finalTime, TimeStepping stepping) {
    if (!(time < finalTime))
        throw std::invalid_argument("AMR MHD requires an increasing time interval");
    first_ = levels_;
    last_ = 0;
    for (auto const &patch : layout_) {
        first_ = std::min(first_, patch.level);
        last_ = std::max(last_, patch.level);
    }
    bool const local = stepping == TimeStepping::subcycle && last_ > first_;
    lastFineSteps_ = local ? 1 << (last_ - first_) : 1;
    lastCellUpdates_ = 0;
    for (auto const &patch : layout_)
        lastCellUpdates_ += size_t(patch.box.volume()) << (local ? patch.level - first_ : 0);
    traffic_ = {};
    bool const ader = getOptions().hydro.integrator == "ader";
    size_t const sites = getOptions().amr.distributed ? distributed::sites() : 1;
    // CT ADER evaluates every interior on the finest clock. Other
    // subcycled solvers visit deeper patches twice as often per level.
    bool const weighted = local && !(ct_ && ader);
    if (sites != ownerSites_ || weighted != weightByLevel_) {
        if (sites > 1) {
            owners_ = distributed::partition<D>(layout_, levels_, sites, weighted);
        } else {
            owners_.clear();
        }
        ownerSites_ = sites;
        weightByLevel_ = weighted;
    }
#ifdef ASTROTIGER_CUDA
    // The public state() accessor may have been used between advances,
    // including through a reference obtained before the previous step.
    Workspace host;
    auto &cache = scratch_.value;
    bool const gpu = owners_.empty() && astro_cuda::enabled(cells());
    if (gpu && !cache) {
        int const index = astro_cuda::deviceIndex();
        cache.reset(new Workspace);
        cache->index = index;
    }
    if (!gpu && cache)
        cache->invalidate();
    Workspace &work = gpu ? *cache : host;
    work.wantStages = gpu;
#else
    Workspace work;
#endif
    double dt = std::min(timeStep(work) * lastFineSteps_, finalTime - time);
#ifdef ASTROTIGER_CUDA
    if (work.wantStages && work.staged && time + dt > time && residentStep(work, dt))
        return dt;
#endif
    // The projected magnetic modes are derived from A. Never allocate
    // residual or rollback buffers for them on the CT path.
    saved_.resize(size());
    auto copyFluid = [&](auto &destination, auto const &source) {
        forPatches(size(), [&](size_t p) {
            for (int f = 0; f < F; ++f) {
                if (!staggered(f)) {
                    destination[p][f] = source[p][f];
                }
            }
        });
    };
    copyFluid(saved_, u_);
    savedA_ = a_;
    if (rhs_.empty())
        rhs_ = saved_;
    if (ct_ && emf_.empty())
        emf_ = a_;
#ifdef ASTROTIGER_CUDA
    if (ader)
        work.invalidate();
#endif
    if (local && !ader) {
        prepareSubcycling();
        for (size_t p = 0; p < size(); ++p)
            if (region(p).level > first_) {
                local_.rollback[p] = saved_[p];
                if (ct_)
                    local_.rollbackA[p] = savedA_[p];
            }
    }
    for (int attempt = 0; attempt < 12 && time + dt > time; ++attempt) {
        try {
            if (ader) {
                aderStep(dt);
                return dt;
            }
            if (local) {
                startSteps(work, first_, dt);
                finishStep(work, first_, dt, false);
                return dt;
            }
            stage(work, dt, 1);
            if constexpr (N == 2)
                stage(work, dt, 0.5);
            else {
                stage(work, dt, 0.25);
                stage(work, dt, 2. / 3);
            }
            return dt;
        } catch (BadState const &) {
#ifdef ASTROTIGER_CUDA
            work.invalidate();
#endif
            if (local && !ader) {
                for (size_t p = 0; p < size(); ++p)
                    if (region(p).level > first_) {
                        saved_[p] = local_.rollback[p];
                        if (ct_)
                            savedA_[p] = local_.rollbackA[p];
                    }
            }
            copyFluid(u_, saved_);
            a_ = savedA_;
            projectMagnetic();
            dt *= 0.5;
        }
    }
    throw std::runtime_error("No admissible patch MHD timestep");
}

template <int D, int N>
bool MHD<D, N>::adapt(double threshold) {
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
    return regrid(makeLayout<D>(width_, std::move(tags), mode_, blockSize_));
}

template class MHD<2, 2>;
template class MHD<2, 3>;
template class MHD<3, 3>;
}    // namespace amr
