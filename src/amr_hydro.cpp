#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <valarray>
#include <vector>

#include "amr_hydro.hpp"
#include "amr_transfer.hpp"

namespace amr {

template <typename I>
HydroImpl<I>::HydroImpl(int width, int levels)
  : width_(width)
  , levels_(levels) {
    // Box offsets and padded cell counts are signed ints.
    if (width < 4 || width % 4 || levels < 0 || levels > 13 || width > (32768 >> levels)) {
        throw std::invalid_argument(
            "AMR requires gridLength divisible by 4 and finest width at most 32768");
    }
    reset({{0, Region<2>(width)}});
}

template <typename I>
void HydroImpl<I>::reset(Layout const& layout) {
    validateLayout(layout, width_, levels_);
    ExchangePlan plan(layout, width_);
    rollback_.clear();
    corrections_.clear();
    lastCellUpdates_ = 0;
    lastFineSteps_ = 0;
    grids_.clear();
    grids_.reserve(layout.size());
    for (auto const& [level, box] : layout) {
        grids_.emplace_back(box, 1.0 / (width_ << level));
    }
    exchange_ = std::move(plan);
    layout_ = layout;
}

template <typename I>
size_t HydroImpl<I>::cells() const {
    size_t n = 0;
    for (auto const& patch : layout_) {
        n += patch.box.volume();
    }
    return n;
}

template <typename I>
std::array<double, 4> HydroImpl<I>::totals() const {
    std::array<double, 4> result{};
    for (size_t p = 0; p < size(); ++p) {
        double const h = grids_[p].cellWidth_;
        for (size_t f = 0; f < result.size(); ++f) {
            result[f] += h * h * state(p)[f][0].sum();
        }
    }
    return result;
}

template <typename I>
void HydroImpl<I>::initialize(Initial const& initial) {
    for (size_t p = 0; p < size(); ++p) {
        auto const& box = region(p).box;
        grids_[p].initialize(initial, {box.lowerBound(0), box.lowerBound(1)});
    }
    limit(0, {0, -1});
}

// A new patch can straddle several old patches, or a feature can disappear
// from several levels at once. Only regridding needs the recursive projection.
template <typename I>
typename HydroImpl<I>::Modes HydroImpl<I>::sample(int level, Point x, bool finalProjection) const {
    auto const [p, i] = ExchangePlan::locate(layout_, level, x);
    auto const source = region(p).level;
    Modes result;
    if (source > level) {
        for (int c = 0; c < 4; ++c) {
            auto const fine = sample(level + 1, childPoint(x, c), false);
            for (int f = 0; f < Grid::kFieldCount; ++f) {
                auto const term = restrictChild<2, order>(fine[f], c);
                for (int m = 0; m < Grid::kModeVolume; ++m) {
                    result[f][m] += term[m];
                }
            }
        }
        // Coarsening may overshoot. Bound the final projected polynomial
        // without limiting unchanged patches or intermediate projections.
        if (finalProjection) {
            typename Grid::template State<double> mean;
            for (int f = 0; f < Grid::kFieldCount; ++f) {
                mean[f] = result[f][0];
            }
            double const theta = Grid::positiveScale(mean, result);
            for (auto& field : result) {
                for (int m = 1; m < Grid::kModeVolume; ++m) {
                    field[m] *= theta;
                }
            }
        }
    } else {
        for (int f = 0; f < Grid::kFieldCount; ++f) {
            result[f] = cell_simd::load<double>(state(p)[f], i);
        }
        for (int l = source + 1; l <= level; ++l) {
            int const c = childIndex({x[0] >> (level - l), x[1] >> (level - l)});
            for (auto& field : result) {
                field = prolong<2, order>(field, c);
            }
        }
    }
    return result;
}

template <typename I>
void HydroImpl<I>::regrid(Layout const& layout) {
    validateLayout(layout, width_, levels_);
    // Stage only the new solution. Release old RK storage before allocating
    // the new stages. Same-resolution transfers copy all modes exactly.
    std::vector<Fields> remapped;
    remapped.reserve(layout.size());
    for (auto const& [level, box] : layout) {
        auto& out = remapped.emplace_back(Grid::createSubgrid(box.volume()));
        forEach(box, [&](Point x) {
            auto const values = sample(level, x, true);
            auto const i = box.flatten(x);
            for (int f = 0; f < Grid::kFieldCount; ++f) {
                cell_simd::store(out[f], i, values[f]);
            }
        });
    }
    reset(layout);
    for (size_t p = 0; p < size(); ++p) {
        state(p).swap(remapped[p]);
    }
}

template <typename I>
bool HydroImpl<I>::adapt(double threshold) {
    if (levels_ == 0) {
        return false;
    }
    if (!(threshold > 0 && std::isfinite(threshold))) {
        throw std::invalid_argument("AMR threshold must be finite and positive");
    }
    std::vector<std::vector<Point>> tags(levels_);
    auto const tag = [&](Cell cell, bool refine) {
        auto const& [level, box] = region(cell.patch);
        int const stride = box.span(1);
        Point const x{
            box.lowerBound(0) + cell.index / stride, box.lowerBound(1) + cell.index % stride};
        // Keep existing refinement for weaker jumps than those that trigger it.
        if (level > 0) {
            tags[level - 1].push_back(parent(x));
        }
        if (refine && level < levels_) {
            tags[level].push_back(x);
        }
    };
    auto const compare = [&](Cell a, Cell b) {
        auto const& u = state(a.patch);
        auto const& v = state(b.patch);
        auto const jump = [&](double l, double r) { return std::abs(r - l) / std::max(l, r); };
        double const indicator =
            std::max(jump(u.getDensity()[0][a.index], v.getDensity()[0][b.index]),
                jump(u.getEnergy()[0][a.index], v.getEnergy()[0][b.index]));
        if (indicator >= 0.5 * threshold) {
            tag(a, indicator >= threshold);
            tag(b, indicator >= threshold);
        }
    };
    for (int p = 0; p < int(size()); ++p) {
        auto const& box = region(p).box;
        for (int d = 0; d < 2; ++d) {
            int const stride = box.strides()[d];
            forEach(box.shrink(d, {0, 1}), [&](Point x) {
                int const i = box.flatten(x);
                compare({p, i}, {p, i + stride});
            });
        }
    }
    for (auto const& face : exchange_.interfaces) {
        compare(face.left, face.right);
    }
    auto const next = makeLayout(width_, std::move(tags));
    if (std::equal(layout_.begin(), layout_.end(), next.begin(), next.end(),
            [](auto const& a, auto const& b) { return a.level == b.level && a.box == b.box; })) {
        return false;
    }
    regrid(next);
    return true;
}

// SSPRK(3,3) predictors of Hoang et al. (2019), eq. (3.3), M=2.
// K0 and K1 include the donor's own dt. Match each *stage*, including
// its quadratic term, rather than just its nominal time abscissa.
template <typename I>
typename HydroImpl<I>::Prediction HydroImpl<I>::Stage::coarse(int level) const {
    static_assert(RK::stageCount() == 3 && RK::a(2, 1) == 0.25);
    if (firstLevel < 0) {
        return {};
    }
    constexpr Prediction first[] = {{}, {0.5, 0}, {3.0 / 16, 1.0 / 16}};
    constexpr Prediction second[] = {{3.0 / 8, 1.0 / 8}, {5.0 / 8, 3.0 / 8}, {7.0 / 16, 5.0 / 16}};
    return (level < firstLevel ? second : first)[index];
}

template <typename I>
typename HydroImpl<I>::Prediction HydroImpl<I>::Stage::fine() const {
    // When both levels start together the inverse stage scaling gives
    // U + 2 K0 and U + K1 on the coarse predictor's fine side.
    constexpr Prediction fromFine[] = {{}, {2, 0}, {0, 1}};
    return firstLevel < 0 ? Prediction{} : fromFine[index];
}

template <typename I>
auto HydroImpl<I>::predict(Cell cell, int field, Prediction weights) const {
    auto const [p, i] = cell;
    auto const& grid = grids_[p];
    if (weights.k0 == 0 && weights.k1 == 0) {
        return cell_simd::load<double>(state(p)[field], i);
    }
    if constexpr (kAder) {
        // The waiting parent is at the midpoint of its prediction. At time
        // coordinate zero, P0 = 1, P1 = 0 and P2 = -1/2.
        static_assert(order == 3);
        using Basis = ader::Basis<2, order, Degree::total>;
        auto const& q = grid.spaceTime_[field];
        std::array<double, Grid::kModeVolume> modes;
        for (int m = 0; m < Grid::kModeVolume; ++m) {
            int const zero = Basis::average[m];
            int const one = Basis::time[zero].higher;
            int const two = one < 0 ? -1 : Basis::time[one].higher;
            modes[m] = q[zero][i] - (two < 0 ? 0.0 : 0.5 * q[two][i]);
        }
        return modes;
    } else {
        auto modes = cell_simd::load<double>(grid.nState_[field], i);
        for (int m = 0; m < Grid::kModeVolume; ++m) {
            modes[m] += weights.k0 * grid.stageStates_[0][field][m][i];
            if (weights.k1 != 0) {
                modes[m] += weights.k1 * grid.stageStates_[1][field][m][i];
            }
        }
        return modes;
    }
}

template <typename I>
typename HydroImpl<I>::Fields HydroImpl<I>::padded(int p, Stage stage) const {
    auto const& box = region(p).box;
    auto const global = box.pad(1);
    auto result = Grid::createSubgrid(global.volume());
    for (int f = 0; f < Grid::kFieldCount; ++f) {
        for (int m = 0; m < Grid::kModeVolume; ++m) {
            auto const& row = state(p)[f][m];
            int dst = global.flatten({box.lowerBound(0), box.lowerBound(1)});
            for (int i = 0; i < box.volume(); i += box.span(1)) {
                std::copy_n(&row[i], box.span(1), &result[f][m][dst]);
                dst += global.span(1);
            }
        }
    }
    for (auto const& face : exchange_.halos[p].faces) {
        for (auto const& g : face) {
            int const dst = global.flatten(g.point);
            auto const [q, j] = g.donors[0];
            for (int f = 0; f < Grid::kFieldCount; ++f) {
                auto& row = result[f];
                if (g.count > 1) {
                    for (int c = 0; c < 4; ++c) {
                        auto const values =
                            restrictChild<2, order>(predict(g.donors[c], f, stage.fine()), c);
                        for (int m = 0; m < Grid::kModeVolume; ++m) {
                            row[m][dst] += values[m];
                        }
                    }
                } else if (g.child >= 0) {
                    auto const values = prolong<2, order>(
                        predict(g.donors[0], f, stage.coarse(region(q).level)), g.child);
                    cell_simd::store(row, dst, values);
                } else {
                    for (int m = 0; m < Grid::kModeVolume; ++m) {
                        row[m][dst] = state(q)[f][m][j];
                    }
                }
            }
        }
    }
    return result;
}

template <typename I>
auto& HydroImpl<I>::limiterStorage(int p, int stage) {
    if constexpr (kAder) {
        return grids_[p].spaceTime_;
    } else {
        return grids_[p].stageStates_[stage];
    }
}

template <typename I>
void HydroImpl<I>::limit(int scratch, Stage stage, bool check) {
    for (int p = 0; p < int(size()); ++p) {
        if (region(p).level >= stage.firstLevel) {
            grids_[p].limiterSums(
                limiterStorage(p, scratch), [&] { return padded(p, stage); }, check);
        }
    }
    for (int p = 0; p < int(size()); ++p) {
        if (region(p).level >= stage.firstLevel) {
            grids_[p].applySums(limiterStorage(p, scratch));
        }
    }
}

template <typename I>
void HydroImpl<I>::synchronizeTau(int p, Stage stage) {
    auto& grid = grids_[p];
    auto const& box = region(p).box;
    auto const padded = box.pad(1);
    std::valarray<double> energy(padded.volume());
    auto const& means = grid.state().getEnergy()[0];
    forEach(box, [&](Point x) { energy[padded.flatten(x)] = means[box.flatten(x)]; });
    auto const fill = [&](Ghost const& g) {
        auto& maximum = energy[padded.flatten(g.point)];
        for (int j = 0; j < g.count; ++j) {
            auto const [q, i] = g.donors[j];
            if (region(q).level < stage.firstLevel) {
                auto const weights = stage.coarse(region(q).level);
                maximum =
                    std::max(maximum, predict(g.donors[j], Grid::kDimensionCount + 1, weights)[0]);
            } else {
                maximum = std::max(maximum, state(q).getEnergy()[0][i]);
            }
        }
    };
    auto const& halo = exchange_.halos[p];
    for (auto const& face : halo.faces) {
        for (auto const& g : face) {
            fill(g);
        }
    }
    for (auto const& g : halo.corners) {
        fill(g);
    }
    auto& maximum = limiterStorage(p, RK::stageCount() - 1)[0][0];
    int const stride = padded.span(1);
    forEach(box, [&](Point x) {
        int const center = padded.flatten(x);
        double value = 0;
        for (int row : {center - stride, center, center + stride}) {
            value = std::max({value, energy[row - 1], energy[row], energy[row + 1]});
        }
        maximum[box.flatten(x)] = value;
    });
    grid.template updateTau<true>(maximum);
}

// One Riemann solve per fine quadrature point. Both lifts use that same
// flux, with the subface Jacobian on the coarse side and each cell's own h.
template <typename I>
typename HydroImpl<I>::FaceFlux HydroImpl<I>::solve(
    Interface const& face, Prediction coarse, Prediction fine) const
    requires(!kAder)
{
    int const axis = face.axis;
    auto const trace = [&](Cell cell, int sign, bool onCoarseSide) {
        typename Grid::template FaceValues<double> values;
        auto const weights = onCoarseSide ? coarse : fine;
        Modes modes;
        for (int f = 0; f < Grid::kFieldCount; ++f) {
            modes[f] = predict(cell, f, weights);
        }
        if (weights.k0 != 0 || weights.k1 != 0) {
            typename Grid::template State<double> mean;
            for (int f = 0; f < Grid::kFieldCount; ++f) {
                mean[f] = modes[f][0];
            }
            if (!mean.sanityCheck()) {
                throw typename Grid::InvalidMean();
            }
            double const theta = Grid::positiveScale(mean, modes);
            for (auto& field : modes) {
                for (int m = 1; m < Grid::kModeVolume; ++m) {
                    field[m] *= theta;
                }
            }
        }
        for (int f = 0; f < Grid::kFieldCount; ++f) {
            auto edge = dgTrace<double, 2, order>(dg::toFace(axis, sign), modes[f]);
            if (onCoarseSide) {
                edge = prolong<1, order>(edge, face.half);
            }
            values[f] = dgSynthesize<double, 1, order, kSolverQuadrature>(edge);
        }
        return values;
    };
    int const delta = region(face.right.patch).level - region(face.left.patch).level;
    auto left = trace(face.left, 1, delta > 0);
    auto const right = trace(face.right, -1, delta < 0);
    Grid::projectFlux(left, right, axis);
    FaceFlux flux;
    for (int f = 0; f < Grid::kFieldCount; ++f) {
        std::copy_n(left[f].begin(), Grid::kModeSurface, flux[f].begin());
    }
    return flux;
}

// The traced 2D polynomial has coordinates (time, tangential distance).
// Only the coarse side is restricted to the fine space-time rectangle.
template <typename I>
typename HydroImpl<I>::FaceFlux HydroImpl<I>::aderFlux(Interface const& face, int timeHalf) const
    requires(kAder)
{
    auto const trace = [&](Cell cell, int sign, bool coarse) {
        auto const& grid = grids_[cell.patch];
        auto const side = dg::toFace(face.axis + 1, sign);
        if (!coarse) {
            return grid.template aderTrace<double>(cell.index, side);
        }
        std::array<std::array<double, Grid::kNodeVolume>, Grid::kFieldCount> nodes;
        for (int f = 0; f < Grid::kFieldCount; ++f) {
            auto const q = cell_simd::load<double>(grid.spaceTime_[f], cell.index);
            auto const edge = dgTrace<double, 3, order>(side, q);
            auto const part = timeHalf < 0 ? prolongSpatial<order>(edge, face.half) :
                                             prolong<2, order>(edge, (face.half << 1) | timeHalf);
            nodes[f] = dgSynthesize<double, 2, order, kSolverQuadrature>(part);
        }
        return nodes;
    };
    int const delta = region(face.right.patch).level - region(face.left.patch).level;
    auto left = trace(face.left, 1, delta > 0);
    auto const right = trace(face.right, -1, delta < 0);
    Grid::projectAderFlux(left, right, face.axis);
    FaceFlux result;
    using Basis = ader::Basis<1, order, Degree::total>;
    for (int f = 0; f < Grid::kFieldCount; ++f) {
        for (int m = 0; m < Grid::kModeSurface; ++m) {
            result[f][m] = left[f][Basis::average[m]];
        }
    }
    return result;
}

template <typename I>
void HydroImpl<I>::lift(
    Interface const& face, int sign, FaceFlux const& flux, double dt, int stage) {
    Cell const cell = sign > 0 ? face.left : face.right;
    bool const coarse =
        region(cell.patch).level < region(sign > 0 ? face.right.patch : face.left.patch).level;
    auto& grid = grids_[cell.patch];
    auto& residual = [&]() -> Fields& {
        if constexpr (kAder) {
            return grid.np1State_;
        } else {
            return grid.stageStates_[stage];
        }
    }();
    double const scale = -sign * 2 * dt / grid.cellWidth_;
    for (int f = 0; f < Grid::kFieldCount; ++f) {
        auto const modal = coarse ? restrictChild<1, order>(flux[f], face.half) : flux[f];
        auto const increment = dgLift<double, 2, order>(dg::toFace(face.axis, sign), modal);
        for (int m = 0; m < Grid::kModeVolume; ++m) {
            residual[f][m][cell.index] += scale * increment[m];
        }
    }
}

template <typename I>
void HydroImpl<I>::subcycleFlux(
    Interface const& face, FaceFlux& correction, double fineDt, Stage stage)
    requires(!kAder)
{
    int const left = region(face.left.patch).level;
    int const right = region(face.right.patch).level;
    int const coarse = std::min(left, right);
    int const sign = left == coarse ? 1 : -1;
    int const s = stage.index;
    bool const first = coarse >= stage.firstLevel;
    auto const flux = solve(face, stage.coarse(coarse), {});
    lift(face, -sign, flux, fineDt, s);

    // The coarse predictor needs only K0 and K1. Register the negative
    // provisional flux and both fine integrals, in units of the coarse dt.
    // The very first stage is shared by both sides.
    if (first && s == 0) {
        lift(face, sign, flux, 2 * fineDt, s);
        for (int f = 0; f < Grid::kFieldCount; ++f) {
            for (int m = 0; m < Grid::kModeSurface; ++m) {
                correction[f][m] = -0.5 * RK::b(s) * flux[f][m];
            }
        }
        return;
    }
    if (first && s == 1) {
        auto const provisional = solve(face, {}, stage.fine());
        lift(face, sign, provisional, 2 * fineDt, s);
        for (int f = 0; f < Grid::kFieldCount; ++f) {
            for (int m = 0; m < Grid::kModeSurface; ++m) {
                correction[f][m] -= RK::b(s) * provisional[f][m];
            }
        }
    }
    for (int f = 0; f < Grid::kFieldCount; ++f) {
        for (int m = 0; m < Grid::kModeSurface; ++m) {
            correction[f][m] += 0.5 * RK::b(s) * flux[f][m];
        }
    }
    if (!first && s == 2) {
        // K2 has no provisional mixed-face flux. Fold in the correction
        // before the common RK combination and positivity limiter.
        lift(face, sign, correction, 2 * fineDt / RK::b(s), s);
    }
}

template <typename I>
void HydroImpl<I>::attempt(double dt, int coarsest, int finest) {
    bool const local = finest > coarsest;
    auto const stepSize = [&](int level) { return local ? dt / (1 << (level - coarsest)) : dt; };
    // At fine tick i, level l starts iff 2^(finest-l) divides i.
    // A waiting level retains its RK increments or ADER space-time predictor.
    auto const firstLevel = [&](unsigned tick) {
        return !local ? -1 : tick == 0 ? coarsest : finest - std::countr_zero(tick);
    };
    for (int tick = 0; tick < lastFineSteps_; ++tick) {
        int const start = firstLevel(tick);
        int const finish = firstLevel(tick + 1);
        if constexpr (kAder) {
            for (size_t p = 0; p < size(); ++p) {
                int const level = region(p).level;
                if (level >= start) {
                    grids_[p].aderPredict(stepSize(level));
                }
            }
            // Each fine step contributes directly to the pending coarse
            // corrector. Neither a coarse Riemann solve nor reflux is needed.
            for (auto const& face : exchange_.interfaces) {
                int const left = region(face.left.patch).level;
                int const right = region(face.right.patch).level;
                int const level = std::max(left, right);
                if (level >= start) {
                    int const half =
                        local && left != right ? int(std::min(left, right) < start) : -1;
                    auto const flux = aderFlux(face, half);
                    lift(face, 1, flux, stepSize(level), 0);
                    lift(face, -1, flux, stepSize(level), 0);
                }
            }
        } else {
            if (local) {
                for (size_t p = 0; p < size(); ++p) {
                    int const level = region(p).level;
                    if (level >= start && level > coarsest) {
                        grids_[p].nState_.swap(grids_[p].np1State_);
                    }
                }
            }
            for (int s = 0; s < RK::stageCount(); ++s) {
                Stage const stage{s, start};
                for (size_t p = 0; p < size(); ++p) {
                    if (region(p).level >= start) {
                        grids_[p].prepareStage(s);
                    }
                }
                limit(s, stage, s != 0);
                for (size_t p = 0; p < size(); ++p) {
                    int const level = region(p).level;
                    if (level >= start) {
                        grids_[p].stageDerivative(stepSize(level), s);
                    }
                }
                size_t mixed = 0;
                for (auto const& face : exchange_.interfaces) {
                    int const level =
                        std::max(region(face.left.patch).level, region(face.right.patch).level);
                    if (local && face.half >= 0) {
                        if (level >= start) {
                            subcycleFlux(face, corrections_[mixed], stepSize(level), stage);
                        }
                        ++mixed;
                    } else if (level >= start) {
                        auto const flux = solve(face, {}, {});
                        lift(face, 1, flux, stepSize(level), s);
                        lift(face, -1, flux, stepSize(level), s);
                    }
                }
            }
            for (size_t p = 0; p < size(); ++p) {
                if (region(p).level >= finish) {
                    grids_[p].combineStages(RK::stageCount(), RK::b);
                }
            }
        }
        // A still-open parent is halfway through its step at this endpoint.
        Stage const endpoint{0, finish};
        limit(RK::stageCount() - 1, endpoint);
        for (int p = 0; p < int(size()); ++p) {
            if (region(p).level >= finish) {
                synchronizeTau(p, endpoint);
            }
        }
    }
}

template <typename I>
double HydroImpl<I>::advance(double time, double finalTime, TimeStepping stepping) {
    int coarsest = levels_, finest = 0;
    for (auto const& patch : layout_) {
        coarsest = std::min(coarsest, patch.level);
        finest = std::max(finest, patch.level);
    }
    if (stepping == TimeStepping::synchronized) {
        coarsest = finest;
    }
    bool const local = finest > coarsest;
    lastFineSteps_ = 1 << (finest - coarsest);
    lastCellUpdates_ = 0;
    std::array<double, 2> rates{};
    for (size_t p = 0; p < size(); ++p) {
        auto& grid = grids_[p];
        grid.checkMeans();
        auto const speeds = grid.snapshotSpeeds();
        int const count = local ? 1 << (region(p).level - coarsest) : 1;
        lastCellUpdates_ += count * size_t(region(p).box.volume());
        for (int d = 0; d < 2; ++d) {
            rates[d] = std::max(rates[d], speeds[d] / (grid.cellWidth_ * count));
        }
    }
    double dt = std::min(finalTime - time, I::cfl() / ((2 * order - 1) * (rates[0] + rates[1])));
    if (local && !kAder) {
        if (rollback_.empty()) {
            rollback_.resize(size());
            corrections_.resize(std::count_if(exchange_.interfaces.begin(),
                exchange_.interfaces.end(), [](Interface const& face) { return face.half >= 0; }));
            for (size_t p = 0; p < size(); ++p) {
                if (region(p).level > coarsest) {
                    rollback_[p] = Grid::createSubgrid(region(p).box.volume());
                }
            }
        }
        // Only levels taking multiple steps overwrite their initial snapshot.
        for (size_t p = 0; p < size(); ++p) {
            if (region(p).level > coarsest) {
                rollback_[p].swap(grids_[p].nState_);
            }
        }
    }
    while (time + dt > time) {
        try {
            attempt(dt, coarsest, finest);
            return dt;
        } catch (typename Grid::InvalidMean const&) {
            // Retry the complete hierarchy from the last synchronization.
            for (size_t p = 0; p < size(); ++p) {
                if constexpr (kAder) {
                    state(p) = grids_[p].nState_;
                } else if (region(p).level > coarsest) {
                    state(p) = rollback_[p];
                } else {
                    grids_[p].prepareStage(0);
                }
            }
            dt *= 0.5;
        }
    }
    throw std::runtime_error("AMR hydro time step stalled");
}

template class HydroImpl<Hydro::RK>;
template class HydroImpl<Ader>;

}    // namespace amr
