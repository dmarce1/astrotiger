#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <stdexcept>
#include <utility>
#include <valarray>
#include <vector>

#include "amr_hydro.hpp"
#include "amr_transfer.hpp"

namespace amr {

Hydro::Hydro(int width, int levels)
  : width_(width)
  , levels_(levels) {
    // Box offsets and padded cell counts are signed ints.
    if (width < 4 || width % 4 || levels < 0 || levels > 13 || width > (32768 >> levels)) {
        throw std::invalid_argument(
            "AMR requires gridLength divisible by 4 and finest width at most 32768");
    }
    reset({{0, Region<2>(width)}});
}

void Hydro::reset(Layout const& layout) {
    validateLayout(layout, width_, levels_);
    ExchangePlan plan(layout, width_);
    grids_.clear();
    grids_.reserve(layout.size());
    for (auto const& [level, box] : layout) {
        grids_.emplace_back(box, 1.0 / (width_ << level));
    }
    exchange_ = std::move(plan);
    layout_ = layout;
}

size_t Hydro::cells() const {
    size_t n = 0;
    for (auto const& patch : layout_) {
        n += patch.box.volume();
    }
    return n;
}

std::array<double, 4> Hydro::totals() const {
    std::array<double, 4> result{};
    for (size_t p = 0; p < size(); ++p) {
        double const h = grids_[p].cellWidth_;
        for (size_t f = 0; f < result.size(); ++f) {
            result[f] += h * h * state(p)[f][0].sum();
        }
    }
    return result;
}

void Hydro::initialize(Initial const& initial) {
    for (size_t p = 0; p < size(); ++p) {
        auto const& box = region(p).box;
        grids_[p].initialize(initial, {box.lowerBound(0), box.lowerBound(1)});
    }
    limit(0);
}

// A new patch can straddle several old patches, or a feature can disappear
// from several levels at once. Only regridding needs the recursive projection.
Hydro::Modes Hydro::sample(int level, Point x, bool finalProjection) const {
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
            Grid::State<double> mean;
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

void Hydro::regrid(Layout const& layout) {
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

bool Hydro::adapt(double threshold) {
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

Hydro::Fields Hydro::padded(int p, int axis) const {
    auto const& grid = grids_[p];
    auto const local = grid.interior.pad(axis, 1);
    auto const global = region(p).box.pad(axis, 1);
    auto result = Grid::createSubgrid(local.volume(), Grid::kLowerModes);
    grid.copyInterior(result, local, axis, Grid::kLowerModes);
    for (auto const& g : exchange_.halos[p].faces[axis]) {
        int const dst = global.flatten(g.point);
        for (int f = 0; f < Grid::kFieldCount; ++f) {
            auto const [q, j] = g.donors[0];
            auto& row = result[f];
            if (g.count > 1) {
                for (int c = 0; c < 4; ++c) {
                    auto const [source, i] = g.donors[c];
                    auto const values =
                        restrictChild<2, order>(cell_simd::load<double>(state(source)[f], i), c);
                    for (int m = 0; m < Grid::kLowerModes; ++m) {
                        row[m][dst] += values[m];
                    }
                }
            } else if (g.child >= 0) {
                auto const values =
                    prolong<2, order>(cell_simd::load<double>(state(q)[f], j), g.child);
                for (int m = 0; m < Grid::kLowerModes; ++m) {
                    row[m][dst] = values[m];
                }
            } else {
                for (int m = 0; m < Grid::kLowerModes; ++m) {
                    row[m][dst] = state(q)[f][m][j];
                }
            }
        }
    }
    return result;
}

void Hydro::limit(int stage, bool check) {
    for (int p = 0; p < int(size()); ++p) {
        auto& grid = grids_[p];
        grid.limiterSums(grid.stageStates_[stage], [&](int d) { return padded(p, d); }, check);
    }
    for (auto& grid : grids_) {
        grid.applySums(grid.stageStates_[stage]);
    }
}

void Hydro::synchronizeTau(int p) {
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
            maximum = std::max(maximum, state(q).getEnergy()[0][i]);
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
    auto& maximum = grid.stageStates_.back()[0][0];
    int const stride = padded.span(1);
    forEach(box, [&](Point x) {
        int const center = padded.flatten(x);
        double value = 0;
        for (int row : {center - stride, center, center + stride}) {
            value = std::max({value, energy[row - 1], energy[row], energy[row + 1]});
        }
        maximum[box.flatten(x)] = value;
    });
    grid.updateTau<true>(maximum);
}

// One Riemann solve per fine quadrature point. Both lifts use that same
// flux, with the subface Jacobian on the coarse side and each cell's own h.
void Hydro::flux(Interface const& face, double dt, int stage) {
    int const axis = face.axis;
    auto const trace = [&](Cell cell, int sign, bool coarse) {
        Grid::FaceValues<double> values;
        for (int f = 0; f < Grid::kFieldCount; ++f) {
            auto const modes = cell_simd::load<double>(state(cell.patch)[f], cell.index);
            auto edge = dgTrace<double, 2, order>(dg::toFace(axis, sign), modes);
            if (coarse) {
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
    auto const lift = [&](Cell cell, int sign, bool coarse) {
        auto& grid = grids_[cell.patch];
        auto& residual = grid.stageStates_[stage];
        double const scale = -sign * 2 * dt / grid.cellWidth_;
        for (int f = 0; f < Grid::kFieldCount; ++f) {
            std::array<double, Grid::kModeSurface> modal;
            std::copy_n(left[f].begin(), modal.size(), modal.begin());
            if (coarse) {
                modal = restrictChild<1, order>(modal, face.half);
            }
            auto const increment = dgLift<double, 2, order>(dg::toFace(axis, sign), modal);
            for (int m = 0; m < Grid::kModeVolume; ++m) {
                residual[f][m][cell.index] += scale * increment[m];
            }
        }
    };
    lift(face.left, 1, delta > 0);
    lift(face.right, -1, delta < 0);
}

void Hydro::attempt(double dt) {
    for (int s = 0; s < RK::stageCount(); ++s) {
        for (auto& grid : grids_) {
            grid.prepareStage(s);
        }
        limit(s, s != 0);
        for (auto& grid : grids_) {
            grid.stageDerivative(dt, s);
        }
        for (auto const& face : exchange_.interfaces) {
            flux(face, dt, s);
        }
    }
    for (auto& grid : grids_) {
        grid.combineStages(RK::stageCount(), RK::b);
    }
    limit(RK::stageCount() - 1);
    for (int p = 0; p < int(size()); ++p) {
        synchronizeTau(p);
    }
}

double Hydro::advance(double time, double finalTime) {
    std::array<double, 2> rates{};
    for (auto& grid : grids_) {
        // Stage zero is the accepted state. Reject bad input before evaluating
        // wave speeds since halving the step cannot change this mean.
        grid.checkMeans();
        auto const speeds = grid.snapshotSpeeds();
        for (int d = 0; d < 2; ++d) {
            rates[d] = std::max(rates[d], speeds[d] / grid.cellWidth_);
        }
    }
    double dt = std::min(finalTime - time, RK::cfl() / ((2 * order - 1) * (rates[0] + rates[1])));
    while (time + dt > time) {
        try {
            attempt(dt);
            return dt;
        } catch (Grid::InvalidMean const&) {
            // All patches restart stage zero from the same accepted snapshot.
            dt *= 0.5;
        }
    }
    for (auto& grid : grids_) {
        grid.prepareStage(0);
    }
    throw std::runtime_error("AMR hydro time step stalled");
}

}    // namespace amr
