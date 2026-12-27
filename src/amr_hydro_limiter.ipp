#pragma once

namespace amr {

// SSPRK(3,3) predictors of Hoang et al. (2019), eq. (3.3), M=2.
// K0 and K1 include the donor's own dt. Match each *stage*, including
// its quadratic term, rather than just its nominal time abscissa.
template <typename I, int D, template <typename, int> class Model>
typename HydroImpl<I, D, Model>::Prediction HydroImpl<I, D, Model>::Stage::coarse(int level) const {
    static_assert(RK::stageCount() == 3 && RK::a(2, 1) == 0.25);
    if (firstLevel < 0) {
        return {};
    }
    constexpr Prediction first[] = {{}, {0.5, 0}, {3.0 / 16, 1.0 / 16}};
    constexpr Prediction second[] = {{3.0 / 8, 1.0 / 8}, {5.0 / 8, 3.0 / 8}, {7.0 / 16, 5.0 / 16}};
    return (level < firstLevel ? second : first)[index];
}

template <typename I, int D, template <typename, int> class Model>
typename HydroImpl<I, D, Model>::Prediction HydroImpl<I, D, Model>::Stage::fine() const {
    // When both levels start together the inverse stage scaling gives
    // U + 2 K0 and U + K1 on the coarse predictor's fine side.
    constexpr Prediction fromFine[] = {{}, {2, 0}, {0, 1}};
    return firstLevel < 0 ? Prediction{} : fromFine[index];
}

template <typename I, int D, template <typename, int> class Model>
auto HydroImpl<I, D, Model>::predict(Cell cell, int field, Prediction weights) const {
    auto const [p, i] = cell;
    auto const& grid = grids_[p];
    if (weights.k0 == 0 && weights.k1 == 0) {
        return cell_simd::load<double>(state(p)[field], i);
    }
    if constexpr (kAder) {
        // The waiting parent is at the midpoint of its prediction. At time
        // coordinate zero, P0 = 1, P1 = 0 and P2 = -1/2.
        static_assert(order == 3);
        using Basis = ader::Basis<D, order, Degree::total>;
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

template <typename I, int D, template <typename, int> class Model>
typename HydroImpl<I, D, Model>::Fields HydroImpl<I, D, Model>::padded(int p, Stage stage) const {
    auto const& box = region(p).box;
    if (getOptions().hydro.weno()) {
        static_assert(order == 3);
        auto const global = box.pad(1);
        auto result = Grid::createSubgrid(global.volume(), 1);
        forEach(box.slice(D - 1, box.lowerBound(D - 1)), [&](Point const &x) {
            auto const src = box.flatten(x);
            auto const dst = global.flatten(x);
            for (int f = 0; f < Grid::kFieldCount; ++f)
                std::copy_n(&state(p)[f][0][src], box.span(D - 1), &result[f][0][dst]);
        });
        weno_detail::fillGhostMeans<D>(result, global, exchange_.halos[p],
            [&](size_t q) -> Fields const & { return state(q); },
            [&](Cell c, int f, Prediction w) { return predict(c, f, w); }, stage, layout_);
        return result;
    }
    simd_detail::LimiterLayout<D> const global(box);
    constexpr int modes = hasTracer ? Grid::kModeVolume : Grid::kLowerModes;
    auto result = Grid::createSubgrid(global.count, modes);
    // Only the two last-axis ghosts interrupt successive interior rows.
    forEach(box.slice(D - 1, box.lowerBound(D - 1)), [&](Point const& x) {
        auto const src = box.flatten(x);
        auto const dst = global.rows.flatten(x);
        for (int f = 0; f < Grid::kFieldCount; ++f) {
            for (int m = 0; m < modes; ++m) {
                std::copy_n(&state(p)[f][m][src], box.span(D - 1), &result[f][m][dst]);
            }
        }
    });
    for (int d = 0; d < D; ++d) {
        for (auto const& g : exchange_.halos[p].faces[d]) {
            auto const dst = global.face(d, g.point);
            auto const [q, j] = g.donors[0];
            for (int f = 0; f < Grid::kFieldCount; ++f) {
                auto& row = result[f];
                if (g.count > 1) {
                    for (int c = 0; c < (1 << D); ++c) {
                        auto const values =
                            restrictChild<D, order>(predict(g.donors[c], f, stage.fine()), c);
                        for (int m = 0; m < modes; ++m) {
                            row[m][dst] += values[m];
                        }
                    }
                } else if (g.child >= 0) {
                    auto const values = prolong<D, order>(
                        predict(g.donors[0], f, stage.coarse(region(q).level)), g.child);
                    for (int m = 0; m < modes; ++m)
                        row[m][dst] = values[m];
                } else {
                    for (int m = 0; m < modes; ++m) {
                        row[m][dst] = state(q)[f][m][j];
                    }
                }
            }
        }
    }
    return result;
}

template <typename I, int D, template <typename, int> class Model>
auto& HydroImpl<I, D, Model>::limiterStorage(int p, int stage) {
    if constexpr (kAder) {
        return grids_[p].spaceTime_;
    } else {
        return grids_[p].stageStates_[stage];
    }
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::limit(int scratch, Stage stage, bool check,
    std::span<Moments> budget, bool synchronized) {
    if (getOptions().hydro.weno()) {
        auto const block = [&](size_t p) -> species::Block & { return grids_[p].species_; };
        auto const reconstruct = [&](int level) {
            auto const active = [&](size_t p) {
                return region(p).level >= stage.firstLevel &&
                    (level < 0 || region(p).level == level);
            };
            onOwners([&](size_t p) {
                if (!active(p))
                    return;
                auto &grid = grids_[p];
                auto &work = limiterStorage(p, scratch);
                grid.limiterSums(work, [&] { return padded(p, stage); }, check);
                grid.applySums(work);
                if (speciesCount_ > 1)
                    weno_detail::patchSpecies<D, kAder>(p, grid.cellWidth_, speciesCount_,
                        layout_, exchange_.halos[p], stage, block);
                if constexpr (isSrhd)
                    grid.enforceRealizability();
            });
            // Field::limit also stores means. Wait for every same-level
            // stencil to finish reading them before bounding the mixture.
            if (speciesCount_ > 1)
                onOwners([&](size_t p) {
                    if (active(p))
                        weno_detail::partial(block(p)).template limit<D, order, Degree::total>(
                            speciesCount_, state(p).getDensity());
                });
        };
        // Intermediate subcycling stages get every mixed donor from the
        // saved RK histories. No fresh parent coefficients are needed.
        if (stage.firstLevel >= 0 && stage.index > 0)
            reconstruct(-1);
        else
            weno_detail::reconstructLevels<D, Grid::kFieldCount>(layout_,
                partition_ ? &*partition_ : nullptr, stage.firstLevel, reconstruct,
                [&](auto const &work) { checkedPhase(work); },
                [&](size_t p) -> Fields & { return state(p); }, speciesCount_, block);
        return;
    }
    onOwners([&](size_t p) {
        if (region(p).level >= stage.firstLevel) {
            grids_[p].limiterSums(
                limiterStorage(p, scratch), [&] { return padded(p, stage); }, check);
        }
    });
    onOwners([&](size_t p) {
        if (region(p).level >= stage.firstLevel) {
            grids_[p].applySums(limiterStorage(p, scratch),
                budget.empty() ? nullptr : &budget[p], synchronized);
        }
    });
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::restoreMoments(int scratch, std::span<Moments> budget)
    requires(hasTracer)
{
    Moments total;
    total.sums = distributed::sumPatches<double, total.sums.size()>(*this,
        partition_ ? distributed::sites() : 1,
        [&](size_t p) -> auto const & { return budget[p].sums; },
        [&](size_t bytes) {
            partition_->bytes += bytes;
            ++partition_->packets;
        });
    if (!total.changed()) {
        return;
    }
    typename Moments::Projection projection;
    if (!total.project(projection)) {
        throw typename Grid::InvalidMean("Insufficient admissible slopes for AMR moment correction");
    }
    onOwners([&](size_t p) {
        grids_[p].restoreMoments(limiterStorage(p, scratch), projection);
    });
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::synchronizeTau(int p, Stage stage) requires(hasTracer) {
    auto& grid = grids_[p];
    auto const& box = region(p).box;
    auto const padded = box.pad(1);
    std::valarray<double> energy(padded.volume());
    auto const& means = grid.state().getEnergy()[0];
    forEach(box.slice(D - 1, box.lowerBound(D - 1)), [&](Point const &x) {
        std::copy_n(&means[box.flatten(x)], box.span(D - 1), &energy[padded.flatten(x)]);
    });
    auto const fill = [&](Ghost const& g) {
        auto& maximum = energy[padded.flatten(g.point)];
        for (int j = 0; j < g.count; ++j) {
            auto const [q, i] = g.donors[j];
            if (region(q).level < stage.firstLevel) {
                auto const weights = stage.coarse(region(q).level);
                auto const &donor = grids_[q];
                double value;
                if constexpr (kAder) {
                    using Basis = ader::Basis<D, order, Degree::total>;
                    constexpr int zero = Basis::average[0];
                    constexpr int two = Basis::time[Basis::time[zero].higher].higher;
                    auto const &e = donor.spaceTime_[D + 1];
                    value = e[zero][i] - 0.5 * e[two][i];
                } else {
                    value = donor.nState_[D + 1][0][i];
                    value += weights.k0 * donor.stageStates_[0][D + 1][0][i];
                    value += weights.k1 * donor.stageStates_[1][D + 1][0][i];
                }
                maximum = std::max(maximum, value);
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
    simd_detail::energyMaximum(box, energy, maximum);
    grid.updateTau(maximum);
}

}    // namespace amr
