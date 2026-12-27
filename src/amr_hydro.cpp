#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <functional>
#include <limits>
#include <memory>
#include <numeric>
#include <optional>
#include <span>
#include <stdexcept>
#include <string_view>
#include <type_traits>
#include <utility>
#include <valarray>
#include <vector>

#include "amr_hydro.hpp"
#include "amr_moment_sum.hpp"
#include "amr_parallel.hpp"
#include "amr_simd.hpp"
#include "amr_transfer.hpp"
#ifdef ASTROTIGER_CUDA
#include "amr_profile.hpp"
#include "cuda_hydro.hpp"
#include "species_positivity.hpp"
#endif
#ifdef ASTROTIGER_HELMHOLTZ
#include "helmholtz_state.hpp"
#endif
#include "srhd_state.hpp"

namespace amr {

template <typename I, int D, template <typename, int> class Model>
HydroImpl<I, D, Model>::HydroImpl(int width, int levels, Layout const &layout,
    std::vector<size_t> owners, Options::Grid::Omega omega, cosmology::ScaleFactor scale,
    bool keepIndex)
  : width_(width), levels_(levels), mode_(LayoutMode::patch), blockSize_(4),
    omega_(omega), scale_(scale) {
    if (owners.size() != layout.size() || width < 2 || levels < 0 || levels > 14 ||
        width > (32768 >> levels) ||
        std::ranges::any_of(owners, [](size_t i) { return i >= distributed::sites(); })) {
        throw std::invalid_argument("Invalid distributed AMR decomposition");
    }
    auto plan = planFor(layout);
    // Only workers routing moving particles need spatial lookup after setup.
    if (!keepIndex) {
        plan.index = {};
    }
    partition_.emplace(layout, plan, std::move(owners), omega_.rotating());
    plan.interfaces.shrink_to_fit();
    install(layout, std::move(plan));
}

// No locality may continue to the next exchange if a peer needs to retry.
// Keep the serial path free of collectives and propagate the original error.
template <typename I, int D, template <typename, int> class Model>
template <typename F>
void HydroImpl<I, D, Model>::checkedPhase(F const &work) {
    if (!partition_) {
        work();
        return;
    }
    std::exception_ptr error;
    double failure = 0;
    try {
        work();
    } catch (typename Grid::InvalidMean const &) {
        failure = 1;
    } catch (...) {
        failure = 2;
        error = std::current_exception();
    }
    failure = distributed::maximum({0, 0, 0, failure})[3];
    if (failure == 2) {
        if (error) {
            std::rethrow_exception(error);
        }
        throw std::runtime_error("Another AMR locality failed");
    }
    if (failure == 1) {
        throw typename Grid::InvalidMean();
    }
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::exchangeTraces(
    int start, Trace what, distributed::InteriorWork const *during) {
    if (!partition_) {
        return;
    }
    constexpr size_t modes = Grid::kFieldCount * Grid::kModeVolume;
    size_t count = modes;
    if constexpr (kAder) {
        if (what == Trace::predictor) {
            count = Grid::kFieldCount * grids_.front().spaceTime_[0].size();
        }
    }
    bool const increment = what == Trace::rkFirst || what == Trace::rkSecond;
    // Append only the coefficients needed by the shared Riemann solve to
    // each existing HPX packet. A waiting parent keeps its two increments.
    size_t extra = increment ? modes : 0;
    bool const predictor = what == Trace::predictor;
    bool const first = predictor || what == Trace::limitedStart;
    bool const trace = first || what == Trace::limited;
    if (speciesCount_ > 1) {
        size_t const n = speciesCount_;
        if (trace)
            count += n * ((predictor ? kModeSize<D + 1, order> : Grid::kModeVolume) + first);
        if (increment)
            extra += n * Grid::kModeVolume;
        if (what == Trace::limitedStart && start >= 0)
            extra += n * (Grid::kModeVolume - 1);
    }
    auto const visit = [&](Cell c, bool mixed, auto const &transfer) {
        auto &grid = grids_[c.patch];
        auto const send = [&](auto &values) {
            for (auto &field : values) {
                for (auto &mode : field) {
                    transfer(mode[c.index]);
                }
            }
        };
        if (speciesCount_ > 1 && (trace || (mixed && increment))) {
            auto& b = grid.species_;
            auto const plane = [&](auto& values) {
                for (size_t i = c.index; i < values.size(); i += b.cells)
                    transfer(values[i]);
            };
            auto& field = predictor ? b.increments[0] :
                increment ? b.increments[what == Trace::rkFirst ? 0 : 1] : b.trial;
            plane(field.density);
            plane(field.higher);
            if (first) {
                // The original means also anchor extrapolated tracer fractions.
                // Only mixed RK faces form a polynomial from the old state.
                auto& initial = b.substep ? b.previous : static_cast<species::Field&>(b);
                plane(initial.density);
                if (mixed && !predictor && start >= 0)
                    plane(initial.higher);
            }
        }
        if constexpr (kAder) {
            if (what == Trace::predictor) {
                send(grid.spaceTime_);
                return;
            }
        }
        send(grid.np1State_);
        if constexpr (!kAder) {
            // The two coarse increments stay resident through the child steps.
            if (mixed && what == Trace::rkStart && !owns(c.patch)) {
                for (int f = 0; f < Grid::kFieldCount; ++f) {
                    for (int m = 0; m < Grid::kModeVolume; ++m) {
                        grid.nState_[f][m][c.index] = grid.np1State_[f][m][c.index];
                    }
                }
            } else if (mixed && increment) {
                send(grid.stageStates_[what == Trace::rkFirst ? 0 : 1]);
            }
        }
    };
    partition_->halos(start, layout_, count, extra, visit, during);
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::exchangeGravityPotential(std::vector<std::vector<double>> &phi) {
    if (!partition_) {
        return;
    }
    for (size_t p = 0; p < size(); ++p) {
        if (!owns(p)) {
            phi[p].resize(partition_->ghostCount(p));
        }
    }
    // Reuse the patch trace ordering, including the compact mortar
    // indices. Idle owners participate with an empty exchange.
    partition_->halos(0, layout_, 1, 0, [&](Cell c, bool, auto const &transfer) {
        transfer(phi[c.patch][c.index]);
    });
}

template <typename I, int D, template <typename, int> class Model>
HydroImpl<I, D, Model>::HydroImpl(int width, int levels, LayoutMode mode, int blockSize,
    Options::Grid::Omega omega, cosmology::ScaleFactor scale)
  : width_(width)
  , levels_(levels)
  , mode_(mode)
  , blockSize_(blockSize)
  , omega_(omega)
  , scale_(scale) {
    if (levels < 0 || levels > 14 || width < 2 || width > (32768 >> levels)) {
        throw std::invalid_argument("AMR requires a positive base and finest width at most 32768");
    }
    if (scale_.enabled()) {
        if (D != 3 || !hasTracer) {
            throw std::invalid_argument("grid.scale requires 3D Euler AMR");
        }
        AmrFrame::supercomovingFactors(scale_.at(0).a);
    }
    if (omega_.rotating()) {
        if constexpr (D != 3 || !hasTracer) {
            throw std::invalid_argument("Grid rotation requires 3D AMR");
        }
        solverOmega(scale_.initial);
    }
    reset(makeLayout<D>(width_, {}, mode_, blockSize_));
}

template <typename I, int D, template <typename, int> class Model>
Options::Grid::Omega HydroImpl<I, D, Model>::solverOmega(double a) const {
    // dtheta/ds = a² dtheta/dt. Leave room for the finest DG CFL rate,
    // including possible growth over a scale-limited synchronization step.
    double const factor = omega_.clock == RotationClock::physical ? a * a : 1;
    double const limit = std::numeric_limits<double>::max() /
        (3 * (2 * order - 1) * (width_ << levels_)) / (varyingRotation() ? 1.25 : 1);
    auto const component = [&](double w) {
        if (!(std::isfinite(w) && std::abs(static_cast<long double>(w) * factor) < limit)) {
            throw std::invalid_argument("grid.omega must give a finite AMR CFL rate");
        }
        return w * factor;
    };
    return {component(omega_.x), component(omega_.y), component(omega_.z),
        RotationClock::supercomoving};
}

template <typename I, int D, template <typename, int> class Model>
auto HydroImpl<I, D, Model>::planFor(Layout const& layout) const -> Exchange {
    if (partition_) {
        throw std::logic_error("Replace distributed AMR layouts on the synchronized console mesh");
    }
    auto index = validateLayout(layout, width_, levels_);
    for (auto const& [level, box] : layout) {
        if (box.pad(1).volume() > std::numeric_limits<int>::max()) {
            throw std::invalid_argument("Padded AMR patch exceeds cell index range");
        }
        if (mode_ == LayoutMode::octree) {
            for (int d = 0; d < D; ++d) {
                if (box.span(d) != blockSize_ || box.lowerBound(d) % blockSize_) {
                    throw std::invalid_argument("Octree leaves must be aligned, fixed-size blocks");
                }
            }
        }
    }
    return Exchange(layout, width_, std::move(index));
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::reset(Layout const& layout) {
    auto plan = planFor(layout);
    speciesCount_ = 0;
    install(layout, std::move(plan));
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::restore(Layout const& layout, std::span<Fields> fields, bool advancing,
    std::span<species::Block> remapped) {
    auto plan = planFor(layout);
    if (layout.size() != fields.size()) {
        throw std::invalid_argument("Inconsistent number of checkpoint patches");
    }
    for (size_t p = 0; p < layout.size(); ++p) {
        auto const& box = layout[p].box;
        for (auto const& field : fields[p]) {
            for (auto const& mode : field) {
                if (mode.size() != size_t(box.volume())) {
                    throw std::invalid_argument("Inconsistent checkpoint patch shape");
                }
            }
        }
        if constexpr (!isHelmholtz) {
            if (advancing)
                Grid::checkRestartNodes(fields[p], box);
        }
    }
    int const count = remapped.empty() ? 0 : remapped.front().count;
    if (!remapped.empty() && (remapped.size() != layout.size() || count <= 0 || partition_)) {
        throw std::invalid_argument("Incompatible checkpoint species patches");
    }
    for (size_t p = 0; p < remapped.size(); ++p) {
        auto const& b = remapped[p];
        if (b.count != count || b.cells != size_t(layout[p].box.volume()) ||
            b.density.size() != b.cells * count ||
            b.higher.size() != b.density.size() * (Grid::kModeVolume - 1)) {
            throw std::invalid_argument("Invalid checkpoint species shape");
        }
    }
    if constexpr (isHelmholtz) {
        if (getOptions().hydro.localPlasma() && count != getOptions().hydro.species)
            throw std::invalid_argument("Missing local EOS checkpoint composition");
        species::Field empty;
        for (size_t p = 0; p < layout.size(); ++p) {
            auto& mixture = count ? static_cast<species::Field&>(remapped[p]) : empty;
            if (advancing) {
                Grid::checkPlasma(fields[p], layout[p].box, mixture, [](size_t, auto const&) {
                    throw std::runtime_error("Inadmissible hydro node in checkpoint");
                });
            } else {
                Grid::template checkPlasma<false>(fields[p], layout[p].box, mixture);
            }
        }
    }
    install(layout, std::move(plan), fields, remapped);
    speciesCount_ = count;
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::install(Layout const& layout, Exchange&& plan,
    std::span<Fields> fields, std::span<species::Block> remapped) {
    cudaBatch_.batch.reset();
    rollback_.clear();
    corrections_.clear();
    interfaceMass_.clear();
    lastCellUpdates_ = 0;
    lastFineSteps_ = 0;
    grids_.clear();
    grids_.reserve(layout.size());
    auto const rate = omega_.rotating() && !varyingRotation() ? solverOmega(scale_.initial) : omega_;
    for (size_t p = 0; p < layout.size(); ++p) {
        auto const& [level, box] = layout[p];
        if (!owns(p)) {
            Point extent;
            extent.fill(1);
            extent.back() = std::max(1, partition_->ghostCount(p));
            grids_.emplace_back(Region<D>(extent), 1.0 / (width_ << level));
            if constexpr (D == 3 && hasTracer) {
                for (int d = 0; d < D; ++d) {
                    grids_.back().motion_.origin[d] = box.lowerBound(d);
                }
            }
        } else {
            grids_.emplace_back(box, 1.0 / (width_ << level), fields.empty() ? nullptr : &fields[p]);
        }
        if (!remapped.empty()) {
            grids_.back().species_ = std::move(remapped[p]);
        }
        if constexpr (D == 3 && hasTracer) {
            grids_.back().motion_.omega = rate;
        }
    }
    exchange_ = std::move(plan);
    layout_ = layout;
    speeds_.resize(size());
    faces_.clear();
}

template <typename I, int D, template <typename, int> class Model>
size_t HydroImpl<I, D, Model>::cells() const {
    size_t n = 0;
    for (auto const& patch : layout_) {
        n += patch.box.volume();
    }
    return n;
}

template <typename I, int D, template <typename, int> class Model>
std::array<double, D + 2> HydroImpl<I, D, Model>::totals() const {
    std::array<double, D + 2> result{};
    for (size_t p = 0; p < size(); ++p) {
        if (!owns(p)) {
            continue;
        }
        double const h = grids_[p].cellWidth_;
        double const volume = D == 2 ? h * h : h * h * h;
        for (size_t f = 0; f < result.size(); ++f) {
            result[f] += volume * state(p)[f][0].sum();
        }
    }
    return result;
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::initialize(Initial const& initial) {
    speciesCount_ = 0;
    auto const initializePatch = [&](size_t p) {
        auto const& box = region(p).box;
        Point origin;
        for (int d = 0; d < D; ++d) {
            origin[d] = box.lowerBound(d);
        }
        grids_[p].initialize(initial, origin);
        if constexpr (D == 3 && hasTracer) {
            if (scale_.initial != 1) {
                auto const factors = AmrFrame::supercomovingFactors(scale_.initial);
                auto& fields = state(p);
                for (size_t f = 0; f < factors.size(); ++f) {
                    for (auto& mode : fields[f]) {
                        mode *= factors[f];
                    }
                }
            }
        }
    };
    checkedPhase([&] { onOwners(initializePatch); });
    if constexpr (isHelmholtz) {
        if (getOptions().hydro.localPlasma())
            speciesCount_ = getOptions().hydro.species;
    }
    exchangeTraces(-1, Trace::state);
    if constexpr (hasTracer) {
        moments_.assign(size(), {});
        checkedPhase([&] { limit(0, {0, -1}, true, moments_, true); });
        restoreMoments(0, moments_);
    } else {
        limit(0, {0, -1});
        onOwners([&](size_t p) {
            auto& grid = grids_[p];
            grid.enforceRealizability();
            if constexpr (isHelmholtz) {
                if (speciesCount_)
                    grid.species_.template limit<D, order, Degree::total>(
                        speciesCount_, state(p).getDensity());
            }
        });
    }
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::initializeSpecies(int count, Mixture const& mixture) {
    setSpecies(count, &mixture);
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::setSpecies(int count, Mixture const* initial) {
    if constexpr (isHelmholtz) {
        if (getOptions().hydro.localPlasma() && count != getOptions().hydro.species)
            throw std::invalid_argument("Species count differs from the local EOS composition");
    }
    std::vector<species::Block> next(size());
    for (size_t p = 0; p < size(); ++p) {
        auto& block = next[p];
        if (!owns(p)) {
            // Compact donors need only the data used by the shared face.
            // ADER needs no spatial modes of the previous step.
            size_t const cells = partition_->ghostCount(p);
            if (cells && count > 1) {
                block.resize(count, cells, kAder ? 1 : Grid::kModeVolume);
                block.remote = true;
                block.storage.resize(2 * cells);
                block.trial.resize(count, cells, kAder ? 1 : Grid::kModeVolume);
                block.increments.resize(kAder ? 1 : 2);
                for (auto& field : block.increments)
                    field.resize(count, cells, kAder ? kModeSize<D + 1, order> : Grid::kModeVolume);
            }
            continue;
        }
        auto const& [level, box] = region(p);
        int const width = width_ << level;
        auto const stride = box.strides();
        block.resize(count, box.volume(), Grid::kModeVolume);
        if (!initial)
            continue;
        auto const& mixture = *initial;
        block.initialize<D, order, Degree::total>(
            state(p).getDensity(),
            [&](size_t i, auto const& xi, auto fractions) {
                if (mixture) {
                    std::array<double, D> x;
                    for (int d = 0; d < D; ++d) {
                        x[d] =
                            (box.lowerBound(d) + i / stride[d] % box.span(d) + 0.5 * (1 + xi[d])) /
                            width;
                    }
                    mixture(x, fractions);
                } else {
                    species::bands(box.lowerBound(0) + int(i / stride[0]), width, fractions);
                }
            },
            !mixture);
    }
    for (size_t p = 0; p < size(); ++p) {
        grids_[p].species_ = std::move(next[p]);
    }
    speciesCount_ = count;
}

// A new patch can straddle several old patches, or a feature can disappear
// from several levels at once. Only regridding needs the recursive projection.
template <typename I, int D, template <typename, int> class Model>
typename HydroImpl<I, D, Model>::Modes HydroImpl<I, D, Model>::sample(
    int level, Point x, Moments* removed) const {
    auto const [p, i] = exchange_.locate(layout_, level, x);
    auto const source = region(p).level;
    Modes result{};
    if (source > level) {
        for (int c = 0; c < (1 << D); ++c) {
            auto const fine = sample(level + 1, childPoint(x, c), nullptr);
            for (int f = 0; f < Grid::kFieldCount; ++f) {
                auto const term = restrictChild<D, order>(fine[f], c);
                for (int m = 0; m < Grid::kModeVolume; ++m) {
                    result[f][m] += term[m];
                }
            }
        }
        // Bound only the final parent projection. Defer any moment
        // redistribution until the entire new layout is available.
        if (removed) {
            typename Grid::template State<double> mean;
            for (int f = 0; f < Grid::kFieldCount; ++f) {
                mean[f] = result[f][0];
            }
            double const theta = [&] {
                if constexpr (isHelmholtz) {
                    auto const plasma = stellar_eos::projectPlasma<double, 1>(
                        [&](int s) { return std::array{sampleSpecies(level, x, s)[0]}; });
                    return Grid::positiveScale(mean, result, plasma[0]);
                } else {
                    return Grid::positiveScale(mean, result);
                }
            }();
            if constexpr (hasTracer) {
                if (theta < 1) {
                    removed->accumulateLoss([&](int f, int m) { return (1 - theta) * result[f][m]; });
                }
            }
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
            Point descendant = x;
            for (int& coord : descendant) {
                coord >>= level - l;
            }
            int const c = childIndex(descendant);
            for (auto& field : result) {
                field = prolong<D, order>(field, c);
            }
        }
    }
    return result;
}

// Project each partial density with the same Legendre operators as the
// fluid. This includes jumps between layouts separated by several levels.
template <typename I, int D, template <typename, int> class Model>
auto HydroImpl<I, D, Model>::sampleSpecies(int level, Point x, int s) const -> Partial {
    auto const [p, i] = exchange_.locate(layout_, level, x);
    int const source = region(p).level;
    Partial result{};
    if (source > level) {
        for (int c = 0; c < (1 << D); ++c) {
            auto const term =
                restrictChild<D, order>(sampleSpecies(level + 1, childPoint(x, c), s), c);
            for (int m = 0; m < Grid::kModeVolume; ++m)
                result[m] += term[m];
        }
    } else {
        result = grids_[p].species_.template load<double, Grid::kModeVolume>(s, i);
        for (int l = source + 1; l <= level; ++l) {
            Point desc = x;
            for (int& coord : desc)
                coord >>= level - l;
            result = prolong<D, order>(result, childIndex(desc));
        }
    }
    return result;
}

template <typename I, int D, template <typename, int> class Model>
bool HydroImpl<I, D, Model>::correctRemap(Layout const &layout, std::span<Fields> fields,
    std::span<Moments> removed) const requires(hasTracer)
{
    // Restriction is exact for linear tests. Only clipped parents can
    // lose a moment. Keep the old mesh intact until the repair is feasible.
    if (std::ranges::none_of(removed, &Moments::changed)) {
        return true;
    }
    using Weights = std::array<std::array<std::valarray<double>, 1>, 2>;
    std::vector<Weights> weights(layout.size());
    forPatches(layout.size(), [&](size_t p) {
        auto const &box = layout[p].box;
        for (auto &w : weights[p]) {
            w[0].resize(box.volume());
        }
        auto const &u = fields[p];
        forEachSimd<double>(box, [&]<typename V>(auto const &x) {
            size_t const i = box.flatten(x);
            typename Grid::template State<V> mean;
            for (int d = 0; d < D + 2; ++d) {
                mean[d] = cell_simd::load<V>(u[d][0], i);
            }
            auto const minimum = [&](int f) {
                return Grid::bernsteinMinimum(cell_simd::load<V>(u[f], i));
            };
            removed[p].capacity(weights[p], i, mean, minimum(D), minimum(D + 1),
                Grid::densityFraction());
        });
    });
    Moments total;
    for (size_t p = 0; p < layout.size(); ++p) {
        double const h = 1. / (width_ << layout[p].level);
        total.add(removed[p], h * Moments::volume(h));
    }
    typename Moments::Projection projection;
    if (!total.changed()) {
        return true;
    }
    if (!total.project(projection)) {
        return false;
    }
    forPatches(layout.size(), [&](size_t p) {
        auto const &box = layout[p].box;
        forEachSimd<double>(box, [&]<typename V>(auto const &x) {
            projection.template apply<V>(fields[p], weights[p], box.flatten(x));
        });
    });
    return true;
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::regrid(Layout const& layout) {
    if (!tryRegrid(layout)) {
        throw std::domain_error("Coarsening cannot preserve Euler moments within positivity bounds");
    }
}

template <typename I, int D, template <typename, int> class Model>
bool HydroImpl<I, D, Model>::tryRegrid(Layout const &layout) {
    auto plan = planFor(layout);
    // Stage only the new solution. Release old RK storage before allocating
    // the new stages. A pure repartition copies all modes exactly.
    std::vector<Fields> remapped(layout.size());
    std::vector<species::Block> partial(speciesCount_ ? layout.size() : 0);
    if constexpr (hasTracer) {
        moments_.assign(layout.size(), {});
    }
    forPatches(layout.size(), [&](size_t p) {
        auto const &[level, box] = layout[p];
        auto &out = remapped[p];
        out = Grid::createSubgrid(box.volume());
        if (speciesCount_)
            partial[p].resize(speciesCount_, box.volume(), Grid::kModeVolume);
        Moments removed;
        forEach(box, [&](Point x) {
            size_t const i = box.flatten(x);
            auto const values = sample(level, x, &removed);
            for (int s = 0; s < speciesCount_; ++s)
                partial[p].store(s, i, speciesCount_ == 1 ? values[D] : sampleSpecies(level, x, s));
            for (int f = 0; f < Grid::kFieldCount; ++f) {
                cell_simd::store(out[f], i, values[f]);
            }
        });
        if constexpr (hasTracer) {
            moments_[p] = removed;
        }
    });
    if constexpr (hasTracer) {
        if (!correctRemap(layout, remapped, moments_)) {
            return false;
        }
    }
    if (speciesCount_) {
        for (size_t p = 0; p < layout.size(); ++p)
            partial[p].limit<D, order, Degree::total>(speciesCount_, remapped[p].getDensity());
    }
    if constexpr (isHelmholtz) {
        if (getOptions().hydro.localPlasma()) {
            for (size_t p = 0; p < layout.size(); ++p)
                Grid::checkPlasma(remapped[p], layout[p].box, partial[p]);
        }
    }
    install(layout, std::move(plan), remapped, partial);
    return true;
}

template <typename I, int D, template <typename, int> class Model>
bool HydroImpl<I, D, Model>::adapt(double threshold) {
    if (partition_) {
        throw std::logic_error("Adapt distributed AMR on the synchronized console mesh");
    }
    if (levels_ == 0) {
        return false;
    }
    if (!(threshold > 0 && std::isfinite(threshold))) {
        throw std::invalid_argument("AMR threshold must be finite and positive");
    }
    std::vector<std::vector<Point>> tags(levels_);
    auto const tag = [&](Cell cell, bool refine) {
        auto const& [level, box] = region(cell.patch);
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
    visitNeighbors(compare);
    auto const next = makeLayout<D>(width_, std::move(tags), mode_, blockSize_);
    if (std::equal(layout_.begin(), layout_.end(), next.begin(), next.end(),
            [](auto const& a, auto const& b) { return a.level == b.level && a.box == b.box; })) {
        return false;
    }
    // Keep the current leaves if coarsening has no admissible projection.
    return tryRegrid(next);
}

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
    auto const global = box.pad(1);
    auto result = Grid::createSubgrid(global.volume());
    // The final coordinate is contiguous. Recompute the padded offset for
    // each row so the two halo rows between successive 3D slabs are skipped.
    forEach(box.slice(D - 1, box.lowerBound(D - 1)), [&](Point const& x) {
        auto const src = box.flatten(x);
        auto const dst = global.flatten(x);
        for (int f = 0; f < Grid::kFieldCount; ++f) {
            for (int m = 0; m < Grid::kModeVolume; ++m) {
                std::copy_n(&state(p)[f][m][src], box.span(D - 1), &result[f][m][dst]);
            }
        }
    });
    for (auto const& face : exchange_.halos[p].faces) {
        for (auto const& g : face) {
            int const dst = global.flatten(g.point);
            auto const [q, j] = g.donors[0];
            for (int f = 0; f < Grid::kFieldCount; ++f) {
                auto& row = result[f];
                if (g.count > 1) {
                    for (int c = 0; c < (1 << D); ++c) {
                        auto const values =
                            restrictChild<D, order>(predict(g.donors[c], f, stage.fine()), c);
                        for (int m = 0; m < Grid::kModeVolume; ++m) {
                            row[m][dst] += values[m];
                        }
                    }
                } else if (g.child >= 0) {
                    auto const values = prolong<D, order>(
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
    simd_detail::energyMaximum(box, energy, maximum);
    grid.updateTau(maximum);
}

namespace {
    // Extrapolating in time can make a trace negative. Match splitFlux's
    // blend toward the last accepted means, including on remote donors.
    template <size_t Q>
    auto facePlasma(species::Block const& b, size_t i, auto const& sample) {
        bool overshoot = false;
        auto result = stellar_eos::projectPlasma<double, Q>([&](int s) {
            auto const x = sample(s);
            for (auto value : x)
                overshoot |= value < 0;
            return x;
        });
        if (!overshoot)
            return result;
        auto const mean = [&](int s) { return b.initial().density[s * b.cells + i]; };
        std::array<species::Blend, Q> blend{};
        for (int s = 0; s < b.count; ++s) {
            auto const x = sample(s);
            for (size_t q = 0; q < Q; ++q)
                blend[q].include(x[q], mean(s));
        }
        return stellar_eos::projectPlasma<double, Q>([&](int s) {
            auto x = sample(s);
            for (size_t q = 0; q < Q; ++q)
                x[q] = blend[q].fraction(x[q], mean(s));
            return x;
        });
    }

    template <int modes>
    auto predictedSpecies(species::Block const& b, size_t index, int s, auto weights) {
        bool const predict = weights.k0 || weights.k1;
        auto q = (predict ? b.initial() : b.trial)
                     .template load<double, modes>(s, index);
        for (int j = 0; j < 2; ++j) {
            double const w = j ? weights.k1 : weights.k0;
            if (w) {
                auto const delta =
                    b.increments[j].template load<double, modes>(s, index);
                for (int m = 0; m < modes; ++m)
                    q[m] += w * delta[m];
            }
        }
        return q;
    }
}    // namespace

// One Riemann solve per fine quadrature point. Both lifts use that same
// flux, with the subface Jacobian on the coarse side and each cell's own h.
template <typename I, int D, template <typename, int> class Model>
typename HydroImpl<I, D, Model>::FaceFlux HydroImpl<I, D, Model>::solve(Interface const& face,
    Prediction coarse, Prediction fine, bool provisional, std::array<double, 2>* scale) const
    requires(!kAder)
{
    int const axis = face.axis;
    using Side = stellar_eos::PlasmaSamples<double, Grid::kNodeSurface>;
    std::conditional_t<isHelmholtz, std::array<Side, 2>, std::nullptr_t> plasma;
    auto const trace = [&](Cell cell, int sign, bool onCoarseSide) {
        std::array<std::array<double, Grid::kNodeSurface>, Grid::kFieldCount> values;
        auto const weights = onCoarseSide ? coarse : fine;
        auto const& block = grids_[cell.patch].species_;
        auto const partial = [&](int s) {
            return predictedSpecies<Grid::kModeVolume>(block, cell.index, s, weights);
        };
        double theta = 1;
        Modes modes;
        for (int f = 0; f < Grid::kFieldCount; ++f) {
            modes[f] = predict(cell, f, weights);
        }
        if (weights.k0 != 0 || weights.k1 != 0 || (isHelmholtz && onCoarseSide)) {
            typename Grid::template State<double> mean;
            for (int f = 0; f < Grid::kFieldCount; ++f) {
                mean[f] = modes[f][0];
            }
            if constexpr (isHelmholtz) {
                auto const average = facePlasma<1>(block, cell.index,
                    [&](int s) { return std::array{partial(s)[0]}; });
                theta = Grid::positiveScale(mean, modes, average[0]);
            } else {
                if (!mean.sanityCheck())
                    throw typename Grid::InvalidMean();
                theta = Grid::positiveScale(mean, modes);
            }
            if (scale)
                (*scale)[sign < 0] = theta;
            for (auto& field : modes) {
                for (int m = 1; m < Grid::kModeVolume; ++m) {
                    field[m] *= theta;
                }
            }
        }
        auto const sampleEdge = [&](auto const& coefficients) {
            auto edge = dgTrace<double, D, order>(dg::toFace(axis, sign), coefficients);
            if (onCoarseSide)
                edge = prolong<D - 1, order>(edge, face.half);
            return dgSynthesize<double, D - 1, order, kSolverQuadrature>(edge);
        };
        for (int f = 0; f < Grid::kFieldCount; ++f)
            values[f] = sampleEdge(modes[f]);
        if constexpr (isHelmholtz) {
            plasma[sign < 0] = facePlasma<Grid::kNodeSurface>(block, cell.index, [&](int s) {
                auto q = partial(s);
                for (int m = 1; m < Grid::kModeVolume; ++m)
                    q[m] *= theta;
                return sampleEdge(q);
            });
        }
        return values;
    };
    int const delta = region(face.right.patch).level - region(face.left.patch).level;
    auto left = trace(face.left, 1, delta > 0);
    auto const right = trace(face.right, -1, delta < 0);
    // The fine cell fixes the tangential coordinates on a mixed subface.
    Cell const owner = delta > 0 ? face.right : face.left;
    RotationSample<order> sample;
    if constexpr (D == 3 && hasTracer) {
        if (provisional) {
            // The coarse predictor wants its own endpoint rate at the fine coordinates.
            Cell const parent = delta > 0 ? face.left : face.right;
            sample.rate = &grids_[parent.patch].motion_.omega;
        }
    }
    auto const index = faceIndex(owner, sample);
    if constexpr (isHelmholtz)
        grids_[owner.patch].template projectEulerFlux<D - 1>(
            left, right, axis, index, sample, plasma.data());
    else
        grids_[owner.patch].template projectEulerFlux<D - 1>(left, right, axis, index, sample);
    FaceFlux flux;
    for (int f = 0; f < Grid::kFieldCount; ++f) {
        std::copy_n(left[f].begin(), Grid::kModeSurface, flux[f].begin());
    }
    return flux;
}

// A space-time face has time first, then all tangential axes in spatial order.
// Only the coarse side is restricted to the fine space-time rectangle.
template <typename I, int D, template <typename, int> class Model>
typename HydroImpl<I, D, Model>::FaceFlux HydroImpl<I, D, Model>::aderFlux(
    Interface const& face, int timeHalf, RotationSample<order> sample, MassModes* mass) const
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
            auto const edge = dgTrace<double, D + 1, order>(side, q);
            auto const part = timeHalf < 0 ? prolongSpatial<order, D>(edge, face.half) :
                                             prolong<D, order>(edge, (face.half << 1) | timeHalf);
            nodes[f] = dgSynthesize<double, D, order, kSolverQuadrature>(part);
        }
        return nodes;
    };
    int const delta = region(face.right.patch).level - region(face.left.patch).level;
    auto left = trace(face.left, 1, delta > 0);
    auto const right = trace(face.right, -1, delta < 0);
    Cell const owner = delta > 0 ? face.right : face.left;
    auto const index = faceIndex(owner, sample);
    grids_[owner.patch].template projectEulerFlux<D>(left, right, face.axis, index, sample);
    FaceFlux result;
    if (mass)
        std::copy_n(left[D].begin(), mass->size(), mass->begin());
    using Basis = ader::Basis<D - 1, order, Degree::total>;
    for (int f = 0; f < Grid::kFieldCount; ++f) {
        for (int m = 0; m < Grid::kModeSurface; ++m) {
            result[f][m] = left[f][Basis::average[m]];
        }
    }
    return result;
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::lift(
    Interface const& face, int sign, FaceFlux const& flux, double dt, int stage) {
    Cell const cell = sign > 0 ? face.left : face.right;
    if (!owns(cell.patch)) {
        return;
    }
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
        auto const modal = coarse ? restrictChild<D - 1, order>(flux[f], face.half) : flux[f];
        auto const increment = dgLift<double, D, order>(dg::toFace(face.axis, sign), modal);
        for (int m = 0; m < Grid::kModeVolume; ++m) {
            residual[f][m][cell.index] += scale * increment[m];
        }
    }
}

// A subcycled mortar has two roles in SSPRK. The provisional flux helps
// predict the coarse trace. Only the two fine time integrals survive reflux.
// ADER maps the full space-time trace to each fine half before upwinding.
template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::transportSpecies(Interface const& face, MassModes const& mass,
    double dt, Stage stage, int half, SpeciesFlux* correction, bool provisional,
    std::array<double, 2> scale) {
    constexpr int F = D - 1 + kAder;
    int const left = region(face.left.patch).level;
    int const right = region(face.right.patch).level;
    int const coarse = std::min(left, right);
    int const sign = left < right ? 1 : -1;
    bool const first = coarse >= stage.firstLevel;
    int const k = stage.index;
    auto const trace = [&](int s, bool fromLeft) {
        Cell const cell = fromLeft ? face.left : face.right;
        auto const& b = grids_[cell.patch].species_;
        bool const parent = left != right && region(cell.patch).level == coarse;
        auto const side = dg::toFace(face.axis + kAder, fromLeft ? 1 : -1);
        if constexpr (kAder) {
            auto const q =
                b.increments[0].template load<double, kModeSize<D + 1, order>>(s, cell.index);
            auto const edge = dgTrace<double, D + 1, order>(side, q);
            if (!parent)
                return edge;
            return half < 0 ? prolongSpatial<order, D>(edge, face.half) :
                              prolong<D, order>(edge, (face.half << 1) | half);
        } else {
            auto const weights = !correction ? Prediction{} :
                provisional                  ? (parent ? Prediction{} : stage.fine()) :
                                               (parent ? stage.coarse(coarse) : Prediction{});
            auto q = predictedSpecies<Grid::kModeVolume>(b, cell.index, s, weights);
            // Both predictors must see the same positivity scaling as
            // the gas before tracing to the finer space-time face.
            for (int m = 1; m < Grid::kModeVolume; ++m)
                q[m] *= scale[!fromLeft];
            auto const edge = dgTrace<double, D, order>(side, q);
            return parent ? prolong<D - 1, order>(edge, face.half) : edge;
        }
    };
    size_t const offset = (&face - exchange_.interfaces.data()) * speciesCount_;
    double const h =
        std::min(grids_[face.left.patch].cellWidth_, grids_[face.right.patch].cellWidth_);
    auto const apply = [&](int s, auto const& modal) {
        SpeciesFlux value;
        for (int m = 0; m < Grid::kModeSurface; ++m) {
            if constexpr (kAder)
                value[m] = modal[ader::Basis<D - 1, order, Degree::total>::average[m]];
            else
                value[m] = modal[m];
        }
        auto const liftPartial = [&](int side, SpeciesFlux const& flux, double interval) {
            Cell const cell = side > 0 ? face.left : face.right;
            if (!owns(cell.patch))
                return;
            auto& grid = grids_[cell.patch];
            bool const parent = left != right && region(cell.patch).level == coarse;
            auto const edge = parent ? restrictChild<D - 1, order>(flux, face.half) : flux;
            auto& out = kAder ? grid.species_.trial : grid.species_.increments[k];
            out.add(s, cell.index, dgLift<double, D, order>(dg::toFace(face.axis, side), edge),
                -side * 2 * interval / grid.cellWidth_);
        };
        if (!provisional)
            speciesMass_[offset + s] += (kAder ? 1 : RK::b(k)) * dt / h * value[0];
        if (!correction) {
            liftPartial(1, value, dt);
            liftPartial(-1, value, dt);
            return;
        }
        auto& c = correction[s];
        if (!provisional)
            liftPartial(-sign, value, dt);
        if ((first && !k) || provisional) {
            liftPartial(sign, value, 2 * dt);
            if (!k)
                c.fill(0);
            for (int m = 0; m < Grid::kModeSurface; ++m)
                c[m] -= RK::b(k) * value[m];
        }
        if (!provisional) {
            for (int m = 0; m < Grid::kModeSurface; ++m)
                c[m] += 0.5 * RK::b(k) * value[m];
            if (!first && k == 2)
                liftPartial(sign, c, 2 * dt / RK::b(k));
        }
    };
    auto const mean = [&](int s, bool fromLeft) {
        auto const cell = fromLeft ? face.left : face.right;
        auto const& b = grids_[cell.patch].species_;
        return b.initial().density[s * b.cells + cell.index];
    };
    species::splitFlux<F, order, Degree::total>(speciesCount_, mass, trace, mean, apply);
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::subcycleFlux(
    Interface const& face, FaceFlux& correction, double fineDt, Stage stage)
    requires(!kAder)
{
    int const left = region(face.left.patch).level;
    int const right = region(face.right.patch).level;
    int const coarse = std::min(left, right);
    int const sign = left == coarse ? 1 : -1;
    int const s = stage.index;
    bool const first = coarse >= stage.firstLevel;
    std::array<double, 2> scale{1., 1.};
    auto const flux =
        solve(face, stage.coarse(coarse), {}, false, speciesCount_ > 1 ? &scale : nullptr);
    // The provisional coarse solve is canceled by reflux. Only the two
    // accepted fine-step fluxes contribute to the net mass transfer.
    if (!interfaceMass_.empty())
        recordMass(face, RK::b(s) * fineDt * flux[D][0]);
    auto* partial = speciesCount_ > 1 ?
        speciesCorrections_.data() + (&correction - corrections_.data()) * speciesCount_ :
        nullptr;
    if (partial)
        transportSpecies(face, flux[D], fineDt, stage, -1, partial, false, scale);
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
        scale = {1., 1.};
        auto const provisional = solve(face, {}, stage.fine(), true, partial ? &scale : nullptr);
        if (partial)
            transportSpecies(face, provisional[D], fineDt, stage, -1, partial, true, scale);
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

namespace {

// The rotation integrated over a face must agree for a coarse step and
// its two fine steps. Keep the exact endpoint rates and make the interior
// quadrature reproduce the physical angle Omega_t * delta_t. This avoids
// introducing a density jump in stationary gas at a subcycled interface.
template <class Schedule>
void sampleRotation(std::span<Schedule> levels, cosmology::ScaleFactor const& scale,
    cosmology::State start, double offset, double ds) {
    constexpr auto clock = cosmology::Clock::supercomoving;
    auto const begin = offset == 0 ? start : scale.advance(start, offset, clock).end;
    auto const factor = [a = start.a](cosmology::State state) {
        double const ratio = state.a / a;
        return ratio * ratio;
    };
    for (auto& level : levels) {
        auto const interval = scale.advance(begin, ds, clock);
        double const mean = (interval.physical / ds) / (start.a * start.a);
        auto& w = level.factor;
        w[0] = factor(begin);
        if constexpr (std::is_same_v<Schedule, RkRotation>) {
            // SSPRK3 visits the left endpoint, right endpoint, then midpoint.
            using RK = Hydro::RK;
            static_assert(RK::stageCount() == 3 && RK::c(1) == 1 && RK::c(2) == 0.5);
            w[1] = factor(interval.end);
            w[2] = (mean - RK::b(0) * w[0] - RK::b(1) * w[1]) / RK::b(2);
        } else {
            // Four-point Lobatto weights on [0,1] are (1,5,5,1)/12.
            static_assert(std::is_same_v<Schedule, RotationProfile<3>>);
            w[3] = factor(interval.end);
            for (int t = 1; t <= 2; ++t) {
                double const z = getQuadraturePoint<double, 1, 3, kSolverQuadrature>(t)[0];
                w[t] = factor(scale.advance(begin, 0.5 * (1 + z) * ds, clock).end);
            }
            double const correction = (12 * mean - w[0] - w[3] - 5 * (w[1] + w[2])) / 10;
            w[1] += correction;
            w[2] += correction;
            level.project();
        }
        ds *= 0.5;
    }
}

// The schedule is local to each worker. Both orders use the same HPX
// generations and payloads, even on a locality with no active patches.
bool overlapHydro(bool ader) {
    auto const setting = std::getenv("ASTROTIGER_AMR_HYDRO_OVERLAP");
    if (setting && std::string_view(setting) == "0") return false;
    if (setting && std::string_view(setting) == "1") return true;
    // Only single-worker RK consistently reduced evolution time in the
    // 3D comparisons. Keep either ordering selectable for both schemes.
    return !ader && patchWorkers() == 1;
}

#ifdef ASTROTIGER_CUDA
// A GPU limiter can decline a numerically marginal stencil that the
// production host transform can resolve without reducing the time step.
struct ReplayLocalHydro {};
#endif

}    // namespace

// The face schedule passes references into exchange_.interfaces and only
// one task touches a given face at a time. Store one integral per mortar.
template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::recordMass(Interface const& face, double mass) {
    interfaceMass_[&face - exchange_.interfaces.data()] += mass;
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::clearMassFluxes() {
    std::vector<double>().swap(interfaceMass_);
    for (auto &grid : grids_)
        if (!grid.species_.remote)
            std::vector<double>().swap(grid.species_.storage);
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::advectSpecies(bool retainMass) {
    auto const blocks = [&](auto const& apply) {
        for (size_t p = 0; p < size(); ++p)
            if (owns(p))
                apply(grids_[p].species_, state(p).getDensity()[0]);
    };
    auto const faces = [&](auto const& visit) {
        for (size_t p = 0; p < size(); ++p) {
            if (!owns(p))
                continue;
            auto& grid = grids_[p];
            grid.species_.template faces<true>(
                grid.interior, false, PeriodicDomain::physical, visit);
        }
        for (size_t k = 0; k < interfaceMass_.size(); ++k) {
            auto const& [left, right, axis, half] = exchange_.interfaces[k];
            auto& l = grids_[left.patch];
            auto& r = grids_[right.patch];
            double const transfer = interfaceMass_[k] / std::min(l.cellWidth_, r.cellWidth_);
            double const coarse = transfer / (1 << D);
            visit(l.species_, left.index, l.cellWidth_ > r.cellWidth_ ? coarse : transfer,
                r.species_, right.index, r.cellWidth_ > l.cellWidth_ ? coarse : transfer,
                species::Transfer{speciesMass_.data() + k * speciesCount_, 1,
                    l.cellWidth_ > r.cellWidth_ ? 1. / (1 << D) : 1.,
                    r.cellWidth_ > l.cellWidth_ ? 1. / (1 << D) : 1.});
        }
    };
    // Both owners form the same signed interface correction. Exchange
    // all components together, once per donor sweep or budget calculation.
    auto const coordinate = [&](species::Phase phase, double value,
                                std::function<void(double)> const &prepare = {}) {
        if (!partition_) {
            if (prepare && value > 0) prepare(value);
            return value;
        }
        using enum species::Phase;
        if (phase == trouble || phase == balance)
            return distributed::maximum({value, 0., 0., 0.})[0];
        if (phase == donor) {
            value = -distributed::maximum({-value, 0., 0., 0.})[0];
            if (!(value > 0))
                return value;
            if (prepare) prepare(value);
        }
        partition_->halos(0, layout_, speciesCount_, 0, [&](Cell c, bool, auto const& transfer) {
            auto& b = grids_[c.patch].species_;
            for (size_t i = c.index; i < b.density.size(); i += b.cells) {
                if (phase == budget || (prepare && !b.remote)) {
                    transfer(b.increments[0].density[i]);
                } else if (b.remote) {
                    // The predictor is dead. Reuse its reference means.
                    transfer(b.density[i]);
                } else {
                    double x = value * (b.trial.density[i] / b.total()[c.index]);
                    transfer(x);
                }
            }
        });
        return value;
    };
    auto const validate = [&] {
        if constexpr (isHelmholtz) {
            if (getOptions().hydro.localPlasma()) {
                checkedPhase([&] { onOwners([&](size_t p) { grids_[p].checkSpeciesEndpoint(); }); });
            }
        }
    };
#ifdef ASTROTIGER_CUDA
    if (deviceComposition_) {
        astro_cuda::species_device::advect(speciesCount_, blocks, faces, retainMass, coordinate,
            validate, [&] {
                onOwners([&](size_t p) {
                    astro_cuda::species_device::limit<D, order, Degree::total>(
                        grids_[p].species_.trial, speciesCount_, state(p).getDensity());
                });
            });
        if (!retainMass)
            interfaceMass_.clear();
        return;
    }
#endif
    species::advect(speciesCount_, blocks, faces, retainMass, coordinate, validate);
    if (!retainMass)
        interfaceMass_.clear();
    onOwners([&](size_t p) {
        grids_[p].species_.template limit<D, order, Degree::total>(
            speciesCount_, state(p).getDensity());
    });
}

template <typename I, int D, template <typename, int> class Model>
void HydroImpl<I, D, Model>::attempt(
    double dt, int coarsest, int finest, cosmology::State startScale,
    [[maybe_unused]] bool distributedGpu, [[maybe_unused]] bool retainMass,
    [[maybe_unused]] bool replayCpu) {
    bool const local = finest > coarsest;
    bool const overlap = partition_ && !distributedGpu && overlapHydro(kAder);
    bool const varying = varyingRotation();
    // The spatial fluxes already balance the first moments across mortars.
    // A local space-time predictor or asynchronous RK stages, however, need
    // not integrate the conserved total momentum. Sum the volume discrepancy
    // over one drift (after any first half kick), discarding it on a retry.
    // A rotating basis has its own velocity and source terms.
    bool const drift = hasTracer && (local || kAder) && !omega_.rotating();
    if constexpr (hasTracer) {
        moments_.assign(size(), {});
        if (drift) {
            onOwners([&](size_t p) {
                auto const &grid = grids_[p];
                bool const saved = !kAder && region(p).level <= coarsest;
                moments_[p].drift(saved ? grid.nState_ : grid.np1State_,
                    dt * Moments::volume(grid.cellWidth_));
            });
        }
    }
    auto const batchRate = omega_.rotating() ? solverOmega(startScale.a) : omega_;
    // A synchronized step uses one schedule even when the mesh has many levels.
    auto const slot = [&](int level) { return local ? level : finest; };
    auto const stepSize = [&](int level) { return local ? dt / (1 << (level - coarsest)) : dt; };
    if (varying && !(stepSize(finest) > 0)) {
        throw std::runtime_error("AMR angular step underflow in supercomoving time");
    }
#ifdef ASTROTIGER_CUDA
    static_assert(order == 3);
    using Batch = astro_cuda::hydro::Batch<D, isSrhd>;
    std::optional<Batch> scratch;
    Batch *batch = nullptr;
    // Pressure recovery supports SRHD only in two dimensions.
    constexpr bool supportsBatch = !isHelmholtz && (!isSrhd || D == 2);
    auto const prepareBatch = [&] {
        if constexpr (supportsBatch) {
            constexpr bool hllc = !std::is_same_v<State, SRHDStateHLL<double, D>>;
            auto const *owners = partition_ ? &*partition_ : nullptr;
            if (!owners) {
                auto const count = cells();
                if (count > std::numeric_limits<int>::max() ||
                    !astro_cuda::enabled(count * std::max(1, speciesCount_)))
                    return;
            }
            if (local && !owners) {
                auto &saved = cudaBatch_.batch;
                if (!saved || !saved->compatible(coarsest)) {
                    saved.reset();
                    saved = std::make_shared<Batch>(layout_, exchange_.interfaces, coarsest,
                        width_, batchRate, hllc, stepSize, 0, nullptr, exchange_.halos, true, kAder,
                        nullptr, speciesCount_);
                } else {
                    // A rejected attempt may have left a fine-only prefix selected.
                    saved->select(coarsest, coarsest);
                    saved->setRate(batchRate);
                    saved->refresh(dt);
                }
                batch = saved.get();
            } else if (local) {
                cudaBatch_.batch.reset();
                auto &candidate = scratch.emplace(layout_, exchange_.interfaces, coarsest, width_,
                    batchRate, hllc, stepSize, 0, nullptr, exchange_.halos, true, kAder, owners);
                if (candidate) batch = &candidate;
            } else {
                batch = &astro_cuda::hydro::resident<D, isSrhd>(cudaBatch_, layout_,
                    exchange_.interfaces, width_, batchRate, hllc, dt, 0, nullptr,
                    exchange_.halos, kAder, owners, speciesCount_);
            }
            if (batch && *batch) {
                batch->beginMassFluxes(retainMass || speciesCount_ > 1);
                batch->setMixture(speciesCount_, kAder, local);
            }
        }
    };
    if (!replayCpu && !partition_ && (!kAder || !drift || Grid::kPredictorMeans)) {
        prepareBatch();
    }
    // Construct distributed storage in the first checked phase. An allocation
    // failure must reach every rank before the next trace exchange.
    auto const preparePartition = [&](int start, int finish) {
        if (!distributedGpu || batch) return;
        prepareBatch();
        if (!batch || !*batch)
            throw std::length_error("Distributed CUDA batch exceeds cell index range");
        if (local) batch->select(start, finish);
    };
    if (!partition_)
        deviceComposition_ = speciesCount_ > 1 && batch;
    int waitingTicks = 0;
    bool const combined = (batch || distributedGpu) && !kAder && !local;
    auto const composition = [](Grid &g) -> auto & { return g.species_; };
    bool const closed = batch && speciesCount_ < 2 && !local && batch->closedStencil();
    if (!batch && !distributedGpu)
#endif
    {
        if (local && !kAder && corrections_.empty()) {
            corrections_.resize(std::count_if(exchange_.interfaces.begin(),
                exchange_.interfaces.end(), [](Interface const &face) { return face.half >= 0; }));
        }
    }
    // At fine tick i, level l starts iff 2^(finest-l) divides i.
    // A waiting level retains its RK increments or ADER space-time predictor.
    auto const firstLevel = [&](unsigned tick) {
        return !local ? -1 : tick == 0 ? coarsest : finest - std::countr_zero(tick);
    };
    int const fineSteps = 1 << (finest - coarsest);
    for (int tick = 0; tick < fineSteps; ++tick) {
        int const start = firstLevel(tick);
        int const finish = firstLevel(tick + 1);
#ifdef ASTROTIGER_CUDA
        if (batch && local) {
            batch->select(start, finish);
            if (distributed::profile::enabled) waitingTicks += batch->waitingOnly();
        }
#endif
        using Schedule = std::conditional_t<kAder, RotationProfile<order>, RkRotation>;
        std::array<Schedule, 15> profiles;
        int const first = slot(start);
        auto const active = std::span(profiles).subspan(first, varying ? finest - first + 1 : 0);
        if (varying) {
            sampleRotation(active, scale_, startScale, tick * stepSize(finest), stepSize(first));
        }
        bool endpointLimited = false;
#ifdef ASTROTIGER_CUDA
        constexpr auto limiter = isSrhd ? astro_cuda::hydro::Limiter::component :
                                         astro_cuda::hydro::Limiter::moments;
        auto const target = [](Grid &g) -> Fields & { return g.np1State_; };
        auto const finishLimiter = [&](auto *batch) {
            if (!batch || !*batch)
                return;
            if (!endpointLimited && !(kAder && closed)) {
                if (local) batch->select(finish, finish);
                endpointLimited = batch->limited(grids_, target, limiter, true, hasTracer, false);
            }
            if constexpr (hasTracer) {
                if (endpointLimited) {
                    for (std::size_t p = 0; p < size(); ++p) {
                        if (owns(p) && region(p).level >= finish) {
                            grids_[p].collectLimited(limiterStorage(p, RK::stageCount() - 1),
                                moments_[p], *batch, p, tick + 1 == fineSteps);
                        }
                    }
                }
            }
        };
        if (local && batch && !partition_ && speciesCount_ < 2) {
            if constexpr (supportsBatch) {
                auto const addDrift = [&](size_t p, int s, Fields const &fields) {
                    if constexpr (hasTracer) {
                        double const weight = kAder ? 1. : RK::b(s);
                        moments_[p].drift(fields, -weight * stepSize(region(p).level) *
                            Moments::volume(grids_[p].cellWidth_));
                    }
                };
                if constexpr (!kAder) {
                    onOwners([&](size_t p) {
                        if constexpr (isSrhd)
                            if (tick) return;    // fully resident until synchronization
                        int const level = region(p).level;
                        if (level < start) return;
                        auto &grid = grids_[p];
                        if (level > coarsest) grid.nState_.swap(grid.np1State_);
                        grid.prepareStage(0);
                        if (drift) addDrift(p, 0, grid.np1State_);
                        if constexpr (D == 3 && hasTracer) {
                            if (varying) {
                                double const w = profiles[level].factor[2];
                                grid.motion_.omega = {batchRate.x * w, batchRate.y * w,
                                    batchRate.z * w, RotationClock::supercomoving};
                            }
                        }
                    });
                }
                // synchronizeTau needs just the energy mean at the waiting
                // parent's midpoint. Keep its two coefficients in the usual
                // predictor slots, including donors seen only across corners.
                auto const saveEnergy = [&](int p, int i, double a, double b) {
                    if constexpr (kAder) {
                        using Basis = ader::Basis<D, order, Degree::total>;
                        int const zero = Basis::average[0];
                        int const two = Basis::time[Basis::time[zero].higher].higher;
                        auto &energy = grids_[p].spaceTime_[D + 1];
                        energy[zero][i] = a;
                        energy[two][i] = b;
                    } else if constexpr (hasTracer) {
                        auto &stages = grids_[p].stageStates_;
                        stages[0][D + 1][0][i] = a;
                        stages[1][D + 1][0][i] = b;
                    }
                };
                if (!batch->template subcycle<kAder>(grids_, target, finish, drift,
                        active, addDrift, saveEnergy))
                    throw ReplayLocalHydro{};
                endpointLimited = true;
                finishLimiter(batch);
            }
        } else
#endif
        if constexpr (kAder) {
            auto const sample = [&](int level) -> RotationSample<order> {
                return {.profile = varying ? &profiles[slot(level)] : nullptr};
            };
            checkedPhase([&] {
#ifdef ASTROTIGER_CUDA
                preparePartition(start, finish);
                if (batch) {
                    batch->startMixture(grids_, composition, true);
                    endpointLimited = batch->predict(grids_, target,
                        [](Grid &grid) -> auto & { return grid.spaceTime_; }, active, drift,
                        astro_cuda::hydro::AderEndpoint::patch);
                    batch->exportPrediction(grids_, composition);
                    return;
                }
#endif
                onOwners([&](size_t p) {
                    int const level = region(p).level;
                    if (level >= start) {
                        if (overlap)
                            grids_[p].template aderVolume<true>(stepSize(level), nullptr, sample(level));
                        else
                            grids_[p].aderPredict(stepSize(level), nullptr, sample(level));
                    }
                });
            });
            // Publish predictors before solving internal faces. Keep the
            // shared interfaces after unpack, including both fine halves.
            auto const interiors = [&] {
                onOwners([&](size_t p) {
                    int const level = region(p).level;
                    if (level < start) return;
                    auto &grid = grids_[p];
                    if (overlap) grid.aderInterior(stepSize(level), sample(level));
                    if (drift)
                        moments_[p].drift(grid.spaceTime_,
                            -stepSize(level) * Moments::volume(grid.cellWidth_));
                });
            };
            checkedPhase([&] {
                distributed::InteriorWork const work(interiors);
                exchangeTraces(start, Trace::predictor, overlap ? &work : nullptr);
                if (!overlap && drift) interiors();
#ifdef ASTROTIGER_CUDA
                if (batch) {
                    batch->importMixture(grids_, composition, -1);
                    if (distributedGpu)
                        batch->correct(grids_, target, [](Grid &grid) -> auto & {
                            return grid.spaceTime_;
                        }, varying);
                    batch->finishMixture(grids_, composition, -1);
                    return;
                }
#endif
                faces_.forFaces(layout_, exchange_.interfaces, [&](Interface const &face, size_t) {
                    int const left = region(face.left.patch).level;
                    int const right = region(face.right.patch).level;
                    int const level = std::max(left, right);
                    if (level >= start) {
                        int const half =
                            local && left != right ? int(std::min(left, right) < start) : -1;
                        MassModes mass;
                        auto const flux = aderFlux(
                            face, half, sample(level), speciesCount_ > 1 ? &mass : nullptr);
                        if (speciesCount_ > 1)
                            transportSpecies(face, mass, stepSize(level), {0, start}, half);
                        if (!interfaceMass_.empty())
                            recordMass(face, stepSize(level) * flux[D][0]);
                        lift(face, 1, flux, stepSize(level), 0);
                        lift(face, -1, flux, stepSize(level), 0);
                    }
                });
            });
#ifdef ASTROTIGER_CUDA
            if (!distributedGpu) finishLimiter(batch);
#endif
        } else {
            if (local) {
                onOwners([&](size_t p) {
                    int const level = region(p).level;
                    if (level >= start && level > coarsest) {
                        grids_[p].nState_.swap(grids_[p].np1State_);
                    }
                });
            }
#ifdef ASTROTIGER_CUDA
            if constexpr (supportsBatch) {
                if (closed) {
                    // No pending coarse predictor or
                    // interlevel flux register can observe these stages.
                    for (auto &grid : grids_)
                        grid.prepareStage(0);
                    endpointLimited = batch->limited(grids_, target, limiter, true,
                        hasTracer, true, active);
                    if constexpr (D == 3 && hasTracer) {
                        if (endpointLimited && varying) {
                            double const w = active[0].factor[2];
                            for (auto &grid : grids_)
                                grid.motion_.omega = {batchRate.x * w, batchRate.y * w,
                                    batchRate.z * w, RotationClock::supercomoving};
                        }
                    }
                }
            }
#endif
            for (int s = 0; !endpointLimited && s < RK::stageCount(); ++s) {
                Stage const stage{s, start};
                std::array<Options::Grid::Omega, 15> rates;
                if (varying) {
                    for (int level = first; level <= finest; ++level) {
                        double const w = profiles[level].factor[s];
                        rates[level] = {batchRate.x * w, batchRate.y * w, batchRate.z * w,
                            RotationClock::supercomoving};
                    }
                }
                if constexpr (D == 3 && hasTracer) {
                    if (varying && partition_) {
                        // Both sides solve a shared face. The remote fine owner
                        // and the coarse provisional trace need their own rates.
                        for (size_t p = 0; p < size(); ++p) {
                            if (!owns(p) && region(p).level >= start) {
                                grids_[p].motion_.omega = rates[slot(region(p).level)];
                            }
                        }
                    }
                }
                onOwners([&](size_t p) {
                    if (region(p).level >= start) {
                        if constexpr (D == 3 && hasTracer) {
                            if (varying) {
                                grids_[p].motion_.omega = rates[slot(region(p).level)];
                            }
                        }
#ifdef ASTROTIGER_CUDA
                        if (!combined || (s == 0 && !closed))
#endif
                            grids_[p].prepareStage(s);
                        if constexpr (hasTracer) {
                            if (drift) {
                                moments_[p].drift(state(p), -RK::b(s) * stepSize(region(p).level) *
                                    Moments::volume(grids_[p].cellWidth_));
                            }
                        }
                    }
                });
                exchangeTraces(start, !local ? Trace::state : s == 0 ? Trace::rkStart :
                        s == 1 ? Trace::rkFirst : Trace::rkSecond);
#ifdef ASTROTIGER_CUDA
                bool limitedStage = false;
                auto const increment = [&](Grid &grid) -> Fields & {
                    return combined ? grid.np1State_ : grid.stageStates_[s];
                };
#endif
                checkedPhase([&] {
#ifdef ASTROTIGER_CUDA
                    if constexpr (supportsBatch) {
                        preparePartition(start, finish);
                        if (batch && s == 0) {
                            batch->startMixture(grids_, composition, false);
                            if (combined) batch->begin(grids_);
                            else batch->saveBoundary(grids_);
                        }
                        if (distributedGpu && local) {
                            batch->importHistory(grids_, [&](Grid const &grid) -> Fields const & {
                                return s ? grid.stageStates_[s - 1] : grid.nState_;
                            }, s);
                        }
                        if (batch && batch->limited(grids_, target, limiter, true, false,
                                false, {}, s)) {
                            limitedStage = true;
                            batch->prepareMixture(grids_, composition, s);
                            if (!distributedGpu)
                                batch->applyLimited(grids_, increment, s, active);
                            return;
                        }
                    }
#endif
                    limit(s, stage, s != 0);
#ifdef ASTROTIGER_CUDA
                    if (batch) {
                        if constexpr (supportsBatch) {
                            if (distributedGpu) {
                                // Host fallback must also publish the final admissible trace.
                                onOwners([&](size_t p) {
                                    if (region(p).level >= start) grids_[p].enforceRealizability();
                                });
                                if (speciesCount_ > 1) {
                                    batch->pack(grids_, true, combined ? s : -1);
                                    batch->prepareMixture(grids_, composition, s);
                                }
                                return;
                            }
                            if (combined) {
                                for (auto &grid : grids_)
                                    grid.enforceRealizability();
                                batch->advanceStage(grids_,
                                    [](Grid &grid) -> Fields & { return grid.np1State_; }, s, active);
                                return;
                            }
                            batch->derivative(grids_,
                                [s](Grid &grid) -> Fields & { return grid.stageStates_[s]; },
                                false, active, s);
                        }
                    } else
#endif
                    {
                        onOwners([&](size_t p) {
                            int const level = region(p).level;
                            if (level >= start) {
                                auto &grid = grids_[p];
                                if (overlap) {
                                    if constexpr (!isHelmholtz)
                                        grid.enforceRealizability();
                                    grid.prepareDerivative(stepSize(level), s);
                                    if constexpr (isHelmholtz)
                                        grid.enforceRealizability();
                                } else {
                                    grid.stageDerivative(stepSize(level), s);
                                }
                            }
                        });
                    }
                });
                // Send only admissible traces. The remaining local derivative
                // writes this stage's increment and leaves those traces intact.
                // Drain the exchange before the existing face failure vote.
                auto const interiors = [&] {
                    onOwners([&](size_t p) {
                        int const level = region(p).level;
                        if (level >= start) {
                            auto &grid = grids_[p];
                            grid.computeTimeDerivative(stepSize(level), grid.stageStates_[s], false);
                        }
                    });
                };
                checkedPhase([&] {
                    distributed::InteriorWork const work(interiors);
                    exchangeTraces(start, s ? Trace::limited : Trace::limitedStart,
                        overlap ? &work : nullptr);
#ifdef ASTROTIGER_CUDA
                    if (batch) {
                        if constexpr (supportsBatch) {
                            if (distributedGpu) {
                                batch->importMixture(grids_, composition, s);
                                if (limitedStage)
                                    batch->applyLimited(grids_, increment, s, active);
                                else if (combined)
                                    batch->advanceStage(grids_, target, s, active);
                                else
                                    batch->derivative(grids_, increment, true, active, s);
                            }
                            batch->finishMixture(grids_, composition, s);
                        }
                        return;
                    }
#endif
                    faces_.forFaces(layout_, exchange_.interfaces, [&](Interface const &face, size_t mixed) {
                        int const level =
                            std::max(region(face.left.patch).level, region(face.right.patch).level);
                        if (local && face.half >= 0) {
                            if (level >= start) {
                                subcycleFlux(face, corrections_[mixed], stepSize(level), stage);
                            }
                        } else if (level >= start) {
                            auto const flux = solve(face, {}, {});
                            if (!interfaceMass_.empty())
                                recordMass(face, RK::b(s) * stepSize(level) * flux[D][0]);
                            if (speciesCount_ > 1)
                                transportSpecies(face, flux[D], stepSize(level), stage);
                            lift(face, 1, flux, stepSize(level), s);
                            lift(face, -1, flux, stepSize(level), s);
                        }
                    });
                });
            }
            onOwners([&](size_t p) {
#ifdef ASTROTIGER_CUDA
                if (combined) return;
#endif
                if (region(p).level >= finish) {
                    grids_[p].combineStages(RK::stageCount(), RK::b);
                }
            });
#ifdef ASTROTIGER_CUDA
            if constexpr (supportsBatch)
                if (!distributedGpu) finishLimiter(batch);
#endif
        }
        // A still-open parent is halfway through its step at this endpoint.
        Stage const endpoint{0, finish};
        exchangeTraces(finish, Trace::state);
        constexpr int scratch = RK::stageCount() - 1;
        bool const synchronized = hasTracer && tick + 1 == fineSteps;
        // A distributed limiter reads the new neighbor state, so it must
        // follow the endpoint exchange and share the usual failure reduction.
        auto const limitEndpoint = [&] {
#ifdef ASTROTIGER_CUDA
            if constexpr (supportsBatch)
                if (distributedGpu) finishLimiter(batch);
#endif
            if (!endpointLimited) limit(scratch, endpoint, true, moments_, synchronized);
        };
        // Finish the failure reduction before any site starts collecting
        // moment sums. A waiting parent still needs its predictor storage.
        if constexpr (hasTracer) {
            if (synchronized) {
                if (!endpointLimited)
                    checkedPhase(limitEndpoint);
                restoreMoments(scratch, moments_);
            }
        }
        checkedPhase([&] {
            if (!synchronized && !endpointLimited) {
                limitEndpoint();
            }
#ifdef ASTROTIGER_CUDA
            if constexpr (supportsBatch) {
                if ((retainMass || speciesCount_ > 1) && batch && tick + 1 == fineSteps) {
                    batch->exportMixtureTransfers(grids_, layout_, exchange_.interfaces,
                        speciesMass_, composition, local);
                    batch->exportMassFluxes(grids_, layout_, exchange_.interfaces, interfaceMass_,
                        [](Grid &grid, int d) { return grid.species_.flux(d); }, local);
                }
            }
#endif
            onOwners([&](size_t p) {
                if (region(p).level >= finish) {
                    bool const local = isHelmholtz && speciesCount_ > 1 && getOptions().hydro.localPlasma();
                    if constexpr (!hasTracer) {
                        if (!endpointLimited && !local)
                            grids_[p].enforceRealizability();
                    } else {
                        synchronizeTau(p, endpoint);
                    }
                    if (speciesCount_ > 1 && tick + 1 < fineSteps) {
                        auto& b = grids_[p].species_;
                        if (local)
                            for (auto rho : state(p).getDensity()[0])
                                if (!(rho > 0))
                                    throw typename Grid::InvalidMean();
#ifdef ASTROTIGER_CUDA
                        if (deviceComposition_) {
                            b.limited |= astro_cuda::species_device::limit<D, order, Degree::total>(
                                b.trial, speciesCount_, state(p).getDensity(), &b.initial());
                            return;
                        }
#endif
                        b.limited |=
                            std::ranges::any_of(b.trial.density, [](double x) { return x < 0; });
                        b.trial.template limit<D, order, Degree::total>(
                            speciesCount_, state(p).getDensity(), &b.initial());
                        if (local)
                            grids_[p].enforceRealizability();
                    }
                }
            });
        });
    }
#ifdef ASTROTIGER_CUDA
    if constexpr (Grid::kSpeciesDevice) {
        if (partition_ && speciesCount_ > 1 && distributed::profile::enabled) {
            size_t cells = 0;
            for (size_t p = 0; p < size(); ++p)
                if (owns(p) && (deviceComposition_ || grids_[p].deviceSpecies_.active))
                    cells += grids_[p].species_.cells;
            if (cells)
                std::fprintf(stderr, "amr_cuda_species site=%zu owned=%zu coupled=%d\n",
                    distributed::rank(), cells, int(deviceComposition_));
        }
    }
    if (distributedGpu && distributed::profile::enabled)
        std::fprintf(stderr, "amr_cuda_hydro site=%zu owned=%zu imported=%d waiting_ticks=%d\n",
            distributed::rank(), batch->ownedCells(), batch->importedCells(), waitingTicks);
#endif
}

template <typename I, int D, template <typename, int> class Model>
double HydroImpl<I, D, Model>::advance(
    double time, double finalTime, TimeStepping stepping, Kick const &kick) {
    if (!std::isfinite(time) || !std::isfinite(finalTime)) {
        throw std::invalid_argument("Invalid AMR hydro step time");
    }
    if (kick.apply && !(kick.maxAcceleration >= 0 && std::isfinite(kick.maxAcceleration))) {
        throw std::invalid_argument("Invalid AMR acceleration bound");
    }
    int coarsest = levels_, finest = 0;
    for (auto const& patch : layout_) {
        coarsest = std::min(coarsest, patch.level);
        finest = std::max(finest, patch.level);
    }
    if (stepping == TimeStepping::synchronized) {
        coarsest = finest;
    }
    bool const local = finest > coarsest;
    size_t cellUpdates = 0;
    bool const scaled = D == 3 && scale_.enabled();
    auto const start = scaled ? scale_.at(time) : cosmology::State{1, 0};
    bool const varying = varyingRotation();
    auto const initial = omega_.rotating() ? solverOmega(start.a) : omega_;
    std::array<double, D> rates{};
    bool distributedGpu = false;
    bool declineGpu = false;
    bool const saveFluxes = kick.recordMass || speciesCount_ > 1;
    auto const beginMassFluxes = [&] {
        interfaceMass_.assign(exchange_.interfaces.size(), 0.);
        // Allocate within the first checked phase. An owner that cannot fit
        // its mixture must fail collectively before any neighbor enters a halo.
        if (speciesCount_ > 1) {
            if (interfaceMass_.size() > speciesMass_.max_size() / speciesCount_)
                throw std::length_error("Invalid species interface count");
            speciesMass_.assign(interfaceMass_.size() * speciesCount_, 0.);
            if (local && !kAder) {
                if (corrections_.empty())
                    corrections_.resize(std::count_if(exchange_.interfaces.begin(),
                        exchange_.interfaces.end(), [](Interface const& f) { return f.half >= 0; }));
                if (corrections_.size() > speciesCorrections_.max_size() / speciesCount_)
                    throw std::length_error("Invalid species correction count");
                speciesCorrections_.resize(corrections_.size() * speciesCount_);
            }
        }
        onOwners([&](size_t p) {
            grids_[p].species_.begin(D, 0, region(p).box.volume());
        });
    };
    bool const reactions = reacting();
    std::vector<species::Field> savedSpecies;
    int reactionRetries = 0;
    bool const split = kick.apply || reactions;
    checkedPhase([&] {
        if ((local || split) && !kAder && rollback_.empty())
            rollback_.resize(size());
        if (reactions)
            savedSpecies.resize(size());
        if (saveFluxes) {
            beginMassFluxes();
        } else if (!interfaceMass_.empty()) {
            clearMassFluxes();
        }
#ifdef ASTROTIGER_CUDA
        if constexpr (!isHelmholtz && (!isSrhd || D == 2)) {
            if (partition_) {
                std::size_t owned = 0;
                for (size_t p = 0; p < size(); ++p)
                    if (owns(p)) owned += region(p).box.volume();
                distributedGpu = owned && astro_cuda::enabled(owned * std::max(1, speciesCount_)) &&
                    (!kAder || omega_.rotating() || Grid::kPredictorMeans);
                declineGpu = owned && !distributedGpu;
            }
        }
#endif
        onOwners([&](size_t p) {
            auto &grid = grids_[p];
            // Allocate before the existing owner vote so no peer can
            // enter trace exchange if another owner ran out of storage.
            if (!kAder && (region(p).level > coarsest || split) && rollback_[p][0][0].size() == 0)
                rollback_[p] = Grid::createSubgrid(region(p).box.volume());
            // Both reaction halves update the transported field in place.
            // The gas snapshot already includes energy and the entropy tracer.
            if (reactions)
                savedSpecies[p] = grid.species_;
            grid.checkMeans();
            if constexpr (D == 3 && hasTracer) {
                if (varying) {
                    grid.motion_.omega = initial;
                }
            }
            speeds_[p] = grid.snapshotSpeeds();
        });
    });
    for (size_t p = 0; p < size(); ++p) {
        if constexpr (D == 3 && hasTracer) {
            if (varying && !owns(p)) {
                grids_[p].motion_.omega = initial;
            }
        }
        auto const &grid = grids_[p];
        auto const &speeds = speeds_[p];
        int const count = local ? 1 << (region(p).level - coarsest) : 1;
        cellUpdates += count * size_t(region(p).box.volume());
        for (int d = 0; d < D; ++d) {
            rates[d] = std::max(rates[d], speeds[d] / (grid.cellWidth_ * count));
        }
    }
    if (partition_) {
        std::array<double, 4> localRates{};
        std::copy(rates.begin(), rates.end(), localRates.begin());
        // Both owners evaluate every shared flux. Avoid mixing CPU and
        // GPU arithmetic on a cut by voting in the spare CFL component.
        // Ranks without cells participate but do not veto the device.
        localRates[3] = declineGpu;
        auto const all = distributed::maximum(localRates);
        distributedGpu = distributedGpu && !all[3];
#ifdef ASTROTIGER_CUDA
        // Idle sites must also use the device protocol to propagate local
        // failures, even though they own no cells and launch no kernels.
        deviceComposition_ = !isHelmholtz && (!isSrhd || D == 2) && speciesCount_ > 1 && !all[3];
#endif
        std::copy_n(all.begin(), D, rates.begin());
    }
    double rate = (2 * order - 1) * std::accumulate(rates.begin(), rates.end(), 0.0);
    if constexpr (D == 3) {
        if (omega_.rotating()) {
            // Bound the explicit momentum source by |omega| dt <= 1 even in comoving flow.
            double spin = I::cfl() * std::hypot(initial.x, initial.y, initial.z);
            if (varying) {
                // Above a0, |H| <= frequency. Below a0, |d(a²)/dt| <= 2 frequency a0².
                // The step cap gives a²/a0² <= exp(0.2) < 1.25 even through turnaround.
                // Tighten the bound for short drifts before adding the speed change
                // to the initial relative waves. A larger speed alone can cancel u.
                double const maxDt = std::min(finalTime - time,
                    1.25 * start.a * start.a * (I::cfl() / std::max(rate, spin)));
                double const change = std::expm1(2 * std::min(scale_.maxStepFraction,
                    scale_.stepFrequency(start.a) * maxDt));
                // On the unit cube sum_d max |w_d| <= sum_i |omega_i|.
                double const speed = std::abs(initial.x) + std::abs(initial.y) + std::abs(initial.z);
                rate += (2 * order - 1) * (width_ << coarsest) * change * speed;
                spin *= 1 + change;
            }
            rate = std::max(rate, spin);
        }
    }
    if (kick.apply) {
        // The initial half-kick shifts all velocities. Solve the quadratic
        // CFL bound (rate + beta dt) dt <= CFL before any patch is changed.
        double const beta = 0.5 * (2 * order - 1) * (width_ << coarsest) * kick.maxAcceleration;
        rate = 0.5 * (rate + std::hypot(rate, std::sqrt(4 * I::cfl() * beta)));
    }
    // For a monatomic gas the supercomoving Euler equations have no
    // expansion source. Split the drift integral dyadically on all levels.
    double const cfl = I::cfl() / rate;
    double dt = std::min(finalTime - time, cfl);
    double drift = dt;
    if (scaled) {
        auto const interval = scale_.step(start, finalTime - time, cfl);
        AmrFrame::supercomovingFactors(interval.end.a);
        dt = interval.physical;
        drift = interval.supercomoving;
    }
    if ((local || split) && !kAder) {
        // Substeps and split kicks both replace RK's initial state. Keep a
        // pristine copy so a retry can apply the new half-step exactly once.
        for (size_t p = 0; p < size(); ++p) {
            if (owns(p) && (region(p).level > coarsest || split)) {
                rollback_[p].swap(grids_[p].nState_);
            }
        }
    }
    auto const restore = [&] {
        if (saveFluxes) {
            beginMassFluxes();
        }
        onOwners([&](size_t p) {
            if constexpr (Grid::kReactive) {
                if (reactions) {
                    static_cast<species::Field&>(grids_[p].species_) = savedSpecies[p];
                    grids_[p].sourceHeat_ = 0;
                }
            }
            if constexpr (kAder) {
                state(p) = grids_[p].nState_;
            } else if (region(p).level > coarsest || split) {
                state(p) = rollback_[p];
            } else {
                grids_[p].prepareStage(0);
            }
        });
    };
    // This choice follows the attempt across HPX suspensions.
    bool replayCpu = false;
    while (time + dt > time) {
        try {
            if (split) {
                // Split about the full synchronization interval. The transport
                // subcycles share one conservative species reflux and commit.
                checkedPhase([&] {
                    onOwners([&](size_t p) {
                        if (kick.apply)
                            kick.apply(p, state(p), 0.5 * dt);
                        if constexpr (Grid::kReactive) {
                            if (reactions) {
                                int const steps = local ? 1 << (region(p).level - coarsest) : 1;
                                grids_[p].sourceHeat_ = grids_[p].halfSourceStep(dt, steps);
                            }
                        }
                        // Fine RK patches swap at the start of each substep.
                        if (!kAder && region(p).level <= coarsest) {
                            grids_[p].nState_.swap(state(p));
                        }
                    });
                });
            }
            attempt(drift, coarsest, finest, start, distributedGpu, kick.recordMass, replayCpu);
            if (speciesCount_)
                advectSpecies(kick.recordMass);
            if constexpr (Grid::kReactive) {
                if (reactions) {
                    checkedPhase([&] {
                        onOwners([&](size_t p) { grids_[p].sourceHeat_ += grids_[p].halfSourceStep(dt); });
                    });
                }
            }
#ifdef ASTROTIGER_CUDA
        } catch (ReplayLocalHydro const &) {
            // No intermediate RK increments or complete ADER predictors
            // were published. Reconstruct from the last synchronization
            // at the same dt before deciding whether a retry is required.
            restore();
            replayCpu = true;
            continue;
#endif
        } catch (typename Grid::InvalidMean const&) {
            restore();
            if (reactions && ++reactionRetries > 24)
                throw;
            drift *= 0.5;
            dt = scaled ? scale_.advance(start, drift, cosmology::Clock::supercomoving).physical :
                          drift;
            continue;
        } catch (...) {
            restore();
            throw;
        }
        lastFineSteps_ = 1 << (finest - coarsest);
        lastCellUpdates_ = cellUpdates;
        return dt;
    }
    throw std::runtime_error("AMR hydro time step stalled");
}

#ifdef ASTROTIGER_HELMHOLTZ
template class HydroImpl<Hydro::RK, 2, HelmholtzState>;
template class HydroImpl<Hydro::RK, 3, HelmholtzState>;
#endif
template class HydroImpl<Hydro::RK, 3, SRHDStateHLL>;
template class HydroImpl<Hydro::RK, 3, SRHDStateHLLC>;
template class HydroImpl<Hydro::RK, 2, SRHDStateHLL>;
template class HydroImpl<Hydro::RK, 2, SRHDStateHLLC>;
template class HydroImpl<Hydro::RK>;
template class HydroImpl<Ader>;
template class HydroImpl<Hydro::RK, 3>;
template class HydroImpl<Ader, 3>;

}    // namespace amr
