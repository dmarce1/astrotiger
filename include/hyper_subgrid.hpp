// Advance one DG block with periodic or patch boundaries.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <functional>
#include <limits>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <valarray>

#include <hpx/future.hpp>

#include "ader.hpp"
#include "box.hpp"
#include "checkpoint.hpp"
#include "container_arithmetic.hpp"
#include "dg/dg_transforms.hpp"
#include "euler_state.hpp"
#include "face.hpp"
#include "silo_output.hpp"
#include "simd.hpp"

template <typename V>
inline V minmod(V const& a, V const& b) {
    using std::abs;
    using std::copysign;
    using std::min;
    V const half(0.5f);
    return (copysign(half, a) + copysign(half, b)) * min(abs(a), abs(b));
}

namespace amr {
template <typename>
class HydroImpl;
}

// The uniform drivers keep their compile-time extents. Width zero selects a
// rectangular patch with local, zero-based indices and a runtime shape.
template <int dimensions, int width>
struct SubgridShape {
    static constexpr Box<dimensions, int> interior{width};
};

template <int dimensions>
struct SubgridShape<dimensions, 0> {
    Box<dimensions, int> interior;
};

template <typename Scalar, int dimensionCount, int interiorWidth, int modeCount,
    typename Integrator, template <typename, int> typename StateTemplate,
    Degree degree = Degree::total>
struct HyperSubgrid : private SubgridShape<dimensionCount, interiorWidth> {
    template <typename>
    friend class amr::HydroImpl;
    using Type = Scalar;
    using RungeKutta = Integrator;
    template <typename T>
    using State = StateTemplate<T, dimensionCount>;
    static constexpr int kDimensionCount = dimensionCount;
    static constexpr int kInteriorWidth = interiorWidth;
    static constexpr int kModeCount = modeCount;

private:
    static constexpr bool kAder = std::is_same_v<Integrator, Ader>;
    static constexpr bool kHydro = requires { typename State<Type>::PrimitiveJumps; };
    static_assert(!kAder || kHydro, "ADER is available only for Euler hydrodynamics");
    static constexpr bool kM1 = requires { requires State<Type>::kM1; };
    static constexpr Type kZero = Type(0);
    static constexpr Type kOne = Type(1);
    static constexpr Type kTwo = Type(2);
    static constexpr Type kHalf = kOne / kTwo;
    static constexpr int kFaceCount = Face<kDimensionCount>::count();
    static constexpr int kFieldCount = State<Type>::fieldCount();
    static constexpr int kRkStageCount = RungeKutta::stageCount();
    static constexpr int kModeVolume = kModeSize<kDimensionCount, kModeCount, degree>;
    static constexpr int kModeSurface = kModeSize<kDimensionCount - 1, kModeCount, degree>;
    static constexpr int kNodeVolume = kNodeSize<kDimensionCount, kModeCount, kSolverQuadrature>;
    // Piecewise constants need just one flux evaluation per interface.
    static constexpr int kNodeSurface =
        kModeCount == 1 ? 1 : kNodeSize<kDimensionCount - 1, kModeCount, kSolverQuadrature>;
    using CellBox = Box<kDimensionCount, int>;
    using SubgridShape<dimensionCount, interiorWidth>::interior;
    static constexpr RungeKutta kButcherTable{};
    static constexpr int kLowerModes = kDerivativeSize<kDimensionCount, kModeCount, degree>;
    using ModeTable = DgModeTable<Type, kDimensionCount, kModeCount, degree>;
    using Subgrid = State<std::array<std::valarray<Type>, kModeVolume>>;
    using BndHandle = std::function<hpx::future<Subgrid>(int)>;
    using FaceType = Face<kDimensionCount>;

    struct InvalidMean : std::runtime_error {
        InvalidMean()
          : std::runtime_error(kM1 ? "Unrealizable M1 cell average" :
                                    "Hydro requires positive cell averages of density, energy and tau") {}
    };

    static std::gslice storageSlice(CellBox const& layout, CellBox const& region) {
        auto const strides = layout.strides();
        typename CellBox::Point start;
        std::valarray<size_t> sizes(kDimensionCount), steps(kDimensionCount);
        for (int d = 0; d < kDimensionCount; ++d) {
            start[d] = region.lowerBound(d);
            sizes[d] = region.span(d);
            steps[d] = strides[d];
        }
        return std::gslice(layout.flatten(start), sizes, steps);
    }

    // The limiter omits the highest power along the padded axis only. Pack
    // local and neighboring cells in the same compact derivative order.
    static int paddedMode(int const dim, int const modes, int const mode) {
        if constexpr (degree == Degree::tensor && kModeCount > 1) {
            if (modes == kLowerModes) {
                return ModeTable::lowIndex(dim, mode);
            }
        }
        return mode;
    }

    // Padding changes only one axis. Each run spanning that axis and all
    // faster axes is contiguous, so the interior needs no per-cell slice indices.
    void copyInterior(Subgrid& padded, CellBox const& layout, int const dim, int const modes) const {
        size_t const stride = layout.strides()[dim];
        size_t const length = interior.span(dim) * stride;
        size_t const pitch = layout.span(dim) * stride;
        size_t const start = layout.flatten({});
        for (int field = 0; field < kFieldCount; ++field) {
            for (int mode = 0; mode < modes; ++mode) {
                int const source = paddedMode(dim, modes, mode);
                auto const& input = np1State_[field][source];
                auto& output = padded[field][mode];
                for (size_t i = 0, j = start; i < size_t(interior.volume()); i += length, j += pitch) {
                    std::copy_n(&input[i], length, &output[j]);
                }
            }
        }
    }

    static Subgrid createSubgrid(size_t count, int modes = kModeVolume) {
        Subgrid grid;
        for (int field = 0; field < kFieldCount; field++) {
            for (int mode = 0; mode < modes; ++mode) {
                grid[field][mode].resize(count);
            }
        }
        return grid;
    }

    Type cellWidth_;      // Physical width of one cell.
    Subgrid np1State_;    // Current stage or completed step.
    Subgrid nState_;      // Cell modes at the beginning of the step.
    // An active ADER cell keeps one polynomial through the face corrector.
    // Once the level completes, reuse the storage for limiter corrections.
    using SpaceTime = State<std::array<std::valarray<Type>,
        kModeSize<kDimensionCount + 1, kModeCount, degree>>>;
    [[no_unique_address]] std::conditional_t<kAder, SpaceTime, std::array<Type, 0>> spaceTime_;
    [[no_unique_address]] std::array<Subgrid, kRkStageCount>
        stageStates_;    // Time increments for each Runge–Kutta stage.
    [[no_unique_address]] std::array<BndHandle, interiorWidth ? kFaceCount : 0> bndHandles_;

    void allocate() {
        np1State_ = createSubgrid(interior.volume());
        nState_ = createSubgrid(interior.volume());
        if constexpr (kAder) {
            for (auto& field : spaceTime_) {
                for (auto& mode : field) {
                    mode.resize(interior.volume());
                }
            }
        }
        for (auto& stage : stageStates_) {
            stage = createSubgrid(interior.volume());
        }
    }

public:
    HyperSubgrid(Type const& xNint = Type(1)) requires(interiorWidth > 0)
      : cellWidth_(xNint / Type(kInteriorWidth)) {
        allocate();
        for (FaceType face = FaceType::begin(); face < FaceType::end(); face++) {
            bndHandles_[face] = boundaryHandle<true>(face.flip());
        }
    }
    HyperSubgrid(CellBox const& region, Type h) requires(interiorWidth == 0)
      : cellWidth_(h) {
        interior = CellBox(region.span());
        allocate();
    }
    Subgrid createSinglePaddedSubgrid(FaceType face)
        requires(interiorWidth > 0)
    {
        hpx::future<Subgrid> bndFuture = bndHandles_[face](kModeVolume);
        int const dim = face.dimension();
        bool const high = face.direction() > 0;
        auto const layout = high ? interior.pad(dim, {0, 1}) : interior.pad(dim, {1, 0});
        Subgrid gState = createSubgrid(layout.volume());
        auto const bndSlice = storageSlice(layout, layout.slice(dim, high ? kInteriorWidth : -1));
        copyInterior(gState, layout, dim, kModeVolume);
        auto const bndState = bndFuture.get();
        for (int field = 0; field < kFieldCount; field++) {
            for (int mode = 0; mode < kModeVolume; mode++) {
                gState[field][mode][bndSlice] = bndState[field][mode];
            }
        }
        return gState;
    }
    Subgrid createDoublePaddedSubgrid(int dim)
        requires(interiorWidth > 0)
    {
        return paddedModes(dim, kModeVolume);
    }

private:
    Subgrid paddedModes(int const dim, int const modes) {
        auto const layout = interior.pad(dim, 1);
        Subgrid gState = createSubgrid(layout.volume(), modes);
        hpx::future<Subgrid> bndFuture1 = bndHandles_[FaceType(dim, -1)](modes);
        hpx::future<Subgrid> bndFuture2 = bndHandles_[FaceType(dim, +1)](modes);
        auto const bndSlice1 = storageSlice(layout, layout.slice(dim, -1));
        auto const bndSlice2 = storageSlice(layout, layout.slice(dim, kInteriorWidth));
        copyInterior(gState, layout, dim, modes);
        auto const bndState1 = bndFuture1.get();
        auto const bndState2 = bndFuture2.get();
        for (int field = 0; field < kFieldCount; field++) {
            for (int mode = 0; mode < modes; mode++) {
                gState[field][mode][bndSlice1] = bndState1[field][mode];
                gState[field][mode][bndSlice2] = bndState2[field][mode];
            }
        }
        return gState;
    }

public:
    void initialize(
        std::function<State<Type>(std::array<Type, kDimensionCount> const&)> const& initialState,
        typename CellBox::Point const& origin = {}) {
        // Sample inside each cell so a discontinuity on a face cannot bias its mean.
        constexpr auto kInitialRule = Quadrature::gaussLegendre;
        constexpr int kInitialNodes = kNodeSize<kDimensionCount, kModeCount, kInitialRule>;
        Type const halfCellWidth = Type(0.5) * cellWidth_;
        State<std::array<std::valarray<Type>, kInitialNodes>> nodalValues;
        for (auto& field : nodalValues) {
            for (auto& node : field) {
                node.resize(interior.volume());
            }
        }
        for (int node = 0; node < kInitialNodes; node++) {
            auto const quadraturePoint =
                getQuadraturePoint<Type, kDimensionCount, kModeCount, kInitialRule>(node);
            forEach(interior, [&](auto const& point) {
                size_t const i = interior.flatten(point);
                std::array<Type, kDimensionCount> x;
                for (int dim = 0; dim < kDimensionCount; ++dim) {
                    x[dim] = (Type(origin[dim] + point[dim]) + kHalf) * cellWidth_ +
                        quadraturePoint[dim] * halfCellWidth;
                }
                auto const state = initialState(x);
                for (int field = 0; field < kFieldCount; ++field) {
                    nodalValues[field][node][i] = state[field];
                }
            });
        }
        for (int field = 0; field < kFieldCount; ++field) {
            forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
                size_t const i = interior.flatten(point);
                auto nodes = cell_simd::load<V>(nodalValues[field], i);
                cell_simd::storePrefix(np1State_[field], i,
                    dgAnalyzeInPlace<V, kDimensionCount, kModeCount, kInitialRule, degree>(nodes));
            });
        }
        enforceRealizability();
    }
    void output(std::string const& base, int cycle, double time, bool restart = false) const
        requires(interiorWidth > 0)
    {
        visualization::writeSilo<dimensionCount, interiorWidth>(
            base, cycle, time, cellWidth_, np1State_, State<Type>::getFieldNames(), restart);
    }
    void writeCheckpoint(std::string const& filename, int cycle, double time) const
        requires(interiorWidth > 0)
    {
        checkpoint::transfer<true, dimensionCount, interiorWidth, modeCount, kSolverQuadrature,
            degree>(filename, cellWidth_, np1State_, State<Type>::getFieldNames(), {cycle, time});
    }
    checkpoint::Step readCheckpoint(std::string const& filename)
        requires(interiorWidth > 0)
    {
        // Stage into the existing step buffer so a failed read leaves the solution intact.
        auto const step = checkpoint::transfer<false, dimensionCount, interiorWidth, modeCount,
            kSolverQuadrature, degree>(filename, cellWidth_, nState_, State<Type>::getFieldNames());
        if constexpr (kM1) {
            limitRadiation(nState_);
        }
        np1State_.swap(nState_);
        return step;
    }
    // Public requests for m modes always return the first m volume modes.
    auto getBoundaryHandle(FaceType const face) const
        requires(interiorWidth > 0)
    {
        return boundaryHandle<false>(face);
    }

private:
    template <bool forPadding>
    auto boundaryHandle(FaceType const face) const {
        return [this, face](int const modes = kModeVolume) {
            return hpx::async([this, face, modes]() {
                auto const dim = face.dimension();
                auto const edge =
                    interior.slice(dim, face.direction() < 0 ? 0 : kInteriorWidth - 1);
                auto const slice = storageSlice(interior, edge);
                Subgrid bndState = createSubgrid(edge.volume(), modes);
                for (int field = 0; field < kFieldCount; field++) {
                    for (int mode = 0; mode < modes; mode++) {
                        int const source = forPadding ? paddedMode(dim, modes, mode) : mode;
                        bndState[field][mode] = np1State_[field][source][slice];
                    }
                }
                return bndState;
            });
        };
    }

public:
    Type beginStep()
        requires(interiorWidth > 0)
    {
        auto const maximum = snapshotSpeeds();
        Type sum = kZero;
        for (Type const speed : maximum) {
            sum += speed;
        }
        return cellWidth_ * kButcherTable.cfl() / (Type(2 * kModeCount - 1) * sum);
    }
private:
    auto snapshotSpeeds() {
        using std::abs;
        using std::max;
        nState_ = np1State_;
        std::array<Type, kDimensionCount> maximum{};
        forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
            size_t const i = interior.flatten(point);
            auto const nodes = volumeNodes<V>(readModes<V>(np1State_, i));
#pragma GCC unroll 3
            for (int dim = 0; dim < kDimensionCount; ++dim) {
                V speed(kZero);
                constexpr int kSpeedNodes = kModeCount == 1 ? 1 : kNodeVolume;
                for (int node = 0; node < kSpeedNodes; ++node) {
                    auto const speeds = nodeState(nodes, node).eigenvalues(dim);
                    speed = max(speed, max(abs(speeds.lower()), abs(speeds.upper())));
                }
                if constexpr (std::experimental::is_simd_v<V>) {
                    maximum[dim] = std::max(maximum[dim], hmax(speed));
                } else {
                    maximum[dim] = std::max(maximum[dim], speed);
                }
            }
        });
        return maximum;
    }

public:
    Subgrid const& state() const {
        return np1State_;
    }
    // Each cell predicts independently, then the corrector integrates both
    // sides of every internal face. A patch delegates its exterior to AMR.
    template <bool useLimiter = true, typename Source = std::nullptr_t>
    void aderPredict(Type dt, Source const& source = nullptr)
        requires(kAder)
    {
        Type const scale = kTwo * dt / cellWidth_;
        forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
            using Local = ader::Predictor<V, kDimensionCount, kModeCount, degree, State>;
            size_t const i = interior.flatten(point);
            Modes<V> update;
            for (int f = 0; f < kFieldCount; ++f) {
                update[f] = cell_simd::load<V>(np1State_[f], i);
            }
            auto const q = [&] {
                if constexpr (std::is_same_v<Source, std::nullptr_t>) {
                    return Local::template predict<useLimiter>(update, dt, cellWidth_);
                } else {
                    return Local::template predict<useLimiter>(
                        update, dt, cellWidth_, [&](auto& nodes) { source(point, nodes); });
                }
            }();
            Local::addVolume(update, q, scale);
            for (int f = 0; f < kFieldCount; ++f) {
                cell_simd::store(spaceTime_[f], i, q[f]);
                cell_simd::store(np1State_[f], i, update[f]);
            }
        });
        for (int dim = 0; dim < kDimensionCount; ++dim) {
            int const stride = interior.strides()[dim];
            aderFaces(dim, interior.shrink(dim, {1, 0}), -stride, scale);
            if constexpr (interiorWidth > 0) {
                aderFaces(dim, interior.slice(dim, 0), (kInteriorWidth - 1) * stride, scale);
            }
        }
    }
    template <bool useLimiter = true, typename Source = std::nullptr_t>
    Subgrid& aderStep(Type dt, Source const& source = nullptr)
        requires(kAder && interiorWidth > 0)
    {
        aderPredict<useLimiter>(dt, source);
        if constexpr (useLimiter) {
            limit(spaceTime_);
        }
        synchronizeTau<useLimiter>(spaceTime_);
        return np1State_;
    }
    // A coupled integrator can solve its local source between forming the
    // stage state and evaluating transport.
    Subgrid& prepareStage(int stageIndex) requires(!kAder) {
        combineStages(stageIndex, [stageIndex](int j) { return kButcherTable.a(stageIndex, j); });
        return np1State_;
    }
    // Forward any uniform face data (e.g. optical depth) to the state's Riemann solver.
    Subgrid& stageDerivative(Type const& timeStepSize, int stageIndex, auto const&... faceData)
        requires(!kAder)
    {
        enforceRealizability();
        computeTimeDerivative(timeStepSize, stageStates_[stageIndex], false, faceData...);
        return stageStates_[stageIndex];
    }
    template <bool useLimiter = true>
    Subgrid& subStep(Type const& timeStepSize, int stageIndex, auto const&... faceData)
        requires(interiorWidth > 0 && !kAder)
    {
        prepareStage(stageIndex);
        if constexpr (useLimiter) {
            // This stage's increment is still free for limiter corrections.
            limit(stageStates_[stageIndex]);
        }
        return stageDerivative(timeStepSize, stageIndex, faceData...);
    }
    template <bool useLimiter = true>
    Subgrid& endStep(auto const&... finish)
        requires(interiorWidth > 0 && !kAder)
    {
        combineStages(kRkStageCount, [](int j) { return kButcherTable.b(j); });
        (finish(np1State_), ...);
        if constexpr (useLimiter) {
            limit(stageStates_.back());
        }
        if constexpr (requires { np1State_.getTau(); }) {
            synchronizeTau<useLimiter>(stageStates_.back());
        }
        enforceRealizability();
        return np1State_;
    }
    void applyLimiter()
        requires(interiorWidth > 0)
    {
        if constexpr (kModeVolume > 1) {
            if constexpr (kAder) {
                limit(spaceTime_);
            } else {
                limit(stageStates_.back());
            }
            enforceRealizability();
        } else {
            checkMeans();
        }
    }

    // M1 needs this even when smooth transport bypasses the slope limiter.
    void enforceRealizability() {
        if constexpr (kM1) {
            limitRadiation(np1State_);
        }
    }

    // beginStep() saved a common start state for every participating grid.
    // A bad mean cannot be repaired by shrinking nonconstant modes.
    Type advanceRadiation(Type time, Type dt, auto const &attempt, auto *...coupled)
        requires(interiorWidth > 0)
    {
        while (time + dt > time) {
            try {
                attempt(dt);
                return dt;
            } catch (InvalidMean const &) {
                np1State_ = nState_;
                (coupled->prepareStage(0), ...);
                dt *= kHalf;
            }
        }
        throw std::runtime_error("Radiation time step stalled");
    }

    // RK stage zero rebuilds the state from the snapshot. ADER accumulates
    // into the solution in place, so restore it explicitly on rejection.
    Type advanceHydro(Type time, Type finalTime)
        requires(interiorWidth > 0)
    {
        if constexpr (kAder) {
            checkMeans();
        }
        Type dt = std::min(beginStep(), finalTime - time);
        while (time + dt > time) {
            int stage = 0;
            try {
                if constexpr (kAder) {
                    aderStep(dt);
                } else {
                    for (; stage < kRkStageCount; ++stage) {
                        subStep(dt, stage);
                    }
                    endStep();
                }
                return dt;
            } catch (InvalidMean const &) {
                if constexpr (kAder) {
                    np1State_ = nState_;
                } else if (stage == 0) {
                    throw;
                }
                dt *= kHalf;
            }
        }
        np1State_ = nState_;
        throw std::runtime_error("Hydro time step stalled");
    }

private:
    template <typename V>
    using Modes = State<std::array<V, kModeVolume>>;

    template <typename V>
    static auto readModes(Subgrid const& grid, size_t i) {
        return [&grid, i](int field) { return cell_simd::load<V>(grid[field], i); };
    }

    template <typename V, size_t count>
    static State<V> nodeState(
        std::array<std::array<V, count>, kFieldCount> const& nodes, int node) {
        State<V> state;
        for (int field = 0; field < kFieldCount; ++field) {
            state[field] = nodes[field][node];
        }
        return state;
    }

    template <typename V>
    static auto volumeNodes(auto const& read) {
        std::array<std::array<V, kNodeVolume>, kFieldCount> nodes;
        for (int field = 0; field < kFieldCount; ++field) {
            if constexpr (kModeCount == 1) {
                nodes[field].fill(read(field)[0]);
            } else {
                DgKernels<V, kDimensionCount, kModeCount, kSolverQuadrature, degree>::synthesize(
                    read(field), nodes[field]);
            }
        }
        return nodes;
    }

    void combineStages(int count, auto weight) {
        for (int field = 0; field < kFieldCount; ++field) {
            for (int mode = 0; mode < kModeVolume; ++mode) {
                forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
                    size_t const i = interior.flatten(point);
                    auto value = cell_simd::load<V>(nState_[field][mode], i);
                    for (int j = 0; j < count; ++j) {
                        value += weight(j) * cell_simd::load<V>(stageStates_[j][field][mode], i);
                    }
                    cell_simd::store(np1State_[field][mode], i, value);
                });
            }
        }
    }

    void checkMeans() const {
        if constexpr (requires { np1State_.getTau(); }) {
            forEachSimd<Type>(interior, [&]<typename V>(auto const &point) {
                size_t const i = interior.flatten(point);
                State<V> mean;
                mean.setDensity(cell_simd::load<V>(np1State_.getDensity()[0], i));
                mean.setEnergy(cell_simd::load<V>(np1State_.getEnergy()[0], i));
                mean.setTau(cell_simd::load<V>(np1State_.getTau()[0], i));
                if (!mean.sanityCheck()) {
                    throw InvalidMean();
                }
            });
        } else if constexpr (kM1) {
            forEachSimd<Type>(interior, [&]<typename V>(auto const &point) {
                radiationMean<V>(np1State_, interior.flatten(point));
            });
        }
    }

    template <typename V>
    static State<V> radiationMean(Subgrid const &grid, size_t i) {
        State<V> mean;
        for (int f = 0; f < kFieldCount; ++f) {
            mean[f] = cell_simd::load<V>(grid[f][0], i);
        }
        if (!mean.sanityCheck()) {
            throw InvalidMean();
        }
        return mean;
    }

    // The M1 cone is convex. Compare energy and the full flux vector at
    // matching Bernstein indices, then use one factor for every field.
    void limitRadiation(Subgrid &grid) {
        forEachSimd<Type>(interior, [&]<typename V>(auto const &point) {
            using std::experimental::all_of;
            using std::experimental::where;
            using std::min;
            size_t const i = interior.flatten(point);
            auto const mean = radiationMean<V>(grid, i);
            if constexpr (kModeVolume > 1) {
                constexpr int count = kSquareSize<kDimensionCount, kModeCount>;
                std::array<std::array<V, count>, kFieldCount> net;
                V theta(kOne);
                auto const scaled = [&](int field) {
                    auto modes = cell_simd::load<V>(grid[field], i);
                    for (int m = 1; m < kModeVolume; ++m) {
                        modes[m] *= theta;
                    }
                    return modes;
                };
                auto const transform = [&]() {
                    for (int f = 0; f < kFieldCount; ++f) {
                        DgModalKernels<V, kDimensionCount, kModeCount, degree>::legendre2Bernstein(
                            scaled(f), net[f]);
                    }
                };
                transform();
                V const margin = std::sqrt(std::numeric_limits<Type>::epsilon()) * mean.getEnergy();
                bool interior = true;
                for (int j = 0; j < count; ++j) {
                    auto const control = nodeState(net, j);
                    if (!all_of(control.realizable(margin))) {
                        interior = false;
                        theta = min(theta, findPositivityPreservingTheta(mean, control));
                    }
                }
                if (interior) {
                    return;
                }
                // Near a beam the two transforms can round in different directions.
                // Check the actual transport nodes too. Keep the mean in any lane
                // where rescaling left an inadmissible control or trace.
                if (!all_of(theta == V(kOne))) {
                    transform();
                    for (int j = 0; j < count; ++j) {
                        where(!nodeState(net, j).realizable(), theta) = V(kZero);
                    }
                }
                auto const nodes = volumeNodes<V>(scaled);
                for (int q = 0; q < kNodeVolume; ++q) {
                    where(!nodeState(nodes, q).realizable(), theta) = V(kZero);
                }
                if (all_of(theta == V(kOne))) {
                    return;
                }
                for (auto &field : grid) {
                    for (int m = 1; m < kModeVolume; ++m) {
                        cell_simd::store(field[m], i, theta * cell_simd::load<V>(field[m], i));
                    }
                }
            }
        });
    }

    // Only the tensor-degree fallback needs a full scalar control net.
    template <typename V, size_t count>
    static V bernsteinMinimum(std::array<V, count> const &modes) {
        using std::min;
        auto const input = std::span(modes).template first<kModeVolume>();
        if constexpr (degree == Degree::total) {
            return dgBernsteinMinimum<V, kDimensionCount, kModeCount>(input);
        } else {
            std::array<V, kSquareSize<kDimensionCount, kModeCount>> net;
            DgModalKernels<V, kDimensionCount, kModeCount, degree>::legendre2Bernstein(input, net);
            V minimum = net[0];
            for (size_t j = 1; j < net.size(); ++j) {
                minimum = min(minimum, net[j]);
            }
            return minimum;
        }
    }

    // A three-point maximum along each periodic axis includes all 3^D neighbors.
    // The last stage is spent, so its mean rows can hold the intermediate maxima.
    template <bool useLimiter>
    void synchronizeTau(auto& scratch) {
        auto const* energy = &np1State_.getEnergy()[0];
        for (int d = 0; d < kDimensionCount; ++d) {
            auto& maximum = scratch[d % 2][0];
            int const stride = interior.strides()[d];
            int const span = kInteriorWidth * stride;
            for (int i = 0; i < interior.volume(); ++i) {
                int const offset = i % span;
                int const lo = i - stride + (offset < stride ? span : 0);
                int const hi = i + stride - (offset >= span - stride ? span : 0);
                maximum[i] = std::max((*energy)[i], std::max((*energy)[lo], (*energy)[hi]));
            }
            energy = &maximum;
        }
        updateTau<useLimiter>(*energy);
    }

    template <bool useLimiter>
    void updateTau(std::valarray<Type> const& energy) {
        forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
            using std::experimental::where;
            size_t const i = interior.flatten(point);
            auto const maximum = cell_simd::load<V>(energy, i);
            auto nodes = volumeNodes<V>(readModes<V>(np1State_, i));
            auto& tau = nodes.back();
            decltype(maximum != maximum) changed(false);
            for (int q = 0; q < kNodeVolume; ++q) {
                V const updated = nodeState(nodes, q).synchronizedTau(maximum);
                changed = changed || updated != tau[q];
                tau[q] = updated;
            }
            if (!std::experimental::any_of(changed)) {
                return;
            }
            dgAnalyzeInPlace<V, kDimensionCount, kModeCount, kSolverQuadrature, degree>(tau);
            if constexpr (useLimiter && kModeVolume > 1) {
                // Only tau changed. Limit the projected polynomial about its new mean.
                V const theta = State<V>::positiveTheta(tau[0], bernsteinMinimum(tau));
                for (int m = 1; m < kModeVolume; ++m) {
                    tau[m] *= theta;
                }
            }
            for (int m = 0; m < kModeVolume; ++m) {
                auto& row = np1State_.getTau()[m];
                where(!changed, tau[m]) = cell_simd::load<V>(row, i);
                cell_simd::store(row, i, tau[m]);
            }
        });
    }

    void limit(auto& alpha) {
        limiterSums(alpha, [&](int dim) { return paddedModes(dim, kLowerModes); });
        applySums(alpha);
    }

    // Across a patch hierarchy all directions must read the same stage snapshot.
    void limiterSums(auto& alpha, auto const& pad, bool check = true) {
        if (check) {
            checkMeans();
        }
        if constexpr (kModeVolume > 1 && kHydro) {
            if constexpr (interiorWidth > 0) {
                // The uniform grid can read directly from its periodic state.
                // Exclude the last-axis endpoints from shifted SIMD loads.
                auto const sweep = [&](CellBox const& cells) {
                    forEachSimd<Type>(cells, [&]<typename V>(auto const& point) {
                        limitHydro<V>(alpha, np1State_, interior, point);
                    });
                };
                sweep(interior.slice(kLast, 0));
                if constexpr (kInteriorWidth > 2) {
                    sweep(interior.shrink(kLast, {1, 1}));
                }
                if constexpr (kInteriorWidth > 1) {
                    sweep(interior.slice(kLast, kInteriorWidth - 1));
                }
            } else {
                // Patch ghosts have already been transferred to this cell scale.
                auto const padded = pad();
                auto const layout = interior.pad(1);
                forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
                    limitHydro<V>(alpha, padded, layout, point);
                });
            }
        } else if constexpr (kModeVolume > 1) {
            for (auto& field : alpha) {
                for (int mode = 1; mode < kModeVolume; ++mode) {
                    field[mode] = kZero;
                }
            }
            // Keep all neighbors unchanged until every direction has contributed.
            for (int dim = 0; dim < kDimensionCount; ++dim) {
                auto const padded = pad(dim);
                auto const layout = interior.pad(dim, 1);
                size_t const stride = layout.strides()[dim];
                forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
                    limitDirection<V>(alpha, padded, dim, interior.flatten(point),
                        layout.flatten(point), stride);
                });
            }
        }
    }

    // Every lower mode precedes its child in both DG layouts. Build one
    // stencil per mode, then visit all modes of a given total degree together.
    struct Bound {
        int axis, low;
        Type factor;
    };
    struct HydroMoment {
        int high, power, count;
        std::array<Bound, kDimensionCount> bounds;
    };
    static constexpr auto kHydroMoments = [] {
        std::array<HydroMoment, kModeVolume> moments{};
        for (int d = 0; d < kDimensionCount; ++d) {
            for (int j = 0; j < kLowerModes; ++j) {
                auto const [high, factor] = ModeTable::pairs[d][j];
                auto& m = moments[high];
                m.bounds[m.count++] = {d, ModeTable::lowIndex(d, j), factor};
            }
        }
        for (int high = 1; high < kModeVolume; ++high) {
            auto& m = moments[high];
            m.high = high;
            m.power = moments[m.bounds[0].low].power + 1;
        }
        std::sort(moments.begin(), moments.end(),
            [](auto const& a, auto const& b) { return a.power > b.power; });
        return moments;
    }();

    // Biswas, Devine & Flaherty, Appl. Numer. Math. 14 (1994), 255-283.
    // Rossmanith, RMMC 2010, slide 16 (total-degree groups and mixed modes).
    // https://faculty.sites.iastate.edu/rossmani/files/inline-files/lecture5.pdf#page=18
    // Gryngarten, Smith & Menon (2012), Appendix A, Eqs. (54)-(55).
    // https://msp.org/camcos/2012/7-2/camcos-v7-n2-p01-s.pdf#page=40
    template <typename V>
    void limitHydro(auto& corrections, Subgrid const& neighbors, CellBox const& layout,
        typename CellBox::Point const& point) const {
        using std::abs;
        using std::copysign;
        using std::max;
        using std::experimental::where;
        int const i = interior.flatten(point);
        int const center = layout.flatten(point);
        typename CellBox::Point left, right;
        for (int d = 0; d < kDimensionCount; ++d) {
            int const stride = layout.strides()[d];
            left[d] = center - stride;
            right[d] = center + stride;
            if constexpr (interiorWidth > 0) {
                if (point[d] == 0) {
                    left[d] += kInteriorWidth * stride;
                }
                if (point[d] == kInteriorWidth - 1) {
                    right[d] -= kInteriorWidth * stride;
                }
            }
        }
        State<V> mean;
        for (int f = 0; f < kFieldCount; ++f) {
            mean[f] = cell_simd::load<V>(np1State_[f][0], i);
        }
        typename State<V>::PrimitiveJumps const frame(mean);
        using Mask = decltype(V{} == V{});
        std::array<Mask, kFieldCount> active, changed;
        active.fill(Mask(true));
        changed.fill(Mask(false));
        // The mean is the final entry and serves only as the end of degree one.
        for (int n = 0; n < kModeVolume - 1; ++n) {
            auto const& m = kHydroMoments[n];
            State<V> original;
            for (int f = 0; f < kFieldCount; ++f) {
                original[f] = cell_simd::load<V>(np1State_[f][m.high], i);
            }
            auto const a = frame.decompose(original);
            auto means = a;
            auto faces = a;
            // Fold all 1 + 2*count inputs in the same frozen primitive frame.
            // Each bound reads the original polynomial, including the lower mode.
            for (int j = 0; j < m.count; ++j) {
                auto const [d, low, factor] = m.bounds[j];
                State<V> dl, dr, fl, fr;
                for (int f = 0; f < kFieldCount; ++f) {
                    auto const& base = neighbors[f][low];
                    auto const& high = neighbors[f][m.high];
                    auto const mid = cell_simd::load<V>(np1State_[f][low], i);
                    dl[f] = (mid - cell_simd::load<V>(base, left[d])) * factor;
                    dr[f] = (cell_simd::load<V>(base, right[d]) - mid) * factor;
                    // As in RKDGFMM without gravity, subtract the facing
                    // neighbor moment on both sides after scaling by 1/(2k-1).
                    fl[f] = dl[f] - cell_simd::load<V>(high, left[d]);
                    fr[f] = dr[f] - cell_simd::load<V>(high, right[d]);
                }
                auto const l = frame.decompose(dl);
                auto const r = frame.decompose(dr);
                auto const lf = frame.decompose(fl);
                auto const rf = frame.decompose(fr);
                for (int f = 0; f < kFieldCount; ++f) {
                    means[f] = minmod(means[f], minmod(l[f], r[f]));
                    faces[f] = minmod(faces[f], minmod(lf[f], rf[f]));
                }
            }
            // Apply the 1D face relaxation once to the two joint candidates.
            // Burbeau, Sagaut & Bruneau, ECCOMAS 2000, Eqs. (14)-(24).
            // https://congress2.cimne.com/eccomas/proceedings/eccomas2000/pdf/93.pdf#page=8
            State<V> delta(kZero);
            for (int f = 0; f < kFieldCount; ++f) {
                V const kept = copysign(max(abs(means[f]), abs(faces[f])), a[f]);
                where(active[f], delta[f]) = kept - a[f];
                // A one-ulp difference on a previously limited bound should
                // not trigger a new lower-degree sweep at patch boundaries.
                changed[f] = changed[f] ||
                    (abs(delta[f]) > std::numeric_limits<Type>::epsilon() * abs(a[f]));
            }
            // Store only the change. Untouched modes avoid a primitive round trip.
            auto const change = frame.recompose(delta);
            for (int f = 0; f < kFieldCount; ++f) {
                cell_simd::store(corrections[f][m.high], i, change[f]);
            }
            if (m.power != kHydroMoments[n + 1].power) {
                // Stop independently for each primitive component and cell.
                for (int f = 0; f < kFieldCount; ++f) {
                    active[f] = active[f] && changed[f];
                }
                changed.fill(Mask(false));
            }
        }
    }

    template <typename V>
    static V positiveScale(State<V> const& mean, Modes<V> const& modes) {
        State<V> lower;
        lower.setDensity(bernsteinMinimum(modes.getDensity()));
        lower.setEnergy(bernsteinMinimum(modes.getEnergy()));
        lower.setTau(bernsteinMinimum(modes.getTau()));
        auto theta = findPositivityPreservingTheta(mean, lower);
        // Scaling density to the roundoff margin with finite momentum
        // creates enormous velocities. Keep only the mean in those cells.
        Type const margin = std::sqrt(std::numeric_limits<Type>::epsilon());
        std::experimental::where(lower.getDensity() < margin * mean.getDensity(), theta) = kZero;
        return theta;
    }

    void applySums(auto const& alpha) {
        if constexpr (kModeVolume > 1) {
            forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
                size_t const i = interior.flatten(point);
                Modes<V> modes;
                State<V> mean;
                for (int field = 0; field < kFieldCount; ++field) {
                    modes[field] = cell_simd::load<V>(np1State_[field], i);
                    mean[field] = modes[field][0];
                    for (int mode = 1; mode < kModeVolume; ++mode) {
                        auto const change = cell_simd::load<V>(alpha[field][mode], i);
                        if constexpr (kHydro) {
                            modes[field][mode] += change;
                        } else {
                            modes[field][mode] *= change / Type(ModeTable::directionCount[mode]);
                        }
                    }
                }
                V theta(kOne);
                if constexpr (requires { modes.getTau(); }) {
                    theta = positiveScale(mean, modes);
                }
                for (int field = 0; field < kFieldCount; ++field) {
                    for (int mode = 1; mode < kModeVolume; ++mode) {
                        cell_simd::store(np1State_[field][mode], i, modes[field][mode] * theta);
                    }
                }
            });
        }
    }

    template <typename V>
    void limitDirection(Subgrid& alpha, Subgrid const& padded, int dim, size_t i, size_t center,
        size_t stride) const {
        using std::max;
        using std::experimental::where;
        State<V> mean;
        for (int field = 0; field < kFieldCount; ++field) {
            mean[field] = cell_simd::load<V>(np1State_[field][0], i);
        }
        auto const system = mean.eigenSystem(dim);
        for (int low = 0; low < kLowerModes; ++low) {
            auto const [high, factor] = ModeTable::pairs[dim][low];
            State<V> slope, original;
            for (int field = 0; field < kFieldCount; ++field) {
                auto const& values = padded[field][low];
                auto const mid = cell_simd::load<V>(values, center);
                slope[field] = minmod(cell_simd::load<V>(values, center + stride) - mid,
                    mid - cell_simd::load<V>(values, center - stride));
                original[field] = cell_simd::load<V>(np1State_[field][high], i);
            }
            auto const bounds = system.con2char(slope);
            auto waves = system.con2char(original);
            for (int field = 0; field < kFieldCount; ++field) {
                waves[field] = minmod(waves[field], bounds[field] * factor);
            }
            auto const limited = system.char2con(waves);
            for (int field = 0; field < kFieldCount; ++field) {
                auto denominator = original[field];
                auto const zero = denominator == kZero;
                where(zero, denominator) = kOne;
                V ratio = max(V(kZero), limited[field] / denominator);
                where(zero, ratio) = kZero;
                auto& sums = alpha[field][high];
                cell_simd::store(sums, i, cell_simd::load<V>(sums, i) + ratio);
            }
        }
    }

    template <typename V>
    auto aderTrace(size_t cell, dg::Face face) const {
        std::array<std::array<V, kNodeVolume>, kFieldCount> nodes;
        for (int f = 0; f < kFieldCount; ++f) {
            DgModalKernels<V, kDimensionCount + 1, kModeCount, degree>::trace(face,
                cell_simd::load<V>(spaceTime_[f], cell),
                std::span(nodes[f]).template first<kModeVolume>());
            dgSynthesizeInPlace<V, kDimensionCount, kModeCount, kSolverQuadrature, degree>(nodes[f]);
        }
        return nodes;
    }

    template <typename V>
    static void projectAderFlux(std::array<std::array<V, kNodeVolume>, kFieldCount>& left,
        std::array<std::array<V, kNodeVolume>, kFieldCount> const& right, int dim) {
        for (int node = 0; node < kNodeVolume; ++node) {
            auto const flux =
                solveRiemannProblem(nodeState(left, node), nodeState(right, node), dim);
            for (int f = 0; f < kFieldCount; ++f) {
                left[f][node] = flux[f];
            }
        }
        for (int f = 0; f < kFieldCount; ++f) {
            dgAnalyzeInPlace<V, kDimensionCount, kModeCount, kSolverQuadrature, degree>(left[f]);
        }
    }

    void aderFaces(int dim, CellBox const& faces, int leftOffset, Type scale) {
        using FaceBasis = ader::Basis<kDimensionCount - 1, kModeCount, degree>;
        forEachSimd<Type>(faces, [&]<typename V>(auto const& point) {
            int const rightCell = interior.flatten(point);
            int const leftCell = rightCell + leftOffset;
            auto left = aderTrace<V>(leftCell, dg::toFace(dim + 1, +1));
            auto const right = aderTrace<V>(rightCell, dg::toFace(dim + 1, -1));
            projectAderFlux(left, right, dim);
            for (int f = 0; f < kFieldCount; ++f) {
                std::array<V, kModeSurface> average;
                for (int m = 0; m < kModeSurface; ++m) {
                    average[m] = left[f][FaceBasis::average[m]];
                }
                // Neighboring SIMD packs may overlap. Finish the left update
                // before reading the right pack.
                auto const apply = [&](int cell, dg::Sign sign) {
                    auto const lift = dgLift<V, kDimensionCount, kModeCount, degree>(
                        dg::toFace(dim, sign), average);
                    for (int m = 0; m < kModeVolume; ++m) {
                        auto& row = np1State_[f][m];
                        cell_simd::store(
                            row, cell, cell_simd::load<V>(row, cell) - (sign * scale) * lift[m]);
                    }
                };
                apply(leftCell, +1);
                apply(rightCell, -1);
            }
        });
    }

    template <typename V>
    using FaceValues = std::array<std::array<V, kNodeSurface>, kFieldCount>;

    // Replace the left state with the modal flux shared by both neighbors.
    template <typename V>
    static void projectFlux(
        FaceValues<V>& left, FaceValues<V> const& right, int dim, auto const&... faceData) {
        for (int node = 0; node < kNodeSurface; ++node) {
            auto const f = solveRiemannProblem(
                nodeState(left, node), nodeState(right, node), dim, faceData...);
            for (int field = 0; field < kFieldCount; ++field) {
                left[field][node] = f[field];
            }
        }
        if constexpr (kModeCount > 1) {
            for (auto& field : left) {
                dgAnalyzeInPlace<V, kDimensionCount - 1, kModeCount, kSolverQuadrature, degree>(
                    field);
            }
        }
    }

    template <typename V>
    static void addFluxDifference(Type scale, auto& dest, size_t i, int dim,
        std::array<V, kModeSurface> const& high, std::array<V, kModeSurface> const& low) {
        auto const plus = dgLift<V, kDimensionCount, kModeCount, degree>(FaceType(dim, +1), high);
        auto const minus = dgLift<V, kDimensionCount, kModeCount, degree>(FaceType(dim, -1), low);
        for (int mode = 0; mode < kModeVolume; ++mode) {
            V const prior = cell_simd::load<V>(dest[mode], i);
            cell_simd::store(dest[mode], i, prior - scale * (plus[mode] - minus[mode]));
        }
    }

    template <typename V>
    static void volumeTerms(Type scale, Subgrid& stage, size_t i, bool accumulate,
        std::array<std::array<V, kNodeVolume>, kFieldCount> const& nodes) {
        std::array<std::array<V, kModeVolume>, kFieldCount> increment{};
        if (accumulate) {
            for (int field = 0; field < kFieldCount; ++field) {
                increment[field] = cell_simd::load<V>(stage[field], i);
            }
        }
        if constexpr (kModeCount > 1) {
#pragma GCC unroll 3
            for (int dim = 0; dim < kDimensionCount; ++dim) {
                State<std::array<V, kNodeVolume>> flux;
                for (int node = 0; node < kNodeVolume; ++node) {
                    auto const f = nodeState(nodes, node).flux(dim);
                    for (int field = 0; field < kFieldCount; ++field) {
                        flux[field][node] = f[field];
                    }
                }
                for (int field = 0; field < kFieldCount; ++field) {
                    auto const& delta = dgAnalyzeDerivativeInPlace<V, kDimensionCount, kModeCount,
                        kSolverQuadrature, degree>(dim, flux[field]);
                    for (int low = 0; low < kLowerModes; ++low) {
                        increment[field][ModeTable::pairs[dim][low].high] += scale * delta[low];
                    }
                }
            }
        }
        for (int field = 0; field < kFieldCount; ++field) {
            cell_simd::store(stage[field], i, increment[field]);
        }
    }

    // The last axis needs one row. On each slower axis keep the preceding
    // positive face and the first negative face until the periodic wrap.
    static constexpr int kLast = kDimensionCount - 1;
    struct FaceStrip {
        size_t slots;
        std::valarray<Type> data;

        explicit FaceStrip(size_t count)
          : slots(count)
          , data(kFieldCount * kNodeSurface * count) {}

        template <typename V, int count = kNodeSurface>
        auto load(size_t index) const {
            std::array<std::array<V, count>, kFieldCount> result;
            for (int field = 0; field < kFieldCount; ++field) {
                for (int q = 0; q < count; ++q) {
                    result[field][q] =
                        cell_simd::load<V>(data, index + (field * kNodeSurface + q) * slots);
                }
            }
            return result;
        }

        template <int count = kNodeSurface, typename V>
        void store(size_t index, FaceValues<V> const& face) {
            for (int field = 0; field < kFieldCount; ++field) {
                for (int q = 0; q < count; ++q) {
                    cell_simd::store(
                        data, index + (field * kNodeSurface + q) * slots, face[field][q]);
                }
            }
        }
    };

    template <typename V>
    static FaceValues<V> endpoints(
        std::array<std::array<V, kNodeVolume>, kFieldCount> const& nodes, dg::Face face) {
        FaceValues<V> result;
        for (int j = 0; j < kNodeSurface; ++j) {
            int const q = dgLobattoFaceIndex<kDimensionCount, kModeCount>(face, j);
            for (int field = 0; field < kFieldCount; ++field) {
                result[field][j] = nodes[field][q];
            }
        }
        return result;
    }

    template <typename V>
    static void addInterface(Type scale, Subgrid& stage, int dim, size_t leftCell, size_t rightCell,
        FaceValues<V>& left, FaceValues<V> const& right, auto const&... faceData) {
        projectFlux(left, right, dim, faceData...);
        for (int field = 0; field < kFieldCount; ++field) {
            auto const flux = std::span(left[field]).template first<kModeSurface>();
            using Kernels = DgModalKernels<V, kDimensionCount, kModeCount, degree>;
            std::array<V, kModeVolume> plus, minus;
            Kernels::lift(FaceType(dim, +1), flux, plus);
            Kernels::lift(FaceType(dim, -1), flux, minus);
            for (int mode = 0; mode < kModeVolume; ++mode) {
                auto& dest = stage[field][mode];
                cell_simd::store(
                    dest, leftCell, cell_simd::load<V>(dest, leftCell) - scale * plus[mode]);
                cell_simd::store(
                    dest, rightCell, cell_simd::load<V>(dest, rightCell) + scale * minus[mode]);
            }
        }
    }

public:
    void computeTimeDerivative(
        Type timeStepSize, Subgrid& stage, bool accumulate = true, auto const&... faceData) {
        Type const scale = kTwo * timeStepSize / cellWidth_;
        auto const strides = interior.strides();
        int const width = interior.span(kLast);
        size_t slots = width + 1;
        for (int d = 0; d < kLast; ++d) {
            slots += strides[d];
        }
        FaceStrip positive(slots), negative(interiorWidth ? slots : width + 1);
        Box<1, int> const row(width);
        forEach(interior.slice(kLast, 0), [&](auto const& point) {
            size_t const start = interior.flatten(point);
            forEachSimd<Type>(row, [&]<typename V>(auto const& x) {
                size_t const i = start + x[0];
                auto const nodes = volumeNodes<V>(readModes<V>(np1State_, i));
                volumeTerms(scale, stage, i, accumulate, nodes);
                positive.store(x[0], endpoints(nodes, dg::toFace(kLast, +1)));
                negative.store(x[0], endpoints(nodes, dg::toFace(kLast, -1)));
                size_t offset = width + 1;
                for (int dim = 0; dim < kLast; ++dim) {
                    size_t const stride = strides[dim];
                    size_t const slot = offset + i % stride;
                    auto const low = endpoints(nodes, dg::toFace(dim, -1));
                    if (point[dim] == 0) {
                        if constexpr (interiorWidth > 0) {
                            negative.store(slot, low);
                        }
                    } else {
                        auto left = positive.template load<V>(slot);
                        addInterface(scale, stage, dim, i - stride, i, left, low, faceData...);
                    }
                    auto high = endpoints(nodes, dg::toFace(dim, +1));
                    if (point[dim] == interior.span(dim) - 1) {
                        if constexpr (interiorWidth > 0) {
                            size_t const first = i - (kInteriorWidth - 1) * stride;
                            addInterface(scale, stage, dim, i, first, high,
                                negative.template load<V>(slot), faceData...);
                        }
                    } else {
                        positive.store(slot, high);
                    }
                    offset += stride;
                }
            });
            // Shift the right states by one across SIMD packs. Reuse their
            // slots for the modal flux, including a copy at the periodic seam.
            if constexpr (interiorWidth > 0) {
                negative.store(width, negative.template load<Type>(0));
            }
            Box<1, int> const faces(width - (interiorWidth == 0));
            forEachSimd<Type>(faces, [&]<typename V>(auto const& x) {
                size_t const j = x[0];
                auto left = positive.template load<V>(j);
                projectFlux(left, negative.template load<V>(j + 1), kLast, faceData...);
                negative.template store<kModeSurface>(j + 1, left);
            });
            if constexpr (interiorWidth > 0) {
                negative.template store<kModeSurface>(0, negative.template load<Type>(width));
            } else {
                // The hierarchy adds both exterior fluxes after the interior sweeps.
                negative.template store<kModeSurface>(0, FaceValues<Type>{});
            }
            forEachSimd<Type>(row, [&]<typename V>(auto const& x) {
                size_t const j = x[0];
                auto const high = negative.template load<V, kModeSurface>(j + 1);
                auto const low = negative.template load<V, kModeSurface>(j);
                for (int field = 0; field < kFieldCount; ++field) {
                    addFluxDifference(
                        scale, stage[field], start + j, kLast, high[field], low[field]);
                }
            });
        });
    }
};
