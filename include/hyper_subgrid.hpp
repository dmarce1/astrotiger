// Advance a DG block with configurable boundaries, limiting and explicit Runge–Kutta stages.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <functional>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <valarray>

#include <hpx/future.hpp>

#include "box.hpp"
#include "checkpoint.hpp"
#include "container_arithmetic.hpp"
#include "dg/dg_m1.hpp"
#include "dg/dg_transforms.hpp"
#include "euler_state.hpp"
#include "face.hpp"
#include "silo_output.hpp"
#include "simd.hpp"
#include "transverse_shocks.hpp"

template <typename V>
inline V minmod(V const& a, V const& b) {
    using std::abs;
    using std::copysign;
    using std::min;
    V const half(0.5f);
    return (copysign(half, a) + copysign(half, b)) * min(abs(a), abs(b));
}

inline constexpr auto kSolverQuadrature = Quadrature::gaussLobatto;

struct PeriodicDomain {
    static constexpr bool physical(int) {
        return false;
    }
};

template <typename Scalar, int dimensionCount, int interiorWidth, int modeCount,
    typename Integrator, template <typename, int> typename StateTemplate,
    Degree degree = Degree::total, typename PressureLimiter = void,
    typename ShockControl = TransverseShocks<dimensionCount>, typename Domain = PeriodicDomain>
struct HyperSubgrid {
    [[no_unique_address]] Domain domain;
    using Type = Scalar;
    using RungeKutta = Integrator;
    template <typename T>
    using State = StateTemplate<T, dimensionCount>;
    static constexpr int kDimensionCount = dimensionCount;
    static constexpr int kInteriorWidth = interiorWidth;
    static constexpr int kModeCount = modeCount;

private:
    static constexpr bool kComponentBasis = requires { typename State<Type>::ComponentBasis; };
    static constexpr bool kHelmholtz = requires { requires State<Type>::kHelmholtz; };
    static constexpr bool kSRHD = requires { requires State<Type>::kSRHD; };
    static constexpr bool kMHD = requires { requires State<Type>::kMHD; };
    static constexpr bool kGray = requires { State<Type>::kMomentOrder; };
    static constexpr bool kSource = requires(Domain d) { d.work; };
    static constexpr bool kPhysical = !std::is_same_v<Domain, PeriodicDomain>;
    static constexpr bool kM1 = requires { requires State<Type>::kM1; };
    static constexpr bool kShockControl = kDimensionCount > 1 &&
        std::is_same_v<State<Type>, EulerStateHLLC<Type, kDimensionCount>>;
    static constexpr Type kZero = Type(0);
    static constexpr Type kOne = Type(1);
    static constexpr Type kTwo = Type(2);
    static constexpr Type kHalf = kOne / kTwo;
    static constexpr int kFieldCount = State<Type>::fieldCount();
    // Carry pressure and sound speed only in the compact Helmholtz face strips.
    static constexpr int kFaceFields = kFieldCount + (kHelmholtz ? 2 : 0);
    static constexpr int kRkStageCount = RungeKutta::stageCount();
    static constexpr int kModeVolume = kModeSize<kDimensionCount, kModeCount, degree>;
    static constexpr int kModeSurface = kModeSize<kDimensionCount - 1, kModeCount, degree>;
    static constexpr int kNodeVolume = kNodeSize<kDimensionCount, kModeCount, kSolverQuadrature>;
    // Even for constant fluid data, RT0 fields have distinct corner values.
    static constexpr int kNodeSurface =
        kModeCount == 1 && !kMHD ? 1 : kNodeSize<kDimensionCount - 1, kModeCount, kSolverQuadrature>;
    using CellBox = Box<kDimensionCount, int>;
    static constexpr CellBox kInterior{kInteriorWidth};
    static constexpr int kInteriorVolume = kInterior.volume();
    static constexpr int kSinglePaddedVolume = kInterior.pad(0, {0, 1}).volume();
    static constexpr RungeKutta kButcherTable{};
    static constexpr int kLowerModes = kDerivativeSize<kDimensionCount, kModeCount, degree>;
    using ModeTable = DgModeTable<Type, kDimensionCount, kModeCount, degree>;
    using Subgrid = State<std::array<std::valarray<Type>, kModeVolume>>;
    using FaceType = Face<kDimensionCount>;

public:
    // A coupled stage can reject an inadmissible material predictor
    // through the same retry path as an inadmissible radiation mean.
    struct InvalidMean : std::runtime_error {
        InvalidMean()
          : std::runtime_error(kHelmholtz ? "Inadmissible Helmholtz cell average" :
                               kSRHD ? "Inadmissible SRHD cell average" :
                               kMHD ? "Inadmissible MHD cell average" :
                               kGray ? "Unrealizable gray radiation cell average" :
                               kM1 ? "Unrealizable M1 cell average" :
                                    "Hydro requires positive cell averages of density, energy and tau") {}
    };

private:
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
        size_t const length = kInterior.span(dim) * stride;
        size_t const pitch = layout.span(dim) * stride;
        size_t const start = layout.flatten({});
        for (int field = 0; field < kFieldCount; ++field) {
            for (int mode = 0; mode < modes; ++mode) {
                int const source = paddedMode(dim, modes, mode);
                auto const& input = np1State_[field][source];
                auto& output = padded[field][mode];
                for (size_t i = 0, j = start; i < kInteriorVolume; i += length, j += pitch) {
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

    struct NoCleaning {};
    [[no_unique_address]] std::conditional_t<kMHD, Type, NoCleaning> cleaningSpeed_{};
    static auto makeTransport() {
        if constexpr (kMHD) {
            using CT = typename State<Type>::template Transport<kInteriorWidth, kModeCount, degree,
                kRkStageCount>;
            return CT(State<Type>::useCT());
        } else {
            struct NoTransport {};
            return NoTransport{};
        }
    }
    [[no_unique_address]] decltype(makeTransport()) ct_ = makeTransport();
    Type cellWidth_;      // Physical width of one cell.
    Subgrid np1State_;    // Current stage or completed step.
    Subgrid nState_;      // Cell modes at the beginning of the step.
    std::array<Subgrid, kRkStageCount>
        stageStates_;    // Time increments for each Runge–Kutta stage.
    std::array<std::valarray<Type>, kDimensionCount>
        position_;    // Cell center coordinates by dimension.

public:
    HyperSubgrid(Type const& xNint = Type(1)) {
        if constexpr (kMHD && kPhysical && kDimensionCount > 1) {
            if (ct_) {
                throw std::invalid_argument("Multidimensional CT requires periodic boundaries");
            }
        }
        cellWidth_ = (xNint / Type(kInteriorWidth));
        np1State_ = createSubgrid(kInteriorVolume);
        nState_ = createSubgrid(kInteriorVolume);
        stageStates_ = makeFilledArray<Subgrid, kRkStageCount>(createSubgrid(kInteriorVolume));
        position_ = makeFilledArray<std::valarray<Type>, kDimensionCount>(
            std::valarray<Type>(kInteriorVolume));
        for (int dim = 0; dim < kDimensionCount; dim++) {
            for (int i = 0; i < kInteriorWidth; i++) {
                auto const slice = storageSlice(kInterior, kInterior.slice(dim, i));
                Type const x = (Type(i) + kHalf) * cellWidth_;
                position_[dim][slice] = x;
            }
        }
    }
    Subgrid createSinglePaddedSubgrid(FaceType face) {
        Subgrid gState = createSubgrid(kSinglePaddedVolume);
        auto bndFuture = boundaryHandle<true>(face)(kModeVolume);
        int const dim = face.dimension();
        bool const high = face.direction() > 0;
        auto const layout = high ? kInterior.pad(dim, {0, 1}) : kInterior.pad(dim, {1, 0});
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
    Subgrid createDoublePaddedSubgrid(int dim) {
        return paddedModes(dim, kModeVolume);
    }

private:
    Subgrid paddedModes(int const dim, int const modes) {
        auto const layout = kInterior.pad(dim, 1);
        Subgrid gState = createSubgrid(layout.volume(), modes);
        auto bndFuture1 = boundaryHandle<true>(FaceType(dim, -1))(modes);
        auto bndFuture2 = boundaryHandle<true>(FaceType(dim, +1))(modes);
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
        std::function<State<Type>(std::array<Type, kDimensionCount> const&)> const& initialState) {
        // Sample inside each cell so a discontinuity on a face cannot bias its mean.
        constexpr auto kInitialRule = Quadrature::gaussLegendre;
        constexpr int kInitialNodes = kNodeSize<kDimensionCount, kModeCount, kInitialRule>;
        Type const halfCellWidth = Type(0.5) * cellWidth_;
        State<std::array<std::valarray<Type>, kInitialNodes>> nodalValues;
        for (auto& field : nodalValues) {
            for (auto& node : field) {
                node.resize(kInteriorVolume);
            }
        }
        for (int node = 0; node < kInitialNodes; node++) {
            auto const quadraturePoint =
                getQuadraturePoint<Type, kDimensionCount, kModeCount, kInitialRule>(node);
            forEachSimd<Type>(kInterior, [&]<typename V>(auto const& point) {
                size_t const i = kInterior.flatten(point);
                auto positions = cell_simd::load<V>(position_, i);
                for (int dim = 0; dim < kDimensionCount; ++dim) {
                    positions[dim] += quadraturePoint[dim] * halfCellWidth;
                }
                // Keep the scalar callback in node-major, row-major order.
                auto const evaluate = [&](auto const& x, size_t cell) {
                    auto const state = initialState(x);
                    for (int field = 0; field < kFieldCount; ++field) {
                        nodalValues[field][node][cell] = state[field];
                    }
                };
                if constexpr (std::experimental::is_simd_v<V>) {
                    for (size_t lane = 0; lane < V::size(); ++lane) {
                        std::array<Type, kDimensionCount> x;
                        for (int dim = 0; dim < kDimensionCount; ++dim) {
                            x[dim] = positions[dim][lane];
                        }
                        evaluate(x, i + lane);
                    }
                } else {
                    evaluate(positions, i);
                }
            });
        }
        for (int field = 0; field < kFieldCount; ++field) {
            forEachSimd<Type>(kInterior, [&]<typename V>(auto const& point) {
                size_t const i = kInterior.flatten(point);
                auto nodes = cell_simd::load<V>(nodalValues[field], i);
                cell_simd::storePrefix(np1State_[field], i,
                    dgAnalyzeInPlace<V, kDimensionCount, kModeCount, kInitialRule, degree>(nodes));
            });
        }
        if constexpr (kMHD) {
            if (ct_) {
                ct_.initialize(cellWidth_, position_, initialState, np1State_);
            }
        }
        enforceRealizability();
        resetStepData(kZero);
    }
    void output(std::string const& base, int cycle, double time, bool restart = false) const {
        visualization::writeSilo<dimensionCount, interiorWidth>(
            base, cycle, time, cellWidth_, np1State_, State<Type>::getFieldNames(), restart);
    }
    void writeCheckpoint(std::string const& filename, int cycle, double time) const {
        std::span<Type const> magnetic;
        if constexpr (kMHD) {
            magnetic = ct_.data();
        }
        checkpoint::transfer<true, dimensionCount, interiorWidth, modeCount, kSolverQuadrature,
            degree>(filename, cellWidth_, np1State_, State<Type>::getFieldNames(), {cycle, time},
            magnetic);
    }
    checkpoint::Step readCheckpoint(
        std::string const& filename, std::optional<double> finalTime = std::nullopt) {
        // Stage into the existing step buffer so a failed read leaves the solution intact.
        std::span<Type> magnetic;
        if constexpr (kMHD) {
            magnetic = ct_.scratch();
        }
        auto const step = checkpoint::transfer<false, dimensionCount, interiorWidth, modeCount,
            kSolverQuadrature, degree>(filename, cellWidth_, nState_, State<Type>::getFieldNames(),
            {}, magnetic);
        if (finalTime && step.time > *finalTime) {
            throw std::invalid_argument("Checkpoint time exceeds requested final time");
        }
        bool const advancing = finalTime && step.time < *finalTime;
        if (advancing) {
            checkpoint::nextCycle(step.cycle);
        }
        if constexpr (kMHD) {
            ct_.loadCheckpoint(nState_, [&] { enforceRealizability(nState_); });
        } else {
            enforceRealizability(nState_);
        }
        if constexpr (requires { nState_.getTau(); }) {
            checkMeans(nState_);
            // Raw file reads can round-trip an unlimited projection. Before
            // resuming, validate the nodes used by the first CFL estimate.
            if (advancing && kModeCount > 1) {
                forEachSimd<Type>(kInterior, [&]<typename V>(auto const& point) {
                    auto const nodes = volumeNodes<V>(readModes<V>(nState_, kInterior.flatten(point)));
                    for (int q = 0; q < kNodeVolume; ++q) {
                        if (!nodeState(nodes, q).sanityCheck()) {
                            throw std::runtime_error("Inadmissible hydro node in " + filename);
                        }
                    }
                });
            }
        }
        np1State_.swap(nState_);
        resetStepData(step.time);
        return step;
    }
    // Public requests for m modes always return the first m volume modes.
    auto getBoundaryHandle(FaceType const face) const {
        return boundaryHandle<false>(face);
    }

private:
    void resetStepData(double time) {
        if constexpr (kSource) {
            domain.time = time;
            domain.work = kZero;
        }
        if constexpr (kMHD) {
            cleaningSpeed_ = kZero;
        }
    }

    template <bool forPadding>
    auto boundaryHandle(FaceType const face) const {
        // Construct on demand so copies and moves always fetch their own boundary data.
        return [this, face](int const modes = kModeVolume) {
            if constexpr (!forPadding) {
                if (modes < 0 || modes > kModeVolume) {
                    throw std::out_of_range("Invalid boundary mode count");
                }
            }
            return hpx::async([this, face, modes]() {
                auto const dim = face.dimension();
                bool const physical = forPadding && domain.physical(dim);
                auto const sourceFace = forPadding && !physical ? face.flip() : face;
                auto const edge =
                    kInterior.slice(dim, sourceFace.direction() < 0 ? 0 : kInteriorWidth - 1);
                auto const slice = storageSlice(kInterior, edge);
                Subgrid bndState = createSubgrid(edge.volume(), modes);
                for (int field = 0; field < kFieldCount; field++) {
                    for (int mode = 0; mode < modes; mode++) {
                        int const source = forPadding ? paddedMode(dim, modes, mode) : mode;
                        bndState[field][mode] = np1State_[field][source][slice];
                    }
                }
                if constexpr (kPhysical) {
                    if (physical) {
                        auto const powers = [=](int mode) {
                            int index = paddedMode(dim, modes, mode);
                            if constexpr (degree == Degree::total) {
                                return dg_detail::gradedPowers<kDimensionCount, kModeCount>[index];
                            } else {
                                std::array<int, kDimensionCount> p;
                                for (int d = kDimensionCount - 1; d >= 0; --d) {
                                    p[d] = index % kModeCount;
                                    index /= kModeCount;
                                }
                                return p;
                            }
                        };
                        int const side = face.direction();
                        if constexpr (requires { domain.ghost(bndState, dim, side, cellWidth_,
                                                   modes, powers); }) {
                            domain.ghost(bndState, dim, side, cellWidth_, modes, powers);
                        } else {
                            domain.ghost(bndState, dim, side, cellWidth_, modes);
                        }
                    }
                }
                return bndState;
            });
        };
    }

    Type estimateTimeStep() {
        using std::abs;
        using std::max;
        if constexpr (kGray) {
            // All directions use the unit light-speed bound.
            return cellWidth_ * kButcherTable.cfl() / Type((2 * kModeCount - 1) * kDimensionCount);
        }
        std::array<Type, kDimensionCount> maximum{};
        forEachSimd<Type>(kInterior, [&]<typename V>(auto const& point) {
            size_t const i = kInterior.flatten(point);
            auto const nodes = solutionNodes<V>(i);
            constexpr int kSpeedNodes = kModeCount == 1 && !kMHD ? 1 : kNodeVolume;
            std::array<V, kDimensionCount> speeds{};
            for (int node = 0; node < kSpeedNodes; ++node) {
                auto const state = nodeState(nodes, node);
                auto const accumulate = [&](auto const &...gas) {
                    for (int dim = 0; dim < kDimensionCount; ++dim) {
                        auto const waves = state.eigenvalues(dim, gas...);
                        speeds[dim] = max(speeds[dim], max(abs(waves.lower()), abs(waves.upper())));
                    }
                };
                if constexpr (kSRHD || kHelmholtz) {
                    accumulate(state.primitive());
                } else if constexpr (kMHD) {
                    accumulate(state.getPressure());
                } else {
                    accumulate();
                }
            }
            for (int dim = 0; dim < kDimensionCount; ++dim) {
                V const speed = speeds[dim];
                if constexpr (std::experimental::is_simd_v<V>) {
                    maximum[dim] = std::max(maximum[dim], hmax(speed));
                } else {
                    maximum[dim] = std::max(maximum[dim], speed);
                }
            }
        });
        if constexpr (kMHD) {
            if (!ct_) {
                // One GLM speed throughout the step, including all RK retries.
                // The two cleaning waves travel in every coordinate direction.
                cleaningSpeed_ = *std::max_element(maximum.begin(), maximum.end());
                // Budget for the explicit relaxation as well as transport. With
                // just the transport CFL a grid-scale psi oscillation can grow.
                Type const rate =
                    Type((2 * kModeCount - 1) * kDimensionCount) + State<Type>::kDamping;
                return cellWidth_ * kButcherTable.cfl() / (rate * cleaningSpeed_);
            }
        }
        Type sum = kZero;
        for (Type const speed : maximum) {
            sum += speed;
        }
        return cellWidth_ * kButcherTable.cfl() / (Type(2 * kModeCount - 1) * sum);
    }
public:
    Type beginStep() {
        nState_ = np1State_;
        if constexpr (kMHD) {
            ct_.save();
        }
        return estimateTimeStep();
    }
    Subgrid const& state() const {
        return np1State_;
    }
    auto magneticNodes(int cell) const requires(kMHD) {
        auto const nodes = solutionNodes<Type>(cell);
        std::array<std::array<Type, kNodeVolume>, kDimensionCount> result;
        for (int d = 0; d < kDimensionCount; ++d) {
            result[d] = nodes[5 + d];
        }
        return result;
    }
    // Maximum absolute Legendre coefficient of the physical divergence.
    Type maxMagneticDivergence() const requires(kMHD) {
        if (ct_) {
            return ct_.maxDivergence(cellWidth_);
        }
        Type result = 0;
        for (int c = 0; c < kInteriorVolume; ++c) {
            std::array<Type, kSquareSize<kDimensionCount, kModeCount>> div{};
            for (int m = 0; m < kModeVolume; ++m) {
                int t = m;
                if constexpr (degree == Degree::total) {
                    t = 0;
                    for (int p : dg_detail::gradedPowers<kDimensionCount, kModeCount>[m]) {
                        t = t * kModeCount + p;
                    }
                }
                for (int d = 0; d < kDimensionCount; ++d) {
                    int const s = ipow(kModeCount, kDimensionCount - 1 - d);
                    int const k = t / s % kModeCount;
                    for (int l = k - 1; l >= 0; l -= 2) {
                        div[t - (k - l) * s] += (2 * l + 1) * np1State_[5 + d][m][c];
                    }
                }
            }
            for (Type x : div) {
                result = std::max(result, std::abs(x));
            }
        }
        return kTwo * result / cellWidth_;
    }
    // A coupled integrator can solve its local source between forming the
    // stage state and evaluating transport.
    Subgrid& prepareStage(int stageIndex) {
        combineStages(stageIndex, [stageIndex](int j) { return kButcherTable.a(stageIndex, j); });
        return np1State_;
    }
    // Forward any uniform face data (e.g. optical depth) to the state's Riemann solver.
    Subgrid& stageDerivative(Type const& timeStepSize, int stageIndex, auto const&... faceData) {
        return stageDerivativeWithScaling(timeStepSize, stageIndex, [](auto, auto) {}, faceData...);
    }
    // A source cached before limiting must follow the same higher-mode
    // rescaling as the state, including any fallback to the mean.
    Subgrid& stageDerivativeWithScaling(Type const& timeStepSize, int stageIndex,
        auto const& onScale, auto const&... faceData) {
        enforceRealizability(np1State_, onScale);
        if constexpr (kMHD) {
            ct_.start(stageIndex);
        }
        computeTimeDerivative(timeStepSize, stageStates_[stageIndex], false, faceData...);
        return stageStates_[stageIndex];
    }
    template <bool useLimiter = true>
    Subgrid& subStep(Type const& timeStepSize, int stageIndex, auto const&... faceData) {
        prepareStage(stageIndex);
        if constexpr (useLimiter) {
            // This stage's increment is still free for the limiter's directional sums.
            limit(stageStates_[stageIndex]);
        } else if constexpr (requires { np1State_.getTau(); }) {
            checkMeans(np1State_);
        }
        return stageDerivative(timeStepSize, stageIndex, faceData...);
    }
    template <bool useLimiter = true>
    Subgrid& endStep(auto const&... finish) {
        combineStages(kRkStageCount, [](int j) { return kButcherTable.b(j); });
        (finish(np1State_), ...);
        if constexpr (useLimiter) {
            limit(stageStates_.back());
        }
        if constexpr (requires { np1State_.getTau(); }) {
            if constexpr (!useLimiter) {
                checkMeans(np1State_);
            }
            synchronizeTau(stageStates_.back());
        }
        enforceRealizability();
        if constexpr (kMHD) {
            cleaningSpeed_ = kZero;
        }
        return np1State_;
    }
    void applyLimiter() {
        if constexpr (kModeVolume > 1) {
            auto scratch = createSubgrid(kInteriorVolume);
            limit(scratch);
            enforceRealizability();
        } else {
            checkMeans(np1State_);
        }
    }

    // Physical constraints apply even when smooth transport bypasses slope limiting.
    void enforceRealizability() {
        enforceRealizability(np1State_);
    }

    // beginStep() saved a common start state for every participating grid.
    // A bad mean cannot be repaired by shrinking nonconstant modes.
    Type advanceRadiation(Type time, Type dt, auto const &attempt, auto *...coupled) {
        auto const restore = [&] {
            np1State_ = nState_;
            (coupled->prepareStage(0), ...);
        };
        while (time + dt > time) {
            try {
                attempt(dt);
                return dt;
            } catch (InvalidMean const &) {
                restore();
                dt *= kHalf;
            } catch (...) {
                restore();
                throw;
            }
        }
        throw std::runtime_error("Radiation time step stalled");
    }

    // Adding the rounded remainder can miss the requested checkpoint time by one ulp.
    static Type stepEndTime(Type time, Type dt, Type finalTime) {
        return dt == finalTime - time ? finalTime : time + dt;
    }

    // Stage zero rebuilds the state from the snapshot saved by beginStep().
    template <bool useLimiter = true>
    Type advanceHydro(Type time, Type finalTime) {
        Type dt = std::min(beginStep(), finalTime - time);
        Type savedTime = time;
        if constexpr (kSource) {
            savedTime = domain.time;
        }
        auto const restore = [&] {
            np1State_ = nState_;
            if constexpr (kSource) {
                domain.time = savedTime;
            }
            if constexpr (kMHD) {
                ct_.restore();
                cleaningSpeed_ = kZero;
            }
        };
        while (time + dt > time) {
            int stage = 0;
            Type work = kZero;
            try {
                for (; stage < kRkStageCount; ++stage) {
                    if constexpr (kSource) {
                        domain.time = stepEndTime(time, kButcherTable.c(stage) * dt, finalTime);
                    }
                    auto& increment = subStep<useLimiter>(dt, stage);
                    if constexpr (kSource) {
                        work += kButcherTable.b(stage) * domain.addSource(increment, np1State_, dt);
                    }
                }
                if constexpr (kSource) {
                    domain.time = stepEndTime(time, dt, finalTime);
                }
                endStep<useLimiter>();
                if constexpr (kSource) {
                    domain.work += work;
                }
                return dt;
            } catch (InvalidMean const &) {
                if (stage == 0) {
                    restore();
                    throw;
                }
                dt *= kHalf;
            } catch (...) {
                restore();
                throw;
            }
        }
        restore();
        throw std::runtime_error("Hydro time step stalled");
    }

private:
    template <typename V>
    using Modes = State<std::array<V, kModeVolume>>;

    template <typename V>
    static auto readModes(Subgrid const& grid, size_t i) {
        return [&grid, i](int field) { return cell_simd::load<V>(grid[field], i); };
    }

    template <typename V, size_t count, size_t fields>
    static State<V> nodeState(
        std::array<std::array<V, count>, fields> const& nodes, int node) {
        State<V> state;
        for (int field = 0; field < kFieldCount; ++field) {
            state[field] = nodes[field][node];
        }
        return state;
    }

    template <typename V>
    static auto volumeNodes(auto const &read, bool staggered = false) {
        std::array<std::array<V, kNodeVolume>, kFieldCount> nodes;
        for (int field = 0; field < kFieldCount; ++field) {
            if constexpr (kMHD) {
                if (staggered && field >= 5 && field < 5 + kDimensionCount) {
                    nodes[field].fill(V(kZero));
                    continue;
                }
            }
            if constexpr (kModeCount == 1) {
                nodes[field].fill(read(field)[0]);
            } else {
                DgKernels<V, kDimensionCount, kModeCount, kSolverQuadrature, degree>::synthesize(
                    read(field), nodes[field]);
            }
        }
        return nodes;
    }

    template <typename V>
    auto solutionNodes(size_t i) const {
        auto nodes = volumeNodes<V>(readModes<V>(np1State_, i), ctField(5));
        if constexpr (kMHD) {
            if (ct_) {
                ct_.template nodes<V>(i, nodes);
            }
        }
        return nodes;
    }

    void combineStages(int count, auto weight) {
        if constexpr (kMHD) {
            if (ct_) {
                ct_.combine(count, weight, np1State_);
            }
        }
        for (int field = 0; field < kFieldCount; ++field) {
            if (ctField(field)) {
                continue;
            }
            for (int mode = 0; mode < kModeVolume; ++mode) {
                forEachSimd<Type>(kInterior, [&]<typename V>(auto const& point) {
                    size_t const i = kInterior.flatten(point);
                    auto value = cell_simd::load<V>(nState_[field][mode], i);
                    for (int j = 0; j < count; ++j) {
                        value += weight(j) * cell_simd::load<V>(stageStates_[j][field][mode], i);
                    }
                    cell_simd::store(np1State_[field][mode], i, value);
                });
            }
        }
    }

    static void checkMeans(Subgrid const& grid) {
        if constexpr (requires { grid.getTau(); }) {
            forEachSimd<Type>(kInterior, [&]<typename V>(auto const &point) {
                size_t const i = kInterior.flatten(point);
                State<V> mean;
                mean.setDensity(cell_simd::load<V>(grid.getDensity()[0], i));
                mean.setEnergy(cell_simd::load<V>(grid.getEnergy()[0], i));
                mean.setTau(cell_simd::load<V>(grid.getTau()[0], i));
                if (!mean.sanityCheck()) {
                    throw InvalidMean();
                }
                if constexpr (requires { PressureLimiter::checkMean(mean); }) {
                    for (int d = 0; d < kDimensionCount; ++d) {
                        mean[d] = cell_simd::load<V>(grid[d][0], i);
                    }
                    PressureLimiter::checkMean(mean);
                }
            });
        } else if constexpr (kM1 || kComponentBasis) {
            forEachSimd<Type>(kInterior, [&]<typename V>(auto const& point) {
                checkedMean<V>(grid, kInterior.flatten(point));
            });
        }
    }

    template <typename V>
    static State<V> checkedMean(Subgrid const &grid, size_t i) {
        State<V> mean;
        for (int f = 0; f < kFieldCount; ++f) {
            mean[f] = cell_simd::load<V>(grid[f][0], i);
        }
        if (!mean.sanityCheck()) {
            throw InvalidMean();
        }
        return mean;
    }

    bool ctField(int f) const {
        if constexpr (kMHD) {
            return ct_ && f >= 5 && f < 5 + kDimensionCount;
        }
        return false;
    }

    // Independent cell rescalings of the face field would destroy normal
    // continuity. Check the actual RT field at flux nodes and scale only
    // fluid and out-of-plane modes, leaving that field fixed. A failed
    // mean anchor uses the same step rejection as an inadmissible mean.
    void limitCtNodes(Subgrid &grid, auto const &...onScale) const requires(kMHD) {
        forEachSimd<Type>(kInterior, [&]<typename V>(auto const &point) {
            using std::experimental::all_of;
            using std::min;
            size_t const i = kInterior.flatten(point);
            auto const mean = checkedMean<V>(grid, i);
            auto nodes = volumeNodes<V>(readModes<V>(grid, i), true);
            ct_.template nodes<V>(i, nodes);
            V theta(kOne);
            for (int q = 0; q < kNodeVolume; ++q) {
                auto const state = nodeState(nodes, q);
                if (!all_of(state.interior(mean))) {
                    auto anchor = mean;
                    for (int d = 0; d < kDimensionCount; ++d) {
                        anchor[5 + d] = state[5 + d];
                    }
                    if (!anchor.sanityCheck()) {
                        throw InvalidMean();
                    }
                    theta = min(theta, findPositivityPreservingTheta(anchor, state));
                }
            }
            if (!all_of(theta == V(kOne))) {
                (onScale(i, theta), ...);
                for (int f = 0; f < kFieldCount; ++f) {
                    if (!ctField(f)) {
                        for (int m = 1; m < kModeVolume; ++m) {
                            auto &row = grid[f][m];
                            cell_simd::store(row, i, theta * cell_simd::load<V>(row, i));
                        }
                    }
                }
            }
        });
    }

    void enforceRealizability(Subgrid &grid, auto const &...onScale) const {
        if constexpr (kMHD && kDimensionCount > 1) {
            if (ct_) {
                limitCtNodes(grid, onScale...);
                return;
            }
        }
        if constexpr (kM1) {
            limitRadiation(grid, onScale...);
        } else if constexpr (kHelmholtz) {
            // A successful mean inversion does not guarantee that every Lobatto
            // state lies on the table. Keep the mean alone in failing cells.
            forEachSimd<Type>(kInterior, [&]<typename V>(auto const &point) {
                size_t const i = kInterior.flatten(point);
                checkedMean<V>(grid, i);
                if constexpr (kModeVolume > 1) {
                    scaleAndCheckNodes(grid, i, V(kOne), onScale...);
                }
            });
        } else if constexpr (kComponentBasis) {
            limitAdmissibleModes(grid, onScale...);
        }
    }

    // Matched Bernstein controls bound the entire polynomial. Use a common
    // factor for all fields of a state with a convex admissible set.
    static void limitAdmissibleModes(Subgrid &grid, auto const&... onScale) {
        forEachSimd<Type>(kInterior, [&]<typename V>(auto const &point) {
            using std::min;
            using std::experimental::all_of;
            size_t const i = kInterior.flatten(point);
            auto const mean = checkedMean<V>(grid, i);
            if constexpr (kModeVolume > 1) {
                V theta(kOne);
                bool interior = true;
                dg_detail::visitValues<V, kDimensionCount, kModeCount, degree,
                    dg_detail::Basis<kModeCount>::bernstein, kFieldCount>(
                    [&](int f, int m) {
                        return m == 0 ? mean[f] : cell_simd::load<V>(grid[f][m], i);
                    },
                    [&](auto const &slice) {
                        State<V> control;
                        for (int f = 0; f < kFieldCount; ++f) {
                            control[f] = slice[f][0];
                        }
                        if (!all_of(control.interior(mean))) {
                            interior = false;
                            theta = min(theta, findPositivityPreservingTheta(mean, control));
                        }
                    });
                if (!interior) {
                    scaleAndCheckNodes(grid, i, theta, onScale...);
                }
            }
        });
    }

    // The M1 cone is convex. Compare energy and the full flux vector at
    // matching Bernstein indices, then use one factor for every field.
    static void limitRadiation(Subgrid &grid, auto const&... onScale) {
        forEachSimd<Type>(kInterior, [&]<typename V>(auto const &point) {
            using std::experimental::all_of;
            using std::experimental::where;
            size_t const i = kInterior.flatten(point);
            auto const mean = checkedMean<V>(grid, i);
            if constexpr (kModeVolume > 1) {
                auto const read = [&](int f, int m) {
                    return m == 0 ? mean[f] : cell_simd::load<V>(grid[f][m], i);
                };
                auto const bound = dgM1MinimumTheta<V, kDimensionCount, kModeCount, degree>(read);
                if (bound.interior) {
                    return;
                }
                // Recheck scaled M1 controls near a beam.
                V theta = bound.theta;
                if (!all_of(theta == V(kOne))) {
                    V const factor = theta;
                    dg_detail::m1Controls<V, kDimensionCount, kModeCount, degree>(
                        [&](int f, int m) { return m == 0 ? mean[f] : factor * read(f, m); },
                        [&](auto const &control) {
                            where(!control.realizable(), theta) = V(kZero);
                        });
                }
                scaleAndCheckNodes(grid, i, theta, onScale...);
            }
        });
    }

    // The two transforms can round in different directions near the cone.
    // Retain just the mean in lanes that still fail at a flux node.
    template <typename V>
    static void scaleAndCheckNodes(Subgrid &grid, size_t i, V theta, auto const&... onScale) {
        using std::experimental::all_of;
        using std::experimental::where;
        auto const scaled = [&](int field) {
            auto modes = cell_simd::load<V>(grid[field], i);
            for (int m = 1; m < kModeVolume; ++m) {
                modes[m] *= theta;
            }
            return modes;
        };
        auto const nodes = volumeNodes<V>(scaled);
        for (int q = 0; q < kNodeVolume; ++q) {
            where(!nodeState(nodes, q).realizable(), theta) = V(kZero);
        }
        if (all_of(theta == V(kOne))) {
            return;
        }
        (onScale(i, theta), ...);
        for (auto &field : grid) {
            for (int m = 1; m < kModeVolume; ++m) {
                cell_simd::store(field[m], i, theta * cell_simd::load<V>(field[m], i));
            }
        }
    }

    template <typename V, size_t count>
    static V bernsteinMinimum(std::array<V, count> const &modes) {
        auto const input = std::span(modes).template first<kModeVolume>();
        return dgBernsteinMinimum<V, kDimensionCount, kModeCount, degree>(input);
    }

    // A three-point maximum along each axis includes all 3^D neighbors.
    // At physical faces use only the in-domain energies.
    // The last stage is spent, so its mean rows can hold the intermediate maxima.
    void synchronizeTau(Subgrid& scratch) {
        auto const* energy = &np1State_.getEnergy()[0];
        for (int d = 0; d < kDimensionCount; ++d) {
            auto& maximum = scratch[d % 2][0];
            int const stride = kInterior.strides()[d];
            int const span = kInteriorWidth * stride;
            int const wrap = domain.physical(d) ? stride : span;
            for (int i = 0; i < kInteriorVolume; ++i) {
                int const offset = i % span;
                int const lo = i - stride + (offset < stride ? wrap : 0);
                int const hi = i + stride - (offset >= span - stride ? wrap : 0);
                maximum[i] = std::max((*energy)[i], std::max((*energy)[lo], (*energy)[hi]));
            }
            energy = &maximum;
        }
        forEachSimd<Type>(kInterior, [&]<typename V>(auto const& point) {
            using std::experimental::where;
            size_t const i = kInterior.flatten(point);
            auto const maximum = cell_simd::load<V>(*energy, i);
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
            if constexpr (kModeVolume > 1) {
                // Projection can make tau negative at a pressure-recovery node
                // even when smooth transport bypasses slope limiting.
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

    void limit(Subgrid& alpha) {
        // Componentwise limiters check means afterwards in limitAdmissibleModes.
        if constexpr (!kComponentBasis) {
            checkMeans(np1State_);
        }
        if constexpr (kModeVolume > 1) {
            for (auto& field : alpha) {
                for (int mode = 1; mode < kModeVolume; ++mode) {
                    field[mode] = kZero;
                }
            }
            // Keep all neighbors unchanged until every direction has contributed.
            for (int dim = 0; dim < kDimensionCount; ++dim) {
                auto const padded = paddedModes(dim, kLowerModes);
                auto const layout = kInterior.pad(dim, 1);
                size_t const stride = layout.strides()[dim];
                forEachSimd<Type>(kInterior, [&]<typename V>(auto const& point) {
                    limitDirection<V>(alpha, padded, dim, kInterior.flatten(point),
                        layout.flatten(point), stride);
                });
            }
            forEachSimd<Type>(kInterior, [&]<typename V>(auto const& point) {
                size_t const i = kInterior.flatten(point);
                Modes<V> modes;
                State<V> mean;
                for (int field = 0; field < kFieldCount; ++field) {
                    modes[field] = cell_simd::load<V>(np1State_[field], i);
                    mean[field] = modes[field][0];
                    for (int mode = 1; mode < kModeVolume; ++mode) {
                        modes[field][mode] *= cell_simd::load<V>(alpha[field][mode], i) /
                            Type(ModeTable::directionCount[mode]);
                    }
                }
                V theta(kOne);
                if constexpr (requires { modes.getTau(); }) {
                    State<V> lower;
                    lower.setDensity(bernsteinMinimum(modes.getDensity()));
                    lower.setEnergy(bernsteinMinimum(modes.getEnergy()));
                    lower.setTau(bernsteinMinimum(modes.getTau()));
                    theta = findPositivityPreservingTheta(mean, lower);
                    if constexpr (!std::is_void_v<PressureLimiter>) {
                        theta = PressureLimiter::limit(mean, modes, theta);
                    }
                }
                for (int field = 0; field < kFieldCount; ++field) {
                    for (int mode = 1; mode < kModeVolume; ++mode) {
                        cell_simd::store(np1State_[field][mode], i, modes[field][mode] * theta);
                    }
                }
            });
            if constexpr (kMHD) {
                if (ct_) {
                    ct_.limit(np1State_);
                }
            }
        }
    }

    template <typename V>
    void limitDirection(Subgrid& alpha, Subgrid const& padded, int dim, size_t i, size_t center,
        size_t stride) const {
        using std::max;
        using std::experimental::where;
        auto const system = [&] {
            if constexpr (kComponentBasis) {
                return typename State<V>::ComponentBasis{};
            } else {
                State<V> mean;
                for (int field = 0; field < kFieldCount; ++field) {
                    mean[field] = cell_simd::load<V>(np1State_[field][0], i);
                }
                return mean.eigenSystem(dim);
            }
        }();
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
    using FaceValues = std::array<std::array<V, kNodeSurface>, kFaceFields>;

    // Use the unused stage mean row for pressure unless adding to a live residual.
    void detectShocks(ShockControl &shocks, Subgrid &stage, bool accumulate) const {
        std::valarray<Type> scratch(accumulate ? kInteriorVolume : 0);
        auto& pressure = accumulate ? scratch : stage[0][0];
        forEachSimd<Type>(kInterior, [&]<typename V>(auto const& point) {
            size_t const i = kInterior.flatten(point);
            State<V> mean;
            for (int f = 0; f < kFieldCount; ++f) {
                mean[f] = cell_simd::load<V>(np1State_[f][0], i);
            }
            cell_simd::store(pressure, i, mean.getPressure());
        });
        auto const &density = np1State_.getDensity()[0];
        auto const velocity = [&](size_t i, int d) { return np1State_[d][0][i] / density[i]; };
        auto const sound = [&](size_t i) {
            return std::sqrt(State<Type>::kGamma * pressure[i] / density[i]);
        };
        if constexpr (kPhysical) {
            unsigned mask = 0;
            for (int d = 0; d < kDimensionCount; ++d) {
                mask |= unsigned(domain.physical(d)) << d;
            }
            shocks.detect(kInteriorWidth, kInteriorVolume, pressure, velocity, sound, mask);
        } else {
            shocks.detect(kInteriorWidth, kInteriorVolume, pressure, velocity, sound);
        }
    }

    template <typename V>
    void projectInterface(FaceValues<V>& left, FaceValues<V> const& right, int dim,
        ShockControl const &shocks, size_t leftCell, auto const &...faceData) {
        if constexpr (kShockControl) {
            projectFlux(left, right, dim, leftCell, shocks.template face<V>(leftCell, dim));
        } else if constexpr (kMHD) {
            projectFlux(left, right, dim, leftCell, cleaningSpeed_);
        } else {
            projectFlux(left, right, dim, leftCell, faceData...);
        }
    }

    // Replace the left state with the modal flux shared by both neighbors.
    template <typename V>
    void projectFlux(
        FaceValues<V> &left, FaceValues<V> const &right, int dim, size_t leftCell,
        auto const &...faceData) {
        for (int node = 0; node < kNodeSurface; ++node) {
            if constexpr (kGray) {
                // The strips already contain F_L + U_L and F_R - U_R.
                for (int f = 0; f < kFieldCount; ++f) {
                    left[f][node] = kHalf * (left[f][node] + right[f][node]);
                }
            } else {
                auto const f = [&] {
                    if constexpr (kHelmholtz) {
                        auto const gas = [node](auto const &side) {
                            return typename State<V>::Closure{
                                side[kFieldCount][node], side[kFieldCount + 1][node]};
                        };
                        return solveRiemannProblem(nodeState(left, node), nodeState(right, node),
                            dim, gas(left), gas(right));
                    } else {
                        return solveRiemannProblem(
                            nodeState(left, node), nodeState(right, node), dim, faceData...);
                    }
                }();
                for (int field = 0; field < kFieldCount; ++field) {
                    left[field][node] = f[field];
                }
            }
        }
        if constexpr (kMHD && kDimensionCount > 1) {
            if (ct_) {
                for (int j = 0; j < kDimensionCount; ++j) {
                    if (j != dim) {
                        ct_.face(leftCell, dim, j, left[5 + j]);
                    }
                }
            }
        }
        if constexpr (kModeCount > 1 || (kMHD && kDimensionCount > 1)) {
            for (int f = 0; f < kFieldCount; ++f) {
                if (ctField(f)) {
                    continue;
                }
                dgAnalyzeInPlace<V, kDimensionCount - 1, kModeCount, kSolverQuadrature, degree>(
                    left[f]);
            }
        }
    }

    // Project the prescribed or reflected flux with the interior face rule.
    // Each physical face has its own flux, even on the same grid row.
    void projectBoundary(FaceValues<Type>& face, size_t cell, int dim, int side) const {
        static_assert(kDimensionCount == 1 || kDimensionCount == 2);
        for (int q = 0; q < kNodeSurface; ++q) {
            auto const flux = [&] {
                auto const inside = nodeState(face, q);
                if constexpr (kDimensionCount == 1) {
                    return domain.flux(inside, cleaningSpeed_);
                } else {
                    Type const xi = kModeCount == 1 ? kZero :
                        getQuadraturePoint<Type, 1, kModeCount, kSolverQuadrature>(q)[0];
                    std::array<Type, 2> x;
                    x[dim] = position_[dim][cell] + side * kHalf * cellWidth_;
                    x[1 - dim] = position_[1 - dim][cell] + xi * kHalf * cellWidth_;
                    return domain.flux(inside, x, dim, side);
                }
            }();
            for (int f = 0; f < kFieldCount; ++f) {
                face[f][q] = flux[f];
            }
        }
        if constexpr (kModeCount > 1) {
            for (auto& field : face) {
                dgAnalyzeInPlace<Type, kDimensionCount - 1, kModeCount, kSolverQuadrature, degree>(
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
    void volumeTerms(Type scale, Subgrid& stage, size_t i, bool accumulate,
        std::array<std::array<V, kNodeVolume>, kFieldCount> const &nodes, auto const &closures) {
        std::array<std::array<V, kModeVolume>, kFieldCount> increment{};
        if (accumulate) {
            for (int field = 0; field < kFieldCount; ++field) {
                increment[field] = cell_simd::load<V>(stage[field], i);
            }
        }
        if constexpr (kMHD && kDimensionCount > 1 && kModeCount == 1) {
            if (ct_) {
                for (int d = 0; d < kDimensionCount; ++d) {
                    for (int j = d + 1; j < kDimensionCount; ++j) {
                        std::array<V, kNodeVolume> flux;
                        for (int q = 0; q < kNodeVolume; ++q) {
                            flux[q] = nodeState(nodes, q).flux(d, kZero)[5 + j];
                        }
                        ct_.volume(i, d, j, flux);
                    }
                }
            }
        }
        if constexpr (kModeCount > 1) {
            // Reuse the nonlinear SRHD pressure solve across all directions.
            std::array<V, kSRHD ? kNodeVolume : 0> pressure;
            if constexpr (kSRHD) {
                for (int q = 0; q < kNodeVolume; ++q) {
                    pressure[q] = nodeState(nodes, q).getPressure();
                }
            }
#pragma GCC unroll 3
            for (int dim = 0; dim < kDimensionCount; ++dim) {
                State<std::array<V, kNodeVolume>> flux;
                for (int node = 0; node < kNodeVolume; ++node) {
                    auto const state = nodeState(nodes, node);
                    auto const f = [&] {
                        if constexpr (kSRHD) {
                            return state.flux(dim, pressure[node]);
                        } else if constexpr (kGray || kHelmholtz) {
                            return state.flux(dim, closures[node]);
                        } else if constexpr (kMHD) {
                            return state.flux(dim, cleaningSpeed_);
                        } else {
                            return state.flux(dim);
                        }
                    }();
                    for (int field = 0; field < kFieldCount; ++field) {
                        flux[field][node] = f[field];
                    }
                }
                if constexpr (kMHD && kDimensionCount > 1) {
                    if (ct_) {
                        for (int j = dim + 1; j < kDimensionCount; ++j) {
                            ct_.volume(i, dim, j, flux[5 + j]);
                        }
                    }
                }
                for (int field = 0; field < kFieldCount; ++field) {
                    if (ctField(field)) {
                        continue;
                    }
                    auto const& delta = dgAnalyzeDerivativeInPlace<V, kDimensionCount, kModeCount,
                        kSolverQuadrature, degree>(dim, flux[field]);
                    for (int low = 0; low < kLowerModes; ++low) {
                        increment[field][ModeTable::pairs[dim][low].high] += scale * delta[low];
                    }
                }
            }
        }
        if constexpr (kMHD) {
            // Linear GLM relaxation acts diagonally on the modes. Incorporate
            // it in each stage so rejected steps also roll back the damping.
            constexpr int psi = State<Type>::kPsi;
            Type const damping = kHalf * scale * cleaningSpeed_ * State<Type>::kDamping;
            for (int m = 0; m < kModeVolume; ++m) {
                increment[psi][m] -= damping * cell_simd::load<V>(np1State_[psi][m], i);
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
        static constexpr int kSlots = [] {
            int count = kInteriorWidth + 1;
            for (int d = 0; d < kLast; ++d) {
                count += kInterior.strides()[d];
            }
            return count;
        }();
        std::valarray<Type> data = std::valarray<Type>(kFaceFields * kNodeSurface * kSlots);

        template <typename V, int count = kNodeSurface>
        auto load(size_t index) const {
            std::array<std::array<V, count>, kFaceFields> result;
            for (int field = 0; field < kFaceFields; ++field) {
                for (int q = 0; q < count; ++q) {
                    result[field][q] =
                        cell_simd::load<V>(data, index + (field * kNodeSurface + q) * kSlots);
                }
            }
            return result;
        }

        template <int count = kNodeSurface, typename V>
        void store(size_t index, FaceValues<V> const& face) {
            for (int field = 0; field < kFaceFields; ++field) {
                for (int q = 0; q < count; ++q) {
                    cell_simd::store(
                        data, index + (field * kNodeSurface + q) * kSlots, face[field][q]);
                }
            }
        }
    };

    template <typename V>
    static FaceValues<V> endpoints(
        std::array<std::array<V, kNodeVolume>, kFieldCount> const& nodes, dg::Face face,
        auto const& closures, auto const&... faceData) {
        FaceValues<V> result;
        for (int j = 0; j < kNodeSurface; ++j) {
            int const q = dgLobattoFaceIndex<kDimensionCount, kModeCount>(face, j);
            if constexpr (kGray) {
                auto const split = nodeState(nodes, q).splitFlux(dg::face2axis(face),
                    dg::face2sign(face), closures[kModeCount == 1 ? 0 : q], faceData...);
                for (int f = 0; f < kFieldCount; ++f) {
                    result[f][j] = split[f];
                }
            } else {
                for (int field = 0; field < kFieldCount; ++field) {
                    result[field][j] = nodes[field][q];
                }
                if constexpr (kHelmholtz) {
                    auto const &gas = closures[kModeCount == 1 ? 0 : q];
                    result[kFieldCount][j] = gas.pressure;
                    result[kFieldCount + 1][j] = gas.sound;
                }
            }
        }
        return result;
    }

    template <typename V>
    void addInterface(Type scale, Subgrid& stage, int dim, size_t leftCell, size_t rightCell,
        FaceValues<V>& left, FaceValues<V> const& right,
        ShockControl const &shocks, auto const&... faceData) {
        projectInterface(left, right, dim, shocks, leftCell, faceData...);
        for (int field = 0; field < kFieldCount; ++field) {
            if (ctField(field)) {
                continue;
            }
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
        if constexpr (kMHD) {
            // Direct residual evaluations can bypass beginStep().
            if (ct_) {
                ct_.clear();
            } else if (cleaningSpeed_ == kZero) {
                estimateTimeStep();
            }
        }
        Type const scale = kTwo * timeStepSize / cellWidth_;
        constexpr auto kStrides = kInterior.strides();
        ShockControl shocks;
        if constexpr (kShockControl) {
            detectShocks(shocks, stage, accumulate);
        }
        FaceStrip positive, negative;
        constexpr Box<1, int> kRow(kInteriorWidth);
        Box<1, int> const interfaces(kInteriorWidth - int(domain.physical(kLast)));
        forEach(kInterior.slice(kLast, 0), [&](auto const& point) {
            size_t const start = kInterior.flatten(point);
            forEachSimd<Type>(kRow, [&]<typename V>(auto const& x) {
                size_t const i = start + x[0];
                auto const nodes = solutionNodes<V>(i);
                // Lobatto endpoints are volume nodes. Keep one closure solve
                // per distinct node, local to this pack of cells.
                auto const closures = [&] {
                    if constexpr (kGray || kHelmholtz) {
                        constexpr int count = kModeCount == 1 ? 1 : kNodeVolume;
                        std::array<typename State<V>::Closure, count> values;
                        for (int q = 0; q < count; ++q) {
                            values[q] = nodeState(nodes, q).close();
                        }
                        return values;
                    } else {
                        return std::array<V, 0>{};
                    }
                }();
                volumeTerms(scale, stage, i, accumulate, nodes, closures);
                positive.store(x[0],
                    endpoints(nodes, dg::toFace(kLast, +1), closures, faceData...));
                negative.store(x[0],
                    endpoints(nodes, dg::toFace(kLast, -1), closures, faceData...));
                size_t offset = kInteriorWidth + 1;
                for (int dim = 0; dim < kLast; ++dim) {
                    size_t const stride = kStrides[dim];
                    size_t const slot = offset + i % stride;
                    auto const low = endpoints(nodes, dg::toFace(dim, -1), closures, faceData...);
                    if (point[dim] == 0) {
                        negative.store(slot, low);
                    } else {
                        auto left = positive.template load<V>(slot);
                        addInterface(scale, stage, dim, i - stride, i, left, low, shocks, faceData...);
                    }
                    auto high = endpoints(nodes, dg::toFace(dim, +1), closures, faceData...);
                    if (point[dim] == kInteriorWidth - 1 && !domain.physical(dim)) {
                        size_t const first = i - (kInteriorWidth - 1) * stride;
                        addInterface(scale, stage, dim, i, first, high,
                            negative.template load<V>(slot), shocks, faceData...);
                    } else {
                        positive.store(slot, high);
                    }
                    offset += stride;
                }
            });
            // Shift the right states by one across SIMD packs. Reuse their
            // slots for the modal flux, including a copy at the periodic seam.
            if (!domain.physical(kLast)) {
                negative.store(kInteriorWidth, negative.template load<Type>(0));
            }
            forEachSimd<Type>(interfaces, [&]<typename V>(auto const& x) {
                size_t const j = x[0];
                auto left = positive.template load<V>(j);
                projectInterface(left, negative.template load<V>(j + 1), kLast, shocks, start + j,
                    faceData...);
                negative.template store<kModeSurface>(j + 1, left);
            });
            if (!domain.physical(kLast)) {
                negative.template store<kModeSurface>(0, negative.template load<Type>(kInteriorWidth));
            } else if constexpr (kPhysical) {
                auto low = negative.template load<Type>(0);
                auto high = positive.template load<Type>(kInteriorWidth - 1);
                projectBoundary(low, start, kLast, -1);
                projectBoundary(high, start + kInteriorWidth - 1, kLast, +1);
                negative.template store<kModeSurface>(0, low);
                negative.template store<kModeSurface>(kInteriorWidth, high);
            }
            forEachSimd<Type>(kRow, [&]<typename V>(auto const& x) {
                size_t const j = x[0];
                auto const high = negative.template load<V, kModeSurface>(j + 1);
                auto const low = negative.template load<V, kModeSurface>(j);
                for (int field = 0; field < kFieldCount; ++field) {
                    if (ctField(field)) {
                        continue;
                    }
                    addFluxDifference(
                        scale, stage[field], start + j, kLast, high[field], low[field]);
                }
            });
        });
        if constexpr (kPhysical && kDimensionCount == 2) {
            // In 2D the first and last x traces are still in the two strips.
            if (domain.physical(0)) {
                for (int side : {-1, +1}) {
                    auto const& strip = side < 0 ? negative : positive;
                    size_t const start = side < 0 ? 0 : kInteriorVolume - kInteriorWidth;
                    for (int j = 0; j < kInteriorWidth; ++j) {
                        auto face = strip.template load<Type>(kInteriorWidth + 1 + j);
                        projectBoundary(face, start + j, 0, side);
                        for (int f = 0; f < kFieldCount; ++f) {
                            auto const flux = std::span(face[f]).template first<kModeSurface>();
                            std::array<Type, kModeVolume> lift;
                            DgModalKernels<Type, 2, kModeCount, degree>::lift(
                                FaceType(0, side), flux, lift);
                            for (int m = 0; m < kModeVolume; ++m) {
                                stage[f][m][start + j] -= side * scale * lift[m];
                            }
                        }
                    }
                }
            }
        }
        if constexpr (kMHD) {
            if (ct_) {
                ct_.finish(kHalf * scale, stage, accumulate);
            }
        }
    }
};
