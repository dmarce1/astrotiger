// Advance a DG block with periodic boundaries, limiting and explicit Runge–Kutta stages.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <functional>
#include <string>
#include <valarray>

#include <hpx/future.hpp>

#include "container_arithmetic.hpp"
#include "dg_transforms.hpp"
#include "euler_state.hpp"
#include "face.hpp"
#include "hdf5.hpp"
#include "matrix.hpp"
#include "multi_index.hpp"
#include "simd.hpp"

template <typename V>
inline V minmod(V const& a, V const& b) {
    using std::abs;
    using std::copysign;
    using std::min;
    V const half(0.5f);
    return (copysign(half, a) + copysign(half, b)) * min(abs(a), abs(b));
}

template <typename Scalar, int dimensionCount, int interiorWidth, int modeCount,
    typename Integrator, template <typename, int> typename StateTemplate>
struct HyperSubgrid {
    using Type = Scalar;
    using RungeKutta = Integrator;
    template <typename T>
    using State = StateTemplate<T, dimensionCount>;
    static constexpr int kDimensionCount = dimensionCount;
    static constexpr int kInteriorWidth = interiorWidth;
    static constexpr int kModeCount = modeCount;

private:
    static constexpr Type kZero = Type(0);
    static constexpr Type kOne = Type(1);
    static constexpr Type kTwo = Type(2);
    static constexpr Type kHalf = kOne / kTwo;
    static constexpr int kFaceCount = Face<kDimensionCount>::count();
    static constexpr int kFieldCount = State<Type>::fieldCount();
    static constexpr int kRkStageCount = RungeKutta::stageCount();
    static constexpr int kModeVolume = binco(kModeCount + kDimensionCount - 1, kDimensionCount);
    static constexpr int kModeSurface =
        binco(kModeCount + kDimensionCount - 2, kDimensionCount - 1);
    static constexpr int kNodeVolume = ipow(kModeCount, kDimensionCount);
    static constexpr int kNodeSurface = ipow(kModeCount, kDimensionCount - 1);
    static constexpr int kInteriorVolume = ipow(kInteriorWidth, kDimensionCount);
    static constexpr int kBoundaryVolume = ipow(kInteriorWidth, kDimensionCount - 1);
    static constexpr int kSinglePaddedVolume = kInteriorVolume + kBoundaryVolume;
    static constexpr int kDoublePaddedVolume = kInteriorVolume + 2 * kBoundaryVolume;
    static constexpr RungeKutta kButcherTable{};
    static constexpr int kLowerModes = kTriangleSize<kDimensionCount, kModeCount - 1>;
    using Subgrid = State<std::array<std::valarray<Type>, kModeVolume>>;
    using BndHandle = std::function<hpx::future<Subgrid>(int)>;
    using FaceType = Face<kDimensionCount>;

    static std::valarray<size_t> const& interiorSizes() {
        static std::valarray<size_t> const a(kInteriorWidth, kDimensionCount);
        return a;
    }
    static std::valarray<size_t> const& interiorStrides() {
        static auto const a = []() {
            std::valarray<size_t> v(kDimensionCount);
            v[kDimensionCount - 1] = 1;
            for (int n = kDimensionCount - 1; n > 0; n--) {
                v[n - 1] = v[n] * interiorSizes()[n];
            }
            return v;
        }();
        return a;
    }
    static std::valarray<size_t> const& singlePaddedSizes(Face<kDimensionCount> face) {
        static auto const a = []() {
            std::array<std::valarray<size_t>, kFaceCount> v;
            for (FaceType face = FaceType::begin(); face != FaceType::end(); face++) {
                v[face] = interiorSizes();
                v[face][face.dimension()]++;
            }
            return v;
        }();
        return a[face];
    }
    static std::valarray<size_t> const& doublePaddedSizes(int dim) {
        static auto const a = []() {
            std::array<std::valarray<size_t>, kDimensionCount> v;
            for (int dim = 0; dim < kDimensionCount; dim++) {
                v[dim] = interiorSizes();
                v[dim][dim] += 2;
            }
            return v;
        }();
        return a[dim];
    }
    static std::valarray<size_t> const& singlePaddedStrides(FaceType face) {
        static auto const a = []() {
            std::array<std::valarray<size_t>, kFaceCount> v;
            for (FaceType face = FaceType::begin(); face != FaceType::end(); face++) {
                v[face] = std::valarray<size_t>(kDimensionCount);
                v[face][kDimensionCount - 1] = 1;
                for (int dim = kDimensionCount - 1; dim > 0; dim--) {
                    v[face][dim - 1] = v[face][dim] * singlePaddedSizes(face)[dim];
                }
            }
            return v;
        }();
        return a[face];
    };
    static std::valarray<size_t> const& doublePaddedStrides(int dim) {
        static auto const a = []() {
            std::array<std::valarray<size_t>, kDimensionCount> v;
            for (int dim1 = 0; dim1 < kDimensionCount; dim1++) {
                v[dim1] = std::valarray<size_t>(kDimensionCount);
                v[dim1][kDimensionCount - 1] = 1;
                for (int dim2 = kDimensionCount - 1; dim2 > 0; dim2--) {
                    v[dim1][dim2 - 1] = v[dim1][dim2] * doublePaddedSizes(dim1)[dim2];
                }
            }
            return v;
        }();
        return a[dim];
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
    std::array<Subgrid, kRkStageCount>
        stageStates_;    // Time increments for each Runge–Kutta stage.
    std::array<std::valarray<Type>, kDimensionCount>
        position_;                                    // Cell center coordinates by dimension.
    std::array<BndHandle, kFaceCount> bndHandles_;    // Fetch one layer of cells across each face.

public:
    HyperSubgrid(Type const& xNint = Type(1)) {
        cellWidth_ = (xNint / Type(kInteriorWidth));
        np1State_ = createSubgrid(kInteriorVolume);
        nState_ = createSubgrid(kInteriorVolume);
        stageStates_ = makeFilledArray<Subgrid, kRkStageCount>(createSubgrid(kInteriorVolume));
        position_ = makeFilledArray<std::valarray<Type>, kDimensionCount>(
            std::valarray<Type>(kInteriorVolume));
        for (int dim = 0; dim < kDimensionCount; dim++) {
            for (int i = 0; i < kInteriorWidth; i++) {
                auto const start = i * interiorStrides()[dim];
                auto sizes = interiorSizes();
                sizes[dim] = 1;
                Type const x = (Type(i) + kHalf) * cellWidth_;
                std::gslice slice(start, sizes, interiorStrides());
                position_[dim][slice] = x;
            }
        }
        for (FaceType face = FaceType::begin(); face != FaceType::end(); face++) {
            bndHandles_[face] = this->getBoundaryHandle(face.flip());
        }
    }
    Subgrid createSinglePaddedSubgrid(FaceType face) {
        Subgrid gState = createSubgrid(kSinglePaddedVolume);
        hpx::future<Subgrid> bndFuture = bndHandles_[face](kModeVolume);
        size_t const dim = face.dimension();
        size_t const bndStart = (face.direction() > 0) ?
            (interiorSizes()[dim] * singlePaddedStrides(face)[dim]) :
            size_t(0);
        size_t const intStart = (face.direction() < 0) ? singlePaddedStrides(face)[dim] : size_t(0);
        auto bndSizes = interiorSizes();
        bndSizes[dim] = 1;
        auto const intSlice = std::gslice(intStart, interiorSizes(), singlePaddedStrides(face));
        auto const bndSlice = std::gslice(bndStart, bndSizes, singlePaddedStrides(face));
        for (int field = 0; field < kFieldCount; field++) {
            for (int mode = 0; mode < kModeVolume; mode++) {
                gState[field][mode][intSlice] = np1State_[field][mode];
            }
        }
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
    Subgrid paddedModes(int dim, int modes) {
        Subgrid gState = createSubgrid(kDoublePaddedVolume, modes);
        hpx::future<Subgrid> bndFuture1 = bndHandles_[FaceType(dim, -1)](modes);
        hpx::future<Subgrid> bndFuture2 = bndHandles_[FaceType(dim, +1)](modes);
        auto bndSizes = interiorSizes();
        bndSizes[dim] = 1;
        auto const intSlice =
            std::gslice(doublePaddedStrides(dim)[dim], interiorSizes(), doublePaddedStrides(dim));
        auto const bndSlice1 = std::gslice(0, bndSizes, doublePaddedStrides(dim));
        auto const bndSlice2 =
            std::gslice((interiorSizes()[dim] + 1) * doublePaddedStrides(dim)[dim], bndSizes,
                doublePaddedStrides(dim));
        for (int field = 0; field < kFieldCount; field++) {
            for (int mode = 0; mode < modes; mode++) {
                gState[field][mode][intSlice] = np1State_[field][mode];
            }
        }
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
        Type const halfCellWidth = Type(0.5) * cellWidth_;
        State<std::array<std::valarray<Type>, kNodeVolume>> nodalValues;
        for (auto& field : nodalValues) {
            for (auto& node : field) {
                node.resize(kInteriorVolume);
            }
        }
        for (int node = 0; node < kNodeVolume; node++) {
            auto quadraturePoint = getQuadraturePoint<Type, kDimensionCount, kModeCount>(node);
            cell_simd::forEach<Type>(kInteriorVolume, [&]<typename V>(size_t i) {
                auto positions = cell_simd::load<V>(position_, i);
                for (int dim = 0; dim < kDimensionCount; ++dim) {
                    positions[dim] += quadraturePoint[dim] * halfCellWidth;
                }
                // Preserve the scalar initial-condition callback and its traversal order.
                for (size_t lane = 0; lane < V::size(); ++lane) {
                    std::array<Type, kDimensionCount> x;
                    for (int dim = 0; dim < kDimensionCount; ++dim) {
                        x[dim] = positions[dim][lane];
                    }
                    auto const state = initialState(x);
                    for (int field = 0; field < kFieldCount; ++field) {
                        nodalValues[field][node][i + lane] = state[field];
                    }
                }
            });
        }
        for (int field = 0; field < kFieldCount; ++field) {
            cell_simd::forEach<Type>(kInteriorVolume, [&]<typename V>(size_t i) {
                auto const nodes = cell_simd::load<V>(nodalValues[field], i);
                cell_simd::store(
                    np1State_[field], i, dgAnalyze<V, kDimensionCount, kModeCount>(nodes));
            });
        }
    }
    void output(char const* filenameBase, int timeStepNumber, Type const& time) {
        std::string filename =
            std::string(filenameBase) + "." + std::to_string(timeStepNumber) + ".h5";
        writeHdf5<Type, kDimensionCount, kInteriorWidth, kModeCount, State>(
            filename, cellWidth_, np1State_, State<Type>::getFieldNames());
        writeList(std::string(filenameBase) + ".visit", "!NBLOCKS 1\n", filename + ".xmf");
    }
    auto getBoundaryHandle(FaceType face) const {
        return [this, face](int modes = kModeVolume) {
            return hpx::async([this, face, modes]() {
                auto const dim = face.dimension();
                auto sizes = interiorSizes();
                sizes[dim] = 1;
                size_t const start = (face.direction() < 0) ?
                    size_t(0) :
                    ((interiorSizes()[dim] - 1) * interiorStrides()[dim]);
                std::gslice slice(start, sizes, interiorStrides());
                Subgrid bndState = createSubgrid(kBoundaryVolume, modes);
                for (int field = 0; field < kFieldCount; field++) {
                    for (int mode = 0; mode < modes; mode++) {
                        bndState[field][mode] = np1State_[field][mode][slice];
                    }
                }
                return bndState;
            });
        };
    }
    Type beginStep() {
        nState_ = np1State_;
        std::array<Type, kDimensionCount> maximum{};
        cell_simd::forEach<Type>(kInteriorVolume, [&]<typename V>(size_t i) {
            auto const nodes = volumeNodes(loadModes<V>(np1State_, i));
            for (int dim = 0; dim < kDimensionCount; ++dim) {
                V speed(kZero);
                for (auto const& state : nodes) {
                    for (auto const& lambda : state.eigenvalues(dim)) {
                        speed = max(speed, abs(lambda));
                    }
                }
                maximum[dim] = std::max(maximum[dim], hmax(speed));
            }
        });
        Type sum = kZero;
        for (Type const speed : maximum) {
            sum += speed;
        }
        return cellWidth_ * kButcherTable.cfl() / (Type(2 * kModeCount - 1) * sum);
    }
    void subStep(Type const& timeStepSize, int stageIndex) {
        combineStages(stageIndex, [stageIndex](int j) { return kButcherTable.a(stageIndex, j); });
        // This stage's increment is still free for the limiter's directional sums.
        limit(stageStates_[stageIndex]);
        computeTimeDerivative(timeStepSize, stageStates_[stageIndex], false);
    }
    void endStep() {
        combineStages(kRkStageCount, [](int j) { return kButcherTable.b(j); });
        limit(stageStates_.back());
    }
    void applyLimiter() {
        if constexpr (kModeVolume > 1) {
            auto scratch = createSubgrid(kInteriorVolume);
            limit(scratch);
        }
    }

private:
    template <typename V>
    using Modes = State<std::array<V, kModeVolume>>;

    template <typename V>
    static Modes<V> loadModes(Subgrid const& grid, size_t i) {
        Modes<V> modes;
        for (int field = 0; field < kFieldCount; ++field) {
            modes[field] = cell_simd::load<V>(grid[field], i);
        }
        return modes;
    }

    template <typename V>
    static auto volumeNodes(Modes<V> const& modes) {
        std::array<State<V>, kNodeVolume> states;
        for (int field = 0; field < kFieldCount; ++field) {
            auto const values = dgSynthesize<V, kDimensionCount, kModeCount>(modes[field]);
            for (int node = 0; node < kNodeVolume; ++node) {
                states[node][field] = values[node];
            }
        }
        return states;
    }

    template <typename V>
    static auto faceNodes(Modes<V> const& modes, FaceType face) {
        std::array<State<V>, kNodeSurface> states;
        for (int field = 0; field < kFieldCount; ++field) {
            auto const trace = dgTrace<V, kDimensionCount, kModeCount>(face, modes[field]);
            auto const values = dgSynthesize<V, kDimensionCount - 1, kModeCount>(trace);
            for (int node = 0; node < kNodeSurface; ++node) {
                states[node][field] = values[node];
            }
        }
        return states;
    }

    void combineStages(int count, auto weight) {
        for (int field = 0; field < kFieldCount; ++field) {
            for (int mode = 0; mode < kModeVolume; ++mode) {
                cell_simd::forEach<Type>(kInteriorVolume, [&]<typename V>(size_t i) {
                    auto value = cell_simd::load<V>(nState_[field][mode], i);
                    for (int j = 0; j < count; ++j) {
                        value += weight(j) * cell_simd::load<V>(stageStates_[j][field][mode], i);
                    }
                    cell_simd::store(np1State_[field][mode], i, value);
                });
            }
        }
    }

    // A derivative or a difference of mode p contributes to mode p + e_dim.
    struct ModePair {
        int high;
        Type slopeFactor;
    };
    static constexpr auto kPairs = [] {
        std::array<std::array<ModePair, kLowerModes>, kDimensionCount> pairs{};
        constexpr auto kPowers = createTriIndexMap<kDimensionCount, kModeCount>();
        for (int dim = 0; dim < kDimensionCount; ++dim) {
            for (int low = 0; low < kLowerModes; ++low) {
                auto const& p = kPowers[low];
                pairs[dim][low] = {int(p.inc(dim)), kOne / Type(2 * p[dim] + 1)};
            }
        }
        return pairs;
    }();
    static constexpr auto kDirectionCount = [] {
        std::array<int, kModeVolume> count{};
        for (auto const& axis : kPairs) {
            for (auto const& pair : axis) {
                ++count[pair.high];
            }
        }
        return count;
    }();

    void limit(Subgrid& alpha) {
        if constexpr (kModeVolume > 1) {
            for (auto& field : alpha) {
                for (int mode = 1; mode < kModeVolume; ++mode) {
                    field[mode] = kZero;
                }
            }
            // Keep all neighbors unchanged until every direction has contributed.
            for (int dim = 0; dim < kDimensionCount; ++dim) {
                auto const padded = paddedModes(dim, kLowerModes);
                size_t const stride = interiorStrides()[dim];
                size_t const length = kInteriorWidth * stride;
                for (size_t row = 0; row < kInteriorVolume; row += length) {
                    size_t const start = row + (2 * (row / length) + 1) * stride;
                    cell_simd::forEach<Type>(length, [&]<typename V>(size_t i) {
                        limitDirection<V>(alpha, padded, dim, row + i, start + i, stride);
                    });
                }
            }
            cell_simd::forEach<Type>(kInteriorVolume, [&]<typename V>(size_t i) {
                auto modes = loadModes<V>(np1State_, i);
                State<V> mean;
                for (int field = 0; field < kFieldCount; ++field) {
                    mean[field] = modes[field][0];
                    for (int mode = 1; mode < kModeVolume; ++mode) {
                        modes[field][mode] *=
                            cell_simd::load<V>(alpha[field][mode], i) / Type(kDirectionCount[mode]);
                    }
                }
                V theta(kOne);
                auto const constrain = [&](auto const& nodes) {
                    for (auto const& state : nodes) {
                        theta = min(theta, findPositivityPreservingTheta(mean, state));
                    }
                };
                for (FaceType face = FaceType::begin(); face != FaceType::end(); ++face) {
                    constrain(faceNodes(modes, face));
                }
                constrain(volumeNodes(modes));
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
        State<V> mean;
        for (int field = 0; field < kFieldCount; ++field) {
            mean[field] = cell_simd::load<V>(np1State_[field][0], i);
        }
        auto const right = mean.eigenSystem(dim).second;
        auto const left = matrixInverse(right);
        for (int low = 0; low < kLowerModes; ++low) {
            auto const [high, factor] = kPairs[dim][low];
            State<V> slope, original;
            for (int field = 0; field < kFieldCount; ++field) {
                auto const& values = padded[field][low];
                auto const mid = cell_simd::load<V>(values, center);
                slope[field] = minmod(cell_simd::load<V>(values, center + stride) - mid,
                    mid - cell_simd::load<V>(values, center - stride));
                original[field] = cell_simd::load<V>(np1State_[field][high], i);
            }
            slope = left * slope;
            auto limited = left * original;
            for (int field = 0; field < kFieldCount; ++field) {
                limited[field] = minmod(limited[field], slope[field] * factor);
            }
            limited = right * limited;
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

    using FaceFlux = State<std::array<std::valarray<Type>, kModeSurface>>;

    // Each slab has width W in the interior, W+1 on interfaces, W+2 with both ghosts.
    // Within a slab, neighboring values are stride cells apart, including at the edges.
    void surfaceFlux(int dim, FaceFlux& flux) {
        auto const padded = createDoublePaddedSubgrid(dim);
        size_t const stride = interiorStrides()[dim];
        size_t const length = (kInteriorWidth + 1) * stride;
        for (size_t row = 0; row < kSinglePaddedVolume; row += length) {
            size_t const start = row + (row / length) * stride;
            cell_simd::forEach<Type>(length, [&]<typename V>(size_t i) {
                auto const left = faceNodes(loadModes<V>(padded, start + i), FaceType(dim, +1));
                auto const right =
                    faceNodes(loadModes<V>(padded, start + i + stride), FaceType(dim, -1));
                State<std::array<V, kNodeSurface>> nodal;
                for (int node = 0; node < kNodeSurface; ++node) {
                    auto const f = solveRiemannProblem(left[node], right[node], dim);
                    for (int field = 0; field < kFieldCount; ++field) {
                        nodal[field][node] = f[field];
                    }
                }
                for (int field = 0; field < kFieldCount; ++field) {
                    auto const modal = dgAnalyze<V, kDimensionCount - 1, kModeCount>(nodal[field]);
                    cell_simd::store(flux[field], row + i, modal);
                }
            });
        }
    }

    void addSurfaceTerms(Type scale, Subgrid& stage, bool accumulate) {
        FaceFlux flux;
        for (auto& field : flux) {
            for (auto& mode : field) {
                mode.resize(kSinglePaddedVolume);
            }
        }
        for (int dim = 0; dim < kDimensionCount; ++dim) {
            surfaceFlux(dim, flux);
            size_t const stride = interiorStrides()[dim];
            size_t const length = kInteriorWidth * stride;
            for (size_t row = 0; row < kInteriorVolume; row += length) {
                size_t const start = row + (row / length) * stride;
                cell_simd::forEach<Type>(length, [&]<typename V>(size_t i) {
                    for (int field = 0; field < kFieldCount; ++field) {
                        auto const plus = dgTraceInverse<V, kDimensionCount, kModeCount>(
                            FaceType(dim, +1), cell_simd::load<V>(flux[field], start + i + stride));
                        auto const minus = dgTraceInverse<V, kDimensionCount, kModeCount>(
                            FaceType(dim, -1), cell_simd::load<V>(flux[field], start + i));
                        for (int mode = 0; mode < kModeVolume; ++mode) {
                            auto& dest = stage[field][mode];
                            V const prior = accumulate || dim != 0 ?
                                cell_simd::load<V>(dest, row + i) :
                                V(kZero);
                            cell_simd::store(
                                dest, row + i, prior - scale * (plus[mode] - minus[mode]));
                        }
                    }
                });
            }
        }
    }

public:
    void computeTimeDerivative(Type timeStepSize, Subgrid& stageState, bool accumulate = true) {
        Type const scale = kTwo * timeStepSize / cellWidth_;
        addSurfaceTerms(scale, stageState, accumulate);
        if constexpr (kModeCount > 1) {
            cell_simd::forEach<Type>(kInteriorVolume, [&]<typename V>(size_t i) {
                auto const nodes = volumeNodes(loadModes<V>(np1State_, i));
                for (int dim = 0; dim < kDimensionCount; ++dim) {
                    State<std::array<V, kNodeVolume>> flux;
                    for (int node = 0; node < kNodeVolume; ++node) {
                        auto const f = nodes[node].flux(dim);
                        for (int field = 0; field < kFieldCount; ++field) {
                            flux[field][node] = f[field];
                        }
                    }
                    for (int field = 0; field < kFieldCount; ++field) {
                        auto const delta =
                            dgAnalyzeDerivative<V, kDimensionCount, kModeCount>(dim, flux[field]);
                        for (int low = 0; low < kLowerModes; ++low) {
                            auto& dest = stageState[field][kPairs[dim][low].high];
                            cell_simd::store(
                                dest, i, cell_simd::load<V>(dest, i) + scale * delta[low]);
                        }
                    }
                }
            });
        }
    }
};
