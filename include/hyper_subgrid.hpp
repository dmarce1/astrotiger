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

#include "box.hpp"
#include "container_arithmetic.hpp"
#include "dg_transforms.hpp"
#include "euler_state.hpp"
#include "face.hpp"
#include "hdf5.hpp"
#include "matrix.hpp"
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
    using CellBox = Box<kDimensionCount, int>;
    static constexpr CellBox kInterior{kInteriorWidth};
    static constexpr int kInteriorVolume = kInterior.volume();
    static constexpr int kSinglePaddedVolume = kInterior.pad(0, {0, 1}).volume();
    static constexpr RungeKutta kButcherTable{};
    static constexpr int kLowerModes = kTriangleSize<kDimensionCount, kModeCount - 1>;
    using Subgrid = State<std::array<std::valarray<Type>, kModeVolume>>;
    using BndHandle = std::function<hpx::future<Subgrid>(int)>;
    using FaceType = Face<kDimensionCount>;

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

    // Padding changes only one axis. Each run spanning that axis and all
    // faster axes is contiguous, so the interior needs no per-cell slice indices.
    void copyInterior(Subgrid& padded, CellBox const& layout, int dim, int modes) const {
        size_t const stride = layout.strides()[dim];
        size_t const length = kInterior.span(dim) * stride;
        size_t const pitch = layout.span(dim) * stride;
        size_t const start = layout.flatten({});
        for (int field = 0; field < kFieldCount; ++field) {
            for (int mode = 0; mode < modes; ++mode) {
                auto const& input = np1State_[field][mode];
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
                auto const slice = storageSlice(kInterior, kInterior.slice(dim, i));
                Type const x = (Type(i) + kHalf) * cellWidth_;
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
    Subgrid paddedModes(int dim, int modes) {
        auto const layout = kInterior.pad(dim, 1);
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
                auto const edge =
                    kInterior.slice(dim, face.direction() < 0 ? 0 : kInteriorWidth - 1);
                auto const slice = storageSlice(kInterior, edge);
                Subgrid bndState = createSubgrid(edge.volume(), modes);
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
        using std::abs;
        using std::max;
        nState_ = np1State_;
        std::array<Type, kDimensionCount> maximum{};
        forEachSimd<Type>(kInterior, [&]<typename V>(auto const& point) {
            size_t const i = kInterior.flatten(point);
            auto const nodes = volumeNodes(loadModes<V>(np1State_, i));
            for (int dim = 0; dim < kDimensionCount; ++dim) {
                V speed(kZero);
                for (auto const& state : nodes) {
                    for (auto const& lambda : state.eigenvalues(dim)) {
                        speed = max(speed, abs(lambda));
                    }
                }
                if constexpr (std::experimental::is_simd_v<V>) {
                    maximum[dim] = std::max(maximum[dim], hmax(speed));
                } else {
                    maximum[dim] = std::max(maximum[dim], speed);
                }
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
        using std::min;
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
        using std::max;
        using std::experimental::where;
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

    // Face i lies between cells i - e_dim and i. In the padded layout
    // both of these cells exist even on the two exterior faces.
    void surfaceFlux(int dim, CellBox const& faces, FaceFlux& flux) {
        auto const padded = createDoublePaddedSubgrid(dim);
        auto const layout = kInterior.pad(dim, 1);
        size_t const stride = layout.strides()[dim];
        forEachSimd<Type>(faces, [&]<typename V>(auto const& point) {
            size_t const i = faces.flatten(point);
            size_t const rightCell = layout.flatten(point);
            auto const left =
                faceNodes(loadModes<V>(padded, rightCell - stride), FaceType(dim, +1));
            auto const right = faceNodes(loadModes<V>(padded, rightCell), FaceType(dim, -1));
            State<std::array<V, kNodeSurface>> nodal;
            for (int node = 0; node < kNodeSurface; ++node) {
                auto const f = solveRiemannProblem(left[node], right[node], dim);
                for (int field = 0; field < kFieldCount; ++field) {
                    nodal[field][node] = f[field];
                }
            }
            for (int field = 0; field < kFieldCount; ++field) {
                auto const modal = dgAnalyze<V, kDimensionCount - 1, kModeCount>(nodal[field]);
                cell_simd::store(flux[field], i, modal);
            }
        });
    }

    void addSurfaceTerms(Type scale, Subgrid& stage, bool accumulate) {
        FaceFlux flux;
        for (auto& field : flux) {
            for (auto& mode : field) {
                mode.resize(kSinglePaddedVolume);
            }
        }
        for (int dim = 0; dim < kDimensionCount; ++dim) {
            auto const faces = kInterior.pad(dim, {0, 1});
            surfaceFlux(dim, faces, flux);
            size_t const stride = faces.strides()[dim];
            forEachSimd<Type>(kInterior, [&]<typename V>(auto const& point) {
                size_t const i = kInterior.flatten(point);
                size_t const face = faces.flatten(point);
                for (int field = 0; field < kFieldCount; ++field) {
                    auto const plus = dgTraceInverse<V, kDimensionCount, kModeCount>(
                        FaceType(dim, +1), cell_simd::load<V>(flux[field], face + stride));
                    auto const minus = dgTraceInverse<V, kDimensionCount, kModeCount>(
                        FaceType(dim, -1), cell_simd::load<V>(flux[field], face));
                    for (int mode = 0; mode < kModeVolume; ++mode) {
                        auto& dest = stage[field][mode];
                        V const prior =
                            accumulate || dim != 0 ? cell_simd::load<V>(dest, i) : V(kZero);
                        cell_simd::store(dest, i, prior - scale * (plus[mode] - minus[mode]));
                    }
                }
            });
        }
    }

public:
    void computeTimeDerivative(Type timeStepSize, Subgrid& stageState, bool accumulate = true) {
        Type const scale = kTwo * timeStepSize / cellWidth_;
        addSurfaceTerms(scale, stageState, accumulate);
        if constexpr (kModeCount > 1) {
            forEachSimd<Type>(kInterior, [&]<typename V>(auto const& point) {
                size_t const i = kInterior.flatten(point);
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
