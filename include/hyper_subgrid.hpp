// Advance a DG block with periodic boundaries, limiting and RK or ADER stepping.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <functional>
#include <limits>
#include <span>
#include <string>
#include <type_traits>
#include <valarray>

#include <hpx/future.hpp>

#include "ader.hpp"
#include "box.hpp"
#include "container_arithmetic.hpp"
#include "dg/dg_transforms.hpp"
#include "euler_state.hpp"
#include "face.hpp"
#include "hdf5.hpp"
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
    typename Integrator, template <typename, int> typename StateTemplate,
    Degree degree = Degree::total>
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
    static constexpr bool kAder = std::is_same_v<Integrator, Ader>;
    static constexpr bool kHydro =
        std::is_same_v<State<Type>, EulerStateLLF<Type, dimensionCount>> ||
        std::is_same_v<State<Type>, EulerStateHLL<Type, dimensionCount>> ||
        std::is_same_v<State<Type>, EulerStateHLLC<Type, dimensionCount>>;
    static_assert(!kAder || kHydro,
        "ADER is available only for Euler hydrodynamics");
    static constexpr int kRkStageCount = RungeKutta::stageCount();
    static constexpr int kModeVolume = kModeSize<kDimensionCount, kModeCount, degree>;
    static constexpr int kModeSurface = kModeSize<kDimensionCount - 1, kModeCount, degree>;
    static constexpr int kNodeVolume = kNodeSize<kDimensionCount, kModeCount, kSolverQuadrature>;
    static constexpr int kNodeSurface = kNodeSize<kDimensionCount - 1, kModeCount, kSolverQuadrature>;
    using CellBox = Box<kDimensionCount, int>;
    static constexpr CellBox kInterior{kInteriorWidth};
    static constexpr int kInteriorVolume = kInterior.volume();
    static constexpr int kSinglePaddedVolume = kInterior.pad(0, {0, 1}).volume();
    static constexpr RungeKutta kButcherTable{};
    static constexpr int kLowerModes = kDerivativeSize<kDimensionCount, kModeCount, degree>;
    using ModeTable = DgModeTable<Type, kDimensionCount, kModeCount, degree>;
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
    void copyInterior(Subgrid& padded, CellBox const& layout, int const dim, int const modes) const {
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
    // The RK initial state or the ADER space-time polynomial, reused by the limiter.
    static constexpr int kStepModes =
        kAder ? kModeSize<dimensionCount + 1, modeCount, degree> : kModeVolume;
    State<std::array<std::valarray<Type>, kStepModes>> stepData_;
    std::array<Subgrid, kRkStageCount>
        stageStates_;    // Time increments for each Runge–Kutta stage.
    std::array<std::valarray<Type>, kDimensionCount>
        position_;                                    // Cell center coordinates by dimension.
    std::array<BndHandle, kFaceCount> bndHandles_;    // Fetch one layer of cells across each face.

public:
    HyperSubgrid(Type const& xNint = Type(1)) {
        cellWidth_ = (xNint / Type(kInteriorWidth));
        np1State_ = createSubgrid(kInteriorVolume);
        for (auto& field : stepData_) {
            for (auto& mode : field) {
                mode.resize(kInteriorVolume);
            }
        }
        for (auto& stage : stageStates_) {
            stage = createSubgrid(kInteriorVolume);
        }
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
            bndHandles_[face] = getBoundaryHandle(face.flip());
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
    Subgrid paddedModes(int const dim, int const modes) {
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
    }
    void output(char const* filenameBase, int timeStepNumber, Type const& time) {
        std::string filename =
            std::string(filenameBase) + "." + std::to_string(timeStepNumber) + ".h5";
        writeHdf5<Type, kDimensionCount, kInteriorWidth, kModeCount, State, degree>(
            filename, cellWidth_, np1State_, State<Type>::getFieldNames());
        writeList(std::string(filenameBase) + ".visit", "!NBLOCKS 1\n", filename + ".xmf");
    }
    // Public requests for m modes always return the first m volume modes.
    auto getBoundaryHandle(FaceType const face) const {
        return [this, face](int const modes = kModeVolume) {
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

    // Cartesian CFL sum as in Dumbser et al., arXiv:1808.03788, Eq. (19).
    // Separate global directional maxima also bound the largest local sum.
    Type beginStep() {
        using std::abs;
        using std::max;
        if constexpr (!kAder) {
            stepData_ = np1State_;
        }
        std::array<Type, kDimensionCount> maximum{};
        forEachSimd<Type>(kInterior, [&]<typename V>(auto const& point) {
            size_t const i = kInterior.flatten(point);
            auto const nodes = volumeNodes<V>(readModes<V>(np1State_, i));
#pragma GCC unroll 3
            for (int dim = 0; dim < kDimensionCount; ++dim) {
                V speed(kZero);
                for (int node = 0; node < kNodeVolume; ++node) {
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
        Type sum = kZero;
        for (Type const speed : maximum) {
            sum += speed;
        }
        return cellWidth_ * kButcherTable.cfl() / (Type(2 * kModeCount - 1) * sum);
    }
    Subgrid const& state() const {
        return np1State_;
    }
    // Advance one periodic Euler step. A prescribed source, when present,
    // supplies the space-time quadrature values for a pack of cells.
    template <bool useLimiter = true, typename Source = std::nullptr_t>
    Subgrid& aderStep(Type dt, Source const& source = nullptr)
        requires(kAder)
    {
        Type const scale = kTwo * dt / cellWidth_;
        forEachSimd<Type>(kInterior, [&]<typename V>(auto const& point) {
            using Local = ader::Predictor<V, kDimensionCount, kModeCount, degree, State>;
            size_t const i = kInterior.flatten(point);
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
                cell_simd::store(stepData_[f], i, q[f]);
                cell_simd::store(np1State_[f], i, update[f]);
            }
        });
        for (int dim = 0; dim < kDimensionCount; ++dim) {
            // One shared flux per interface, including the periodic seam.
            auto const [seam, interior] = kInterior.split(dim, 1);
            int const stride = kInterior.strides()[dim];
            aderFaces(dim, interior, -stride, scale);
            aderFaces(dim, seam, (kInteriorWidth - 1) * stride, scale);
        }
        if constexpr (useLimiter) {
            limit(stepData_);
        }
        return np1State_;
    }
    // A coupled integrator can solve its local source between forming the
    // stage state and evaluating transport.
    Subgrid& prepareStage(int stageIndex)
        requires(!kAder)
    {
        combineStages(stageIndex, [stageIndex](int j) { return kButcherTable.a(stageIndex, j); });
        return np1State_;
    }
    // Forward any uniform face data (e.g. optical depth) to the state's Riemann solver.
    Subgrid& stageDerivative(Type const& timeStepSize, int stageIndex, auto const&... faceData)
        requires(!kAder)
    {
        computeTimeDerivative(timeStepSize, stageStates_[stageIndex], false, faceData...);
        return stageStates_[stageIndex];
    }
    template <bool useLimiter = true>
    Subgrid& subStep(Type const& timeStepSize, int stageIndex, auto const&... faceData)
        requires(!kAder)
    {
        prepareStage(stageIndex);
        if constexpr (useLimiter) {
            // This stage's increment is still free for the limiter's corrections.
            limit(stageStates_[stageIndex]);
        }
        return stageDerivative(timeStepSize, stageIndex, faceData...);
    }
    template <bool useLimiter = true>
    Subgrid& endStep()
        requires(!kAder)
    {
        combineStages(kRkStageCount, [](int j) { return kButcherTable.b(j); });
        if constexpr (useLimiter) {
            limit(stageStates_.back());
        }
        return np1State_;
    }
    void applyLimiter() {
        if constexpr (kAder) {
            limit(stepData_);
        } else if constexpr (kModeVolume > 1) {
            limit(stageStates_.back());
        }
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
            DgKernels<V, kDimensionCount, kModeCount, kSolverQuadrature, degree>::synthesize(
                read(field), nodes[field]);
        }
        return nodes;
    }

    template <typename V>
    static auto faceNodes(auto const& read, FaceType face) {
        std::array<std::array<V, kNodeSurface>, kFieldCount> nodes;
        for (int field = 0; field < kFieldCount; ++field) {
            DgModalKernels<V, kDimensionCount, kModeCount, degree>::trace(
                face, read(field), std::span(nodes[field]).template first<kModeSurface>());
            dgSynthesizeInPlace<V, kDimensionCount - 1, kModeCount, kSolverQuadrature, degree>(nodes[field]);
        }
        return nodes;
    }

    void combineStages(int count, auto weight) {
        for (int field = 0; field < kFieldCount; ++field) {
            for (int mode = 0; mode < kModeVolume; ++mode) {
                forEachSimd<Type>(kInterior, [&]<typename V>(auto const& point) {
                    size_t const i = kInterior.flatten(point);
                    auto value = cell_simd::load<V>(stepData_[field][mode], i);
                    for (int j = 0; j < count; ++j) {
                        value += weight(j) * cell_simd::load<V>(stageStates_[j][field][mode], i);
                    }
                    cell_simd::store(np1State_[field][mode], i, value);
                });
            }
        }
    }

    void limit(auto& corrections) {
        using std::min;
        if constexpr (kModeVolume > 1) {
            // Hydro visits all axes in one pass. Split only the contiguous
            // axis at the periodic seam so its shifted SIMD loads stay in bounds.
            // M1 keeps a separate characteristic sweep per direction.
            for (int dim = kHydro ? kDimensionCount - 1 : 0; dim < kDimensionCount; ++dim) {
                int const stride = kInterior.strides()[dim];
                int const wrap = (kInteriorWidth - 1) * stride;
                auto const sweep = [&](CellBox const& cells, int left, int right) {
                    forEachSimd<Type>(cells, [&]<typename V>(auto const& point) {
                        if constexpr (kHydro) {
                            limitHydro<V>(corrections, point);
                        } else {
                            int const i = kInterior.flatten(point);
                            limitRadiation<V>(corrections, dim, i, i + left, i + right);
                        }
                    });
                };
                if constexpr (kInteriorWidth == 1) {
                    sweep(kInterior, 0, 0);
                } else {
                    sweep(kInterior.slice(dim, 0), wrap, stride);
                    if constexpr (kInteriorWidth > 2) {
                        sweep(kInterior.shrink(dim, {1, 1}), -stride, stride);
                    }
                    sweep(kInterior.slice(dim, kInteriorWidth - 1), -stride, -wrap);
                }
            }
            forEachSimd<Type>(kInterior, [&]<typename V>(auto const& point) {
                size_t const i = kInterior.flatten(point);
                Modes<V> modes;
                State<V> mean;
                for (int field = 0; field < kFieldCount; ++field) {
                    modes[field] = cell_simd::load<V>(np1State_[field], i);
                    mean[field] = modes[field][0];
                }
                if constexpr (kHydro) {
                    for (int f = 0; f < kFieldCount; ++f) {
                        for (int mode = 1; mode < kModeVolume; ++mode) {
                            modes[f][mode] += cell_simd::load<V>(corrections[f][mode], i);
                        }
                    }
                } else {
                    for (int f = 0; f < kFieldCount; ++f) {
                        for (int mode = 1; mode < kModeVolume; ++mode) {
                            modes[f][mode] *= cell_simd::load<V>(corrections[f][mode], i) /
                                Type(ModeTable::directionCount[mode]);
                        }
                    }
                }
                // Zhang & Shu, JCP 229 (2010), 8918-8934. Scale about the
                // unchanged mean for positivity after limiting.
                V theta(kOne);
                auto const constrain = [&](auto const& nodes) {
                    for (size_t node = 0; node < nodes[0].size(); ++node) {
                        theta =
                            min(theta, findPositivityPreservingTheta(mean, nodeState(nodes, node)));
                    }
                };
                auto const read = [&](int field) -> auto const& { return modes[field]; };
                constrain(volumeNodes<V>(read));
                // A root on p = 0 can round outside the physical set during
                // synthesis. Keep the same safety margin as the ADER predictor.
                if constexpr (kHydro) {
                    std::experimental::where(theta < kOne, theta) *=
                        kOne - std::sqrt(std::numeric_limits<Type>::epsilon());
                }
                for (int field = 0; field < kFieldCount; ++field) {
                    for (int mode = 1; mode < kModeVolume; ++mode) {
                        cell_simd::store(np1State_[field][mode], i, modes[field][mode] * theta);
                    }
                }
            });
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
    void limitHydro(auto& corrections, typename CellBox::Point const& point) const {
        using std::abs;
        using std::copysign;
        using std::max;
        using std::experimental::where;
        int const i = kInterior.flatten(point);
        typename CellBox::Point left, right;
        for (int d = 0; d < kDimensionCount; ++d) {
            int const stride = kInterior.strides()[d];
            int const wrap = (kInteriorWidth - 1) * stride;
            left[d] = i + (point[d] == 0 ? wrap : -stride);
            right[d] = i + (point[d] == kInteriorWidth - 1 ? -wrap : stride);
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
                    auto const& base = np1State_[f][low];
                    auto const& high = np1State_[f][m.high];
                    auto const mid = cell_simd::load<V>(base, i);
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
                changed[f] = changed[f] || (kept != a[f]);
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

    // M1 uses the original per-axis moment table.
    struct Moment {
        int high, low;
        Type factor;
        bool first, firstAxis;
    };
    static constexpr auto kHierarchy = [] {
        std::array<std::array<Moment, kLowerModes>, kDimensionCount> levels{};
        std::array<bool, kModeVolume> visited{};
        for (int d = 0; d < kDimensionCount; ++d) {
            std::array<int, kModeVolume> parent{};
            std::array<bool, kModeVolume> hasChild{};
            for (int j = 0; j < kLowerModes; ++j) {
                parent[ModeTable::pairs[d][j].high] = j + 1;
                hasChild[ModeTable::lowIndex(d, j)] = true;
            }
            int next = 0;
            for (auto const& pair : ModeTable::pairs[d]) {
                if (!hasChild[pair.high]) {
                    for (int m = pair.high; parent[m];) {
                        int const j = parent[m] - 1;
                        int const low = ModeTable::lowIndex(d, j);
                        levels[d][next++] = {
                            m, low, ModeTable::pairs[d][j].slopeFactor, m == pair.high, !visited[m]};
                        visited[m] = true;
                        m = low;
                    }
                }
            }
        }
        return levels;
    }();

    // Retain the existing directional characteristic limiter for M1.
    template <typename V>
    void limitRadiation(auto& ratios, int dim, size_t i, size_t left, size_t right) const {
        using std::max;
        using std::experimental::where;
        State<V> mean;
        for (int f = 0; f < kFieldCount; ++f) {
            mean[f] = cell_simd::load<V>(np1State_[f][0], i);
        }
        auto const system = mean.eigenSystem(dim);
        for (auto const& [high, low, factor, first, firstAxis] : kHierarchy[dim]) {
            State<V> slope, original;
            for (int f = 0; f < kFieldCount; ++f) {
                auto const& values = np1State_[f][low];
                auto const mid = cell_simd::load<V>(values, i);
                slope[f] = minmod(cell_simd::load<V>(values, right) - mid,
                    mid - cell_simd::load<V>(values, left));
                original[f] = cell_simd::load<V>(np1State_[f][high], i);
            }
            auto const bounds = system.con2char(slope);
            auto waves = system.con2char(original);
            for (int f = 0; f < kFieldCount; ++f) {
                waves[f] = minmod(waves[f], bounds[f] * factor);
            }
            auto const limited = system.char2con(waves);
            for (int f = 0; f < kFieldCount; ++f) {
                auto denominator = original[f];
                auto const zero = denominator == kZero;
                where(zero, denominator) = kOne;
                V ratio = max(V(kZero), limited[f] / denominator);
                where(zero, ratio) = kZero;
                auto& row = ratios[f][high];
                if (!firstAxis) {
                    ratio += cell_simd::load<V>(row, i);
                }
                cell_simd::store(row, i, ratio);
            }
        }
    }

    template <typename V>
    auto aderTrace(size_t cell, dg::Face face) const {
        std::array<std::array<V, kNodeVolume>, kFieldCount> nodes;
        for (int f = 0; f < kFieldCount; ++f) {
            DgModalKernels<V, kDimensionCount + 1, kModeCount, degree>::trace(face,
                cell_simd::load<V>(stepData_[f], cell),
                std::span(nodes[f]).template first<kModeVolume>());
            dgSynthesizeInPlace<V, kDimensionCount, kModeCount, kSolverQuadrature, degree>(nodes[f]);
        }
        return nodes;
    }

    void aderFaces(int dim, CellBox const& faces, int leftOffset, Type scale) {
        using FaceBasis = ader::Basis<kDimensionCount - 1, kModeCount, degree>;
        forEachSimd<Type>(faces, [&]<typename V>(auto const& point) {
            int const rightCell = kInterior.flatten(point);
            int const leftCell = rightCell + leftOffset;
            auto left = aderTrace<V>(leftCell, dg::toFace(dim + 1, +1));
            auto const right = aderTrace<V>(rightCell, dg::toFace(dim + 1, -1));
            for (int node = 0; node < kNodeVolume; ++node) {
                auto const flux =
                    solveRiemannProblem(nodeState(left, node), nodeState(right, node), dim);
                for (int f = 0; f < kFieldCount; ++f) {
                    left[f][node] = flux[f];
                }
            }
            for (int f = 0; f < kFieldCount; ++f) {
                dgAnalyzeInPlace<V, kDimensionCount, kModeCount, kSolverQuadrature, degree>(left[f]);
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

    using FaceFlux = State<std::array<std::valarray<Type>, kModeSurface>>;

    // Face i lies between cells i - e_dim and i. In the padded layout
    // both of these cells exist even on the two exterior faces.
    void surfaceFlux(int dim, CellBox const& faces, FaceFlux& flux, auto const&... faceData) {
        auto const padded = createDoublePaddedSubgrid(dim);
        auto const layout = kInterior.pad(dim, 1);
        size_t const stride = layout.strides()[dim];
        forEachSimd<Type>(faces, [&]<typename V>(auto const& point) {
            size_t const i = faces.flatten(point);
            size_t const rightCell = layout.flatten(point);
            auto left = faceNodes<V>(readModes<V>(padded, rightCell - stride), FaceType(dim, +1));
            auto const right = faceNodes<V>(readModes<V>(padded, rightCell), FaceType(dim, -1));
            // The Riemann solve consumes each left state before its flux replaces it.
            for (int node = 0; node < kNodeSurface; ++node) {
                auto const f = solveRiemannProblem(
                    nodeState(left, node), nodeState(right, node), dim, faceData...);
                for (int field = 0; field < kFieldCount; ++field) {
                    left[field][node] = f[field];
                }
            }
            for (int field = 0; field < kFieldCount; ++field) {
                auto const& modal =
                    dgAnalyzeInPlace<V, kDimensionCount - 1, kModeCount, kSolverQuadrature, degree>(left[field]);
                cell_simd::storePrefix(flux[field], i, modal);
            }
        });
    }

    void addSurfaceTerms(Type scale, Subgrid& stage, bool accumulate, auto const&... faceData) {
        FaceFlux flux;
        for (auto& field : flux) {
            for (auto& mode : field) {
                mode.resize(kSinglePaddedVolume);
            }
        }
        for (int dim = 0; dim < kDimensionCount; ++dim) {
            auto const faces = kInterior.pad(dim, {0, 1});
            surfaceFlux(dim, faces, flux, faceData...);
            size_t const stride = faces.strides()[dim];
            forEachSimd<Type>(kInterior, [&]<typename V>(auto const& point) {
                size_t const i = kInterior.flatten(point);
                size_t const face = faces.flatten(point);
                for (int field = 0; field < kFieldCount; ++field) {
                    auto const plus = dgLift<V, kDimensionCount, kModeCount, degree>(
                        FaceType(dim, +1), cell_simd::load<V>(flux[field], face + stride));
                    auto const minus = dgLift<V, kDimensionCount, kModeCount, degree>(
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
    void computeTimeDerivative(Type timeStepSize, Subgrid& stageState, bool accumulate = true,
        auto const&... faceData) {
        Type const scale = kTwo * timeStepSize / cellWidth_;
        addSurfaceTerms(scale, stageState, accumulate, faceData...);
        if constexpr (kModeCount > 1) {
            forEachSimd<Type>(kInterior, [&]<typename V>(auto const& point) {
                size_t const i = kInterior.flatten(point);
                auto const nodes = volumeNodes<V>(readModes<V>(np1State_, i));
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
                        auto const& delta =
                            dgAnalyzeDerivativeInPlace<V, kDimensionCount, kModeCount, kSolverQuadrature, degree>(
                                dim, flux[field]);
                        for (int low = 0; low < kLowerModes; ++low) {
                            auto& dest = stageState[field][ModeTable::pairs[dim][low].high];
                            cell_simd::store(
                                dest, i, cell_simd::load<V>(dest, i) + scale * delta[low]);
                        }
                    }
                }
            });
        }
    }
};
