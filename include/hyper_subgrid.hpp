// Advance a DG block with periodic boundaries, limiting and explicit Runge–Kutta stages.
#pragma once
#include <array>
#include <bitset>
#include <cstddef>
#include <experimental/simd>
#include <functional>
#include <memory>
#include <mutex>
#include <numeric>
#include <stack>
#include <tuple>
#include <valarray>

#include <hpx/future.hpp>

#include "container_arithmetic.hpp"
#include "dg_transforms.hpp"
#include "euler_state.hpp"
#include "face.hpp"
#include "hdf5.hpp"
#include "matrix.hpp"
#include "multi_index.hpp"

template <typename Type>
inline constexpr Type minmod(Type const& a, Type const& b) {
    using namespace math;
    using EleType = typename ElementType<Type>::type;
    constexpr EleType kHalf = EleType(1) / EleType(2);
    Type const sgn = copysign(kHalf, a) + copysign(kHalf, b);
    Type const aA = abs(a);
    Type const bB = abs(b);
    Type const mag = min(aA, bB);
    return Type(sgn * mag);
}

template <typename Type, int dimensionCount, int interiorWidth, int modeCount,
    template <typename> typename State>
struct LimiterWorkspace {
    static constexpr int kModeVolume = binco(modeCount + dimensionCount - 1, dimensionCount);
    static constexpr int kModeSurface = binco(modeCount + dimensionCount - 2, dimensionCount - 1);
    static constexpr int kNodeVolume = ipow(modeCount, dimensionCount);
    static constexpr int kNodeSurface = ipow(modeCount, dimensionCount - 1);
    static constexpr int kInteriorVolume = ipow(interiorWidth, dimensionCount);
    static constexpr int kFieldCount = State<Type>::fieldCount();
    static hpx::mutex mutex;    // Protects the shared limiter workspace pool.
    static std::stack<std::unique_ptr<LimiterWorkspace>>
        workspaces;    // Unused buffers available for the next block.
    static std::unique_ptr<LimiterWorkspace> getWorkspace() {
        std::unique_ptr<LimiterWorkspace> pointer;
        std::lock_guard<hpx::mutex> lock(mutex);
        if (workspaces.empty()) {
            pointer = std::make_unique<LimiterWorkspace>();
            workspaces.push(std::move(pointer));
        }
        pointer = std::move(workspaces.top());
        workspaces.pop();
        return pointer;
    }
    static void recycleWorkspace(std::unique_ptr<LimiterWorkspace>&& pointer) {
        std::lock_guard<hpx::mutex> lock(mutex);
        workspaces.push(std::move(pointer));
    }
    LimiterWorkspace()
      : thisAlpha(theta) {
        theta = std::valarray<Type>(kInteriorVolume);
        for (int field = 0; field < kFieldCount; field++) {
            hiState[field] = std::valarray<Type>(kInteriorVolume);
        }
        for (int dim = 0; dim < dimensionCount; dim++) {
            for (int mode = 0; mode < kModeVolume; mode++) {
                for (int field = 0; field < kFieldCount; field++) {
                    alpha[field][mode][dim] = std::valarray<Type>(kInteriorVolume);
                }
            }
        }
    }
    LimiterWorkspace(LimiterWorkspace const&) = delete;
    LimiterWorkspace(LimiterWorkspace&&) = default;
    LimiterWorkspace& operator=(LimiterWorkspace const&) = delete;
    LimiterWorkspace& operator=(LimiterWorkspace&&) = default;
    State<std::array<std::array<std::valarray<Type>, dimensionCount>, kModeVolume>>
        alpha;    // Limiter factor by field, mode, direction and cell.
    std::array<SquareMatrix<std::valarray<Type>, kFieldCount>, dimensionCount>
        leftEigenvectors;    // Map conserved variables to characteristic amplitudes.
    std::array<SquareMatrix<std::valarray<Type>, kFieldCount>, dimensionCount>
        rightEigenvectors;    // Map limited amplitudes back to conserved variables.
    State<std::valarray<Type>>
        loState;    // Lower mode with two ghost layers along the current axis.
    State<std::valarray<Type>> hiState;       // Higher mode being limited.
    State<std::valarray<Type>> meanState;     // Cell averages for the positivity check.
    State<std::valarray<Type>> slopeState;    // Neighbor differences after minmod limiting.
    std::array<std::bitset<kModeVolume>, dimensionCount>
        wasLimited;                    // Modes with a nonzero power along each axis.
    std::valarray<Type> theta;         // Minimum admissible fraction across all nodes in a cell.
    std::valarray<Type>& thisAlpha;    // Reuses theta before the positivity check.
    std::array<std::valarray<Type>, kNodeSurface>
        surfaceNodes;    // One field on the face quadrature nodes.
    std::array<std::valarray<Type>, kNodeVolume>
        volumeNodes;    // One field on the volume quadrature nodes.
    std::array<State<std::valarray<Type>>, kNodeSurface>
        surfaceState;    // Conserved states on a face.
    std::array<State<std::valarray<Type>>, kNodeVolume>
        volumeState;    // Conserved states inside the cell.
    std::array<std::valarray<Type>, kModeVolume>
        modes;    // Coefficients of the field being transformed.
};

template <typename Type, int dimensionCount, int interiorWidth, int modeCount,
    template <typename> typename State>
hpx::mutex LimiterWorkspace<Type, dimensionCount, interiorWidth, modeCount, State>::mutex{};

template <typename Type, int dimensionCount, int interiorWidth, int modeCount,
    template <typename> typename State>
std::stack<std::unique_ptr<LimiterWorkspace<Type, dimensionCount, interiorWidth, modeCount, State>>>
    LimiterWorkspace<Type, dimensionCount, interiorWidth, modeCount, State>::workspaces{};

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
    static constexpr int kExteriorWidth = kInteriorWidth + 2;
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
    // Only the solver knows the cell storage layout. DG kernels see one pack or scalar.
    template <size_t inputSize>
    static auto transformCells(std::array<std::valarray<Type>, inputSize> const& input,
        auto transform) {
        using Pack = std::experimental::native_simd<Type>;
        constexpr auto kAlignment = std::experimental::element_aligned;
        std::array<Pack, inputSize> values;
        constexpr size_t kOutputSize = std::tuple_size_v<decltype(transform(values))>;
        size_t const count = input[0].size();
        std::array<std::valarray<Type>, kOutputSize> output;
        for (auto& row : output) {
            row.resize(count);
        }
        size_t cell = 0;
        for (; cell + Pack::size() <= count; cell += Pack::size()) {
            for (size_t i = 0; i < inputSize; ++i) {
                values[i].copy_from(&input[i][cell], kAlignment);
            }
            auto const result = transform(values);
            for (size_t i = 0; i < kOutputSize; ++i) {
                result[i].copy_to(&output[i][cell], kAlignment);
            }
        }
        for (; cell < count; ++cell) {
            std::array<Type, inputSize> tail;
            for (size_t i = 0; i < inputSize; ++i) {
                tail[i] = input[i][cell];
            }
            auto const result = transform(tail);
            for (size_t i = 0; i < kOutputSize; ++i) {
                output[i][cell] = result[i];
            }
        }
        return output;
    }

    static auto volumeAnalyze(auto const& input) {
        return transformCells(input, []<typename T>(std::array<T, kNodeVolume> const& x) {
            return dgAnalyze<T, kDimensionCount, kModeCount>(x);
        });
    }

    static auto volumeSynthesize(auto const& input) {
        return transformCells(input, []<typename T>(std::array<T, kModeVolume> const& x) {
            return dgSynthesize<T, kDimensionCount, kModeCount>(x);
        });
    }

    static auto volumeAnalyzeDerivative(int dim, auto const& input) {
        return transformCells(input, [dim]<typename T>(std::array<T, kNodeVolume> const& x) {
            return dgAnalyzeDerivative<T, kDimensionCount, kModeCount>(dim, x);
        });
    }

    static auto surfaceAnalyze(auto const& input) {
        return transformCells(input, []<typename T>(std::array<T, kNodeSurface> const& x) {
            return dgAnalyze<T, kDimensionCount - 1, kModeCount>(x);
        });
    }

    static auto surfaceValues(int face, auto const& input) {
        return transformCells(input, [face]<typename T>(std::array<T, kModeVolume> const& x) {
            auto const trace = dgTrace<T, kDimensionCount, kModeCount>(face, x);
            return dgSynthesize<T, kDimensionCount - 1, kModeCount>(trace);
        });
    }

    static auto surfaceTraceInverse(int face, auto const& input) {
        return transformCells(input, [face]<typename T>(std::array<T, kModeSurface> const& x) {
            return dgTraceInverse<T, kDimensionCount, kModeCount>(face, x);
        });
    }

    using Subgrid = State<std::array<std::valarray<Type>, kModeVolume>>;
    using BndHandle = std::function<hpx::future<Subgrid>()>;
    using LimiterWorkspaceType =
        LimiterWorkspace<Type, kDimensionCount, kInteriorWidth, kModeCount, State>;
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
    static std::gslice const& fluxPlusSlice(int dim) {
        static auto const a = []() {
            std::array<std::gslice, kDimensionCount> v;
            for (int dim = 0; dim < kDimensionCount; dim++) {
                v[dim] = std::gslice(singlePaddedStrides(FaceType(dim, +1))[dim], interiorSizes(),
                    singlePaddedStrides(FaceType(dim, +1)));
            }
            return v;
        }();
        return a[dim];
    }
    static std::gslice const& fluxMinusSlice(int dim) {
        static auto const a = []() {
            std::array<std::gslice, kDimensionCount> v;
            for (int dim = 0; dim < kDimensionCount; dim++) {
                v[dim] = std::gslice(0, interiorSizes(), singlePaddedStrides(FaceType(dim, -1)));
            }
            return v;
        }();
        return a[dim];
    }
    static Subgrid createSubgrid(size_t count) {
        Subgrid grid;
        for (int field = 0; field < kFieldCount; field++) {
            for (int mode = 0; mode < kModeVolume; mode++) {
                grid[field][mode] = std::valarray<Type>(count);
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
        hpx::future<Subgrid> bndFuture = bndHandles_[face]();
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
        Subgrid gState = createSubgrid(kDoublePaddedVolume);
        hpx::future<Subgrid> bndFuture1 = bndHandles_[FaceType(dim, -1)]();
        hpx::future<Subgrid> bndFuture2 = bndHandles_[FaceType(dim, +1)]();
        auto bndSizes = interiorSizes();
        bndSizes[dim] = 1;
        auto const intSlice =
            std::gslice(doublePaddedStrides(dim)[dim], interiorSizes(), doublePaddedStrides(dim));
        auto const bndSlice1 = std::gslice(0, bndSizes, doublePaddedStrides(dim));
        auto const bndSlice2 =
            std::gslice((interiorSizes()[dim] + 1) * doublePaddedStrides(dim)[dim], bndSizes,
                doublePaddedStrides(dim));
        for (int field = 0; field < kFieldCount; field++) {
            for (int mode = 0; mode < kModeVolume; mode++) {
                gState[field][mode][intSlice] = np1State_[field][mode];
            }
        }
        auto const bndState1 = bndFuture1.get();
        auto const bndState2 = bndFuture2.get();
        for (int field = 0; field < kFieldCount; field++) {
            for (int mode = 0; mode < kModeVolume; mode++) {
                gState[field][mode][bndSlice1] = bndState1[field][mode];
                gState[field][mode][bndSlice2] = bndState2[field][mode];
            }
        }
        return gState;
    }
    void initialize(
        std::function<State<Type>(std::array<Type, kDimensionCount> const&)> const& initialState) {
        Type const halfCellWidth = Type(0.5) * cellWidth_;
        State<std::array<std::valarray<Type>, kNodeVolume>> nodalValues =
            makeFilledArray<std::array<std::valarray<Type>, kNodeVolume>, kFieldCount>(
                makeFilledArray<std::valarray<Type>, kNodeVolume>(
                    std::valarray<Type>(kInteriorVolume)));
        for (int node = 0; node < kNodeVolume; node++) {
            auto quadraturePoint = getQuadraturePoint<Type, kDimensionCount, kModeCount>(node);
            auto thisPosition = position_;
            for (int dim = 0; dim < kDimensionCount; dim++) {
                thisPosition[dim] += quadraturePoint[dim] * halfCellWidth;
            }
            for (int i = 0; i < kInteriorVolume; i++) {
                std::array<Type, kDimensionCount> x;
                for (int dim = 0; dim < kDimensionCount; dim++) {
                    x[dim] = thisPosition[dim][i];
                }
                auto const thisState = initialState(x);
                for (int field = 0; field < kFieldCount; field++) {
                    nodalValues[field][node][i] = thisState[field];
                }
            }
        }
        for (int field = 0; field < kFieldCount; field++) {
            np1State_[field] = volumeAnalyze(nodalValues[field]);
        }
    }
    void output(char const* filenameBase, int timeStepNumber, Type const& time) {
        std::string filename =
            std::string(filenameBase) + "." + std::to_string(timeStepNumber) + ".h5";
        writeHdf5<Type, kDimensionCount, kInteriorWidth, kModeCount, State>(
            filename, cellWidth_, np1State_, State<Type>::getFieldNames());
        writeList(std::string(filenameBase) + ".visit", "!NBLOCKS 1\n", filename + ".xmf");
    }
    BndHandle getBoundaryHandle(FaceType face) const {
        return BndHandle([this, face]() {
            return hpx::async([this, face]() {
                auto const dim = face.dimension();
                auto sizes = interiorSizes();
                sizes[dim] = 1;
                size_t const start = (face.direction() < 0) ?
                    size_t(0) :
                    ((interiorSizes()[dim] - 1) * interiorStrides()[dim]);
                std::gslice slice(start, sizes, interiorStrides());
                Subgrid bndState = createSubgrid(kBoundaryVolume);
                for (int field = 0; field < kFieldCount; field++) {
                    for (int mode = 0; mode < kModeVolume; mode++) {
                        bndState[field][mode] = np1State_[field][mode][slice];
                    }
                }
                return bndState;
            });
        });
    }
    Type beginStep() {
        using std::max;
        std::array<Type, kDimensionCount> maximumEigenvalue;
        std::array<State<std::valarray<Type>>, kNodeVolume> stateAtNodes;
        nState_ = np1State_;
        maximumEigenvalue.fill(Type(0));
        for (int field = 0; field < kFieldCount; field++) {
            auto const tmp = volumeSynthesize(np1State_[field]);
            for (int node = 0; node < kNodeVolume; node++) {
                stateAtNodes[node][field] = tmp[node];
            }
        }
        for (int node = 0; node < kNodeVolume; node++) {
            for (int dim = 0; dim < kDimensionCount; dim++) {
                auto const eigenvalues = stateAtNodes[node].eigenvalues(dim);
                for (int i = 0; i < kFieldCount; i++) {
                    std::valarray<Type> const lambda = abs(eigenvalues[i]);
                    maximumEigenvalue[dim] = max(maximumEigenvalue[dim], lambda.max());
                }
            }
        }
        Type maximumEigenvalueSum = Type(0);
        for (int dim = 0; dim < kDimensionCount; dim++) {
            maximumEigenvalueSum += maximumEigenvalue[dim];
        }
        Type const timeStepSize =
            (cellWidth_ * kButcherTable.cfl()) / (Type(2 * kModeCount - 1) * maximumEigenvalueSum);
        return timeStepSize;
    }
    void subStep(Type const& timeStepSize, int stageIndex) {
        for (int field = 0; field < kFieldCount; field++) {
            for (int mode = 0; mode < kModeVolume; mode++) {
                np1State_[field][mode] = nState_[field][mode];
                for (int thisStage = 0; thisStage < stageIndex; thisStage++) {
                    np1State_[field][mode] += kButcherTable.a(stageIndex, thisStage) *
                        stageStates_[thisStage][field][mode];
                }
                stageStates_[stageIndex][field][mode] =
                    std::valarray<Type>(Type(0), kInteriorVolume);
            }
        }
        applyLimiter();
        computeTimeDerivative(timeStepSize, stageStates_[stageIndex]);
    }
    void endStep() {
        for (int field = 0; field < kFieldCount; field++) {
            for (int mode = 0; mode < kModeVolume; mode++) {
                np1State_[field][mode] = nState_[field][mode];
                for (int j = 0; j < kRkStageCount; j++) {
                    np1State_[field][mode] += kButcherTable.b(j) * stageStates_[j][field][mode];
                }
            }
        }
        applyLimiter();
    }
    void applyLimiter() {
        if constexpr (kModeVolume > 1) {
            auto workspace = LimiterWorkspaceType::getWorkspace();
            auto& alpha = workspace->alpha;
            auto& leftEigenvectors = workspace->leftEigenvectors;
            auto& rightEigenvectors = workspace->rightEigenvectors;
            auto& meanState = workspace->meanState;
            auto& wasLimited = workspace->wasLimited;
            auto& loState = workspace->loState;
            auto& hiState = workspace->hiState;
            auto& slopeState = workspace->slopeState;
            auto& theta = workspace->theta;
            auto& surfaceNodes = workspace->surfaceNodes;
            auto& volumeNodes = workspace->volumeNodes;
            auto& surfaceState = workspace->surfaceState;
            auto& volumeState = workspace->volumeState;
            auto& modes = workspace->modes;
            auto& thisAlpha = workspace->thisAlpha;
            for (int field = 0; field < kFieldCount; field++) {
                meanState[field] = np1State_[field][0];
            }
            for (int dim = 0; dim < kDimensionCount; dim++) {
                rightEigenvectors[dim] = meanState.eigenSystem(dim).second;
                leftEigenvectors[dim] = matrixInverse(rightEigenvectors[dim]);
            }
            for (int dim = 0; dim < kDimensionCount; dim++) {
                for (int mode = 0; mode < kModeVolume; mode++) {
                    for (int field = 0; field < kFieldCount; field++) {
                        alpha[field][mode][dim] = std::valarray<Type>(Type(0), kInteriorVolume);
                    }
                }
            }
            for (int polynomialDegree = kModeCount - 1; polynomialDegree > 0; polynomialDegree--) {
                int const begin = binco(polynomialDegree + kDimensionCount - 1, kDimensionCount);
                int const end = binco(polynomialDegree + kDimensionCount, kDimensionCount);
                for (int hiMode = begin; hiMode < end; hiMode++) {
                    auto hiModeIndices = flatToTriangular<kDimensionCount, kModeCount>(hiMode);
                    for (int dim = 0; dim < kDimensionCount; dim++) {
                        if (hiModeIndices[dim] == 0) {
                            continue;
                        }
                        auto loModeIndices = hiModeIndices;
                        loModeIndices[dim]--;
                        auto const loMode =
                            triangularToFlat<kDimensionCount, kModeCount>(loModeIndices);
                        auto gState = createDoublePaddedSubgrid(dim);
                        int const stride = doublePaddedStrides(dim)[dim];
                        std::gslice const intSlice(
                            stride, interiorSizes(), doublePaddedStrides(dim));
                        std::gslice const intPlusSlice(
                            2 * stride, interiorSizes(), doublePaddedStrides(dim));
                        std::gslice const intMinusSlice(
                            0, interiorSizes(), doublePaddedStrides(dim));
                        for (int field = 0; field < kFieldCount; field++) {
                            hiState[field] = gState[field][hiMode][intSlice];
                            loState[field] = gState[field][loMode];
                        }
                        for (int field = 0; field < kFieldCount; field++) {
                            std::valarray<Type> const stateCentral = loState[field][intSlice];
                            std::valarray<Type> const statePlus = loState[field][intPlusSlice];
                            std::valarray<Type> const stateMinus = loState[field][intMinusSlice];
                            slopeState[field] =
                                minmod(std::valarray<Type>(statePlus - stateCentral),
                                    std::valarray<Type>(stateCentral - stateMinus));
                        }
                        slopeState = leftEigenvectors[dim] * slopeState;
                        hiState = leftEigenvectors[dim] * hiState;
                        auto const cLimit = Type(1) / Type(2 * loModeIndices[dim] + 1);
                        for (int field = 0; field < kFieldCount; field++) {
                            hiState[field] = minmod(
                                hiState[field], std::valarray<Type>(slopeState[field] * cLimit));
                        }
                        hiState = rightEigenvectors[dim] * hiState;
                        for (int field = 0; field < kFieldCount; field++) {
                            auto& ref = alpha[field][hiMode][dim];
                            auto const& original = np1State_[field][hiMode];
                            for (int cell = 0; cell < kInteriorVolume; ++cell) {
                                ref[cell] = original[cell] == kZero ?
                                    kZero :
                                    std::max(kZero, hiState[field][cell] / original[cell]);
                            }
                        }
                        wasLimited[dim][hiMode] = true;
                    }
                }
            }
            for (int mode = 1; mode < kModeVolume; mode++) {
                for (int field = 0; field < kFieldCount; field++) {
                    thisAlpha = Type(0);
                    int count = 0;
                    for (int dim = 0; dim < kDimensionCount; dim++) {
                        if (wasLimited[dim][mode]) {
                            thisAlpha += alpha[field][mode][dim];
                            count++;
                        }
                    }
                    thisAlpha /= Type(count);
                    np1State_[field][mode] *= thisAlpha;
                }
            }
            theta = Type(1);
            for (int field = 0; field < kFieldCount; field++) {
                meanState[field] = np1State_[field][0];
            }
            for (FaceType face = FaceType::begin(); face != FaceType::end(); face++) {
                for (int field = 0; field < kFieldCount; field++) {
                    for (int mode = 0; mode < kModeVolume; mode++) {
                        modes[mode] = np1State_[field][mode];
                    }
                    surfaceNodes = surfaceValues(face, modes);
                    for (int node = 0; node < kNodeSurface; node++) {
                        surfaceState[node][field] = surfaceNodes[node];
                    }
                }
                for (int node = 0; node < kNodeSurface; node++) {
                    theta =
                        min(theta, findPositivityPreservingTheta(meanState, surfaceState[node]));
                }
            }
            for (int field = 0; field < kFieldCount; field++) {
                for (int mode = 0; mode < kModeVolume; mode++) {
                    modes[mode] = np1State_[field][mode];
                }
                volumeNodes = volumeSynthesize(modes);
                for (int node = 0; node < kNodeVolume; node++) {
                    volumeState[node][field] = volumeNodes[node];
                }
            }
            for (int node = 0; node < kNodeVolume; node++) {
                theta = min(theta, findPositivityPreservingTheta(meanState, volumeState[node]));
            }
            for (int field = 0; field < kFieldCount; field++) {
                for (int mode = 1; mode < kModeVolume; mode++) {
                    np1State_[field][mode] *= theta;
                }
            }
            LimiterWorkspaceType::recycleWorkspace(std::move(workspace));
        }
    }
    struct FluxWorkspace {
        static hpx::mutex mutex;    // Protects the flux workspace pool.
        static std::stack<std::unique_ptr<FluxWorkspace>>
            workspaces;    // Buffers returned by completed flux calculations.
        static std::unique_ptr<FluxWorkspace> getWorkspace() {
            std::unique_ptr<FluxWorkspace> pointer;
            std::lock_guard<hpx::mutex> lock(mutex);
            if (workspaces.empty()) {
                pointer = std::make_unique<FluxWorkspace>();
                workspaces.push(std::move(pointer));
            }
            pointer = std::move(workspaces.top());
            workspaces.pop();
            return pointer;
        }
        static void recycleWorkspace(std::unique_ptr<FluxWorkspace>&& pointer) {
            std::lock_guard<hpx::mutex> lock(mutex);
            workspaces.push(std::move(pointer));
        }
        State<std::valarray<Type>> tmp;    // Flux at one quadrature node for all cells.
        State<std::array<std::valarray<Type>, kNodeSurface>>
            nodalFlux;    // Riemann flux sampled on faces.
        State<std::array<std::valarray<Type>, kNodeVolume>>
            volumeFlux;    // Physical flux sampled inside cells.
        std::array<std::valarray<Type>, kModeSurface>
            pModalFaceFlux;    // Positive face coefficients.
        std::array<std::valarray<Type>, kModeSurface>
            mModalFaceFlux;    // Negative face coefficients.
        std::array<std::valarray<Type>, kModeSurface>
            modalFlux;                                          // Projected flux on all interfaces.
        std::array<std::valarray<Type>, kNodeSurface> left;     // Left trace at the face nodes.
        std::array<std::valarray<Type>, kNodeSurface> right;    // Right trace at the face nodes.
        std::array<std::valarray<Type>, kModeVolume>
            pModalVolumeFlux;    // Lifted flux on the positive side.
        std::array<std::valarray<Type>, kModeVolume>
            mModalVolumeFlux;    // Lifted flux on the negative side.
        std::array<std::valarray<Type>, kModeVolume>
            volumeModes;    // Modal coefficients for one conserved field.
        std::array<std::valarray<Type>, kNodeVolume>
            volumeNodes;    // Samples of the current field.
        std::array<std::valarray<Type>, binco(kModeCount + kDimensionCount - 2, kDimensionCount)>
            source;
        std::array<State<std::valarray<Type>>, kNodeSurface>
            lState;    // Left states for the Riemann solve.
        std::array<State<std::valarray<Type>>, kNodeSurface>
            rState;    // Right states for the Riemann solve.
        std::array<State<std::valarray<Type>>, kNodeVolume>
            volumeState;    // Volume states for the physical flux.
        Subgrid lModes;     // Left block with a ghost layer.
        Subgrid rModes;     // Right block with a ghost layer.
    };
    void computeTimeDerivative(Type timeStepSize, Subgrid& stageState) {
        auto workspace = FluxWorkspace::getWorkspace();
        auto& pModalFaceFlux = workspace->pModalFaceFlux;
        auto& mModalFaceFlux = workspace->mModalFaceFlux;
        auto& pModalVolumeFlux = workspace->pModalVolumeFlux;
        auto& mModalVolumeFlux = workspace->mModalVolumeFlux;
        auto& nodalFlux = workspace->nodalFlux;
        auto& modalFlux = workspace->modalFlux;
        auto& lState = workspace->lState;
        auto& rState = workspace->rState;
        auto& left = workspace->left;
        auto& right = workspace->right;
        auto& tmpState = workspace->tmp;
        auto& volumeNodes = workspace->volumeNodes;
        auto& volumeModes = workspace->volumeModes;
        auto& volumeState = workspace->volumeState;
        auto& volumeFlux = workspace->volumeFlux;
        auto& lModes = workspace->lModes;
        auto& rModes = workspace->rModes;
        auto& source = workspace->source;
        Type const lambda = Type(2) * timeStepSize / cellWidth_;
        {
            for (int dim = 0; dim < kDimensionCount; dim++) {
                lModes = createSinglePaddedSubgrid(FaceType(dim, -1));
                rModes = createSinglePaddedSubgrid(FaceType(dim, +1));
                for (int field = 0; field < kFieldCount; field++) {
                    left = surfaceValues(FaceType(dim, +1), lModes[field]);
                    right = surfaceValues(FaceType(dim, -1), rModes[field]);
                    for (int node = 0; node < kNodeSurface; node++) {
                        lState[node][field] = left[node];
                        rState[node][field] = right[node];
                    }
                }
                for (int node = 0; node < kNodeSurface; node++) {
                    tmpState = solveRiemannProblem(lState[node], rState[node], dim);
                    for (int field = 0; field < kFieldCount; field++) {
                        nodalFlux[field][node] = tmpState[field];
                    }
                }
                for (int field = 0; field < kFieldCount; field++) {
                    modalFlux = surfaceAnalyze(nodalFlux[field]);
                    for (int mode = 0; mode < kModeSurface; mode++) {
                        pModalFaceFlux[mode] =
                            std::valarray<Type>(modalFlux[mode][fluxPlusSlice(dim)]);
                        mModalFaceFlux[mode] =
                            std::valarray<Type>(modalFlux[mode][fluxMinusSlice(dim)]);
                    }
                    pModalVolumeFlux = surfaceTraceInverse(FaceType(dim, +1), pModalFaceFlux);
                    mModalVolumeFlux = surfaceTraceInverse(FaceType(dim, -1), mModalFaceFlux);
                    for (int mode = 0; mode < kModeVolume; mode++) {
                        stageState[field][mode] -=
                            lambda * (pModalVolumeFlux[mode] - mModalVolumeFlux[mode]);
                    }
                }
            }
        }
        if constexpr (kModeCount > 1) {
            for (int dim = 0; dim < kDimensionCount; dim++) {
                for (int field = 0; field < kFieldCount; field++) {
                    for (int mode = 0; mode < kModeVolume; mode++) {
                        volumeModes[mode] = np1State_[field][mode];
                    }
                    volumeNodes = volumeSynthesize(volumeModes);
                    for (int node = 0; node < kNodeVolume; node++) {
                        volumeState[node][field] = std::move(volumeNodes[node]);
                    }
                }
                for (int node = 0; node < kNodeVolume; node++) {
                    tmpState = volumeState[node].flux(dim);
                    for (int field = 0; field < kFieldCount; field++) {
                        volumeFlux[field][node] = std::move(tmpState[field]);
                    }
                }
                for (int field = 0; field < kFieldCount; field++) {
                    int const loModeVolume =
                        binco(kModeCount + kDimensionCount - 2, kDimensionCount);
                    source = volumeAnalyzeDerivative(dim, volumeFlux[field]);
                    for (int loMode = 0; loMode < loModeVolume; loMode++) {
                        auto modeIndices =
                            flatToTriangular<kDimensionCount, kModeCount - 1>(loMode);
                        modeIndices[dim]++;
                        auto const hiMode =
                            triangularToFlat<kDimensionCount, kModeCount>(modeIndices);
                        stageState[field][hiMode] += lambda * source[loMode];
                    }
                }
            }
        }
        FluxWorkspace::recycleWorkspace(std::move(workspace));
    }
};

template <typename T, int dimensions, int width, int innerSize, typename RK,
    template <typename, int> typename S>
hpx::mutex HyperSubgrid<T, dimensions, width, innerSize, RK, S>::FluxWorkspace::mutex;

template <typename T, int dimensions, int width, int innerSize, typename RK,
    template <typename, int> typename S>
std::stack<
    std::unique_ptr<typename HyperSubgrid<T, dimensions, width, innerSize, RK, S>::FluxWorkspace>>
    HyperSubgrid<T, dimensions, width, innerSize, RK, S>::FluxWorkspace::workspaces;
