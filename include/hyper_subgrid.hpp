// Advance a DG block with periodic boundaries, limiting and explicit Runge–Kutta stages.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <functional>
#include <span>
#include <stdexcept>
#include <string>
#include <valarray>

#include <hpx/future.hpp>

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
    Quadrature rule = Quadrature::gaussLegendre, Degree degree = Degree::total>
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
    static constexpr int kModeVolume = kModeSize<kDimensionCount, kModeCount, degree>;
    static constexpr int kModeSurface = kModeSize<kDimensionCount - 1, kModeCount, degree>;
    static constexpr int kNodeVolume = kNodeSize<kDimensionCount, kModeCount, rule>;
    static constexpr int kNodeSurface = kNodeSize<kDimensionCount - 1, kModeCount, rule>;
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

    struct InvalidMean : std::runtime_error {
        InvalidMean()
          : std::runtime_error("Hydro requires positive cell averages of density, energy and tau") {}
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
            bndHandles_[face] = boundaryHandle<true>(face.flip());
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
        Type const halfCellWidth = Type(0.5) * cellWidth_;
        State<std::array<std::valarray<Type>, kNodeVolume>> nodalValues;
        for (auto& field : nodalValues) {
            for (auto& node : field) {
                node.resize(kInteriorVolume);
            }
        }
        for (int node = 0; node < kNodeVolume; node++) {
            auto const quadraturePoint =
                getQuadraturePoint<Type, kDimensionCount, kModeCount, rule>(node);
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
                    dgAnalyzeInPlace<V, kDimensionCount, kModeCount, rule, degree>(nodes));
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
        return boundaryHandle<false>(face);
    }

private:
    template <bool forPadding>
    auto boundaryHandle(FaceType const face) const {
        return [this, face](int const modes = kModeVolume) {
            return hpx::async([this, face, modes]() {
                auto const dim = face.dimension();
                auto const edge =
                    kInterior.slice(dim, face.direction() < 0 ? 0 : kInteriorWidth - 1);
                auto const slice = storageSlice(kInterior, edge);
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
    Type beginStep() {
        using std::abs;
        using std::max;
        nState_ = np1State_;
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
    // A coupled integrator can solve its local source between forming the
    // stage state and evaluating transport.
    Subgrid& prepareStage(int stageIndex) {
        combineStages(stageIndex, [stageIndex](int j) { return kButcherTable.a(stageIndex, j); });
        return np1State_;
    }
    // Forward any uniform face data (e.g. optical depth) to the state's Riemann solver.
    Subgrid& stageDerivative(Type const& timeStepSize, int stageIndex, auto const&... faceData) {
        computeTimeDerivative(timeStepSize, stageStates_[stageIndex], false, faceData...);
        return stageStates_[stageIndex];
    }
    template <bool useLimiter = true>
    Subgrid& subStep(Type const& timeStepSize, int stageIndex, auto const&... faceData) {
        prepareStage(stageIndex);
        if constexpr (useLimiter) {
            // This stage's increment is still free for the limiter's directional sums.
            limit(stageStates_[stageIndex]);
        }
        return stageDerivative(timeStepSize, stageIndex, faceData...);
    }
    template <bool useLimiter = true>
    Subgrid& endStep() {
        combineStages(kRkStageCount, [](int j) { return kButcherTable.b(j); });
        if constexpr (useLimiter) {
            limit(stageStates_.back());
        }
        if constexpr (requires { np1State_.getTau(); }) {
            synchronizeTau<useLimiter>(stageStates_.back());
        }
        return np1State_;
    }
    void applyLimiter() {
        if constexpr (kModeVolume > 1) {
            auto scratch = createSubgrid(kInteriorVolume);
            limit(scratch);
        } else {
            checkMeans();
        }
    }

    // Stage zero rebuilds the state from the snapshot saved by beginStep().
    Type advanceHydro(Type time, Type finalTime) {
        Type dt = std::min(beginStep(), finalTime - time);
        while (time + dt > time) {
            int stage = 0;
            try {
                for (; stage < kRkStageCount; ++stage) {
                    subStep(dt, stage);
                }
                endStep();
                return dt;
            } catch (InvalidMean const &) {
                if (stage == 0) {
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
            DgKernels<V, kDimensionCount, kModeCount, rule, degree>::synthesize(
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
            dgSynthesizeInPlace<V, kDimensionCount - 1, kModeCount, rule, degree>(nodes[field]);
        }
        return nodes;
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

    void checkMeans() const {
        if constexpr (requires { np1State_.getTau(); }) {
            forEachSimd<Type>(kInterior, [&]<typename V>(auto const &point) {
                size_t const i = kInterior.flatten(point);
                State<V> mean;
                mean.setDensity(cell_simd::load<V>(np1State_.getDensity()[0], i));
                mean.setEnergy(cell_simd::load<V>(np1State_.getEnergy()[0], i));
                mean.setTau(cell_simd::load<V>(np1State_.getTau()[0], i));
                if (!mean.sanityCheck()) {
                    throw InvalidMean();
                }
            });
        }
    }

    // The degree-(order - 1) tensor basis is nonnegative and sums to one.
    // Only one scalar field's control net is needed at a time.
    template <typename V, size_t count>
    static V bernsteinMinimum(std::array<V, count> const &modes) {
        using std::min;
        std::array<V, kSquareSize<kDimensionCount, kModeCount>> net;
        DgModalKernels<V, kDimensionCount, kModeCount, degree>::legendre2Bernstein(
            std::span(modes).template first<kModeVolume>(), net);
        V minimum = net[0];
        for (size_t j = 1; j < net.size(); ++j) {
            minimum = min(minimum, net[j]);
        }
        return minimum;
    }

    // A three-point maximum along each periodic axis includes all 3^D neighbors.
    // The last stage is spent, so its mean rows can hold the intermediate maxima.
    template <bool useLimiter>
    void synchronizeTau(Subgrid& scratch) {
        auto const* energy = &np1State_.getEnergy()[0];
        for (int d = 0; d < kDimensionCount; ++d) {
            auto& maximum = scratch[d % 2][0];
            int const stride = kInterior.strides()[d];
            int const span = kInteriorWidth * stride;
            for (int i = 0; i < kInteriorVolume; ++i) {
                int const offset = i % span;
                int const lo = i - stride + (offset < stride ? span : 0);
                int const hi = i + stride - (offset >= span - stride ? span : 0);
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
            dgAnalyzeInPlace<V, kDimensionCount, kModeCount, rule, degree>(tau);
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

    void limit(Subgrid& alpha) {
        using std::min;
        checkMeans();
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
                } else {
                    auto const constrain = [&](auto const& nodes) {
                        for (size_t node = 0; node < nodes[0].size(); ++node) {
                            theta =
                                min(theta, findPositivityPreservingTheta(mean, nodeState(nodes, node)));
                        }
                    };
                    auto const read = [&](int field) -> auto const& { return modes[field]; };
                    if constexpr (rule == Quadrature::gaussLegendre) {
                        for (FaceType face = FaceType::begin(); face != FaceType::end(); ++face) {
                            constrain(faceNodes<V>(read, face));
                        }
                    }
                    constrain(volumeNodes<V>(read));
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
                    dgAnalyzeInPlace<V, kDimensionCount - 1, kModeCount, rule, degree>(left[field]);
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
                            dgAnalyzeDerivativeInPlace<V, kDimensionCount, kModeCount, rule, degree>(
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
