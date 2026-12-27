// Advance a uniform DG block or a rectangular AMR patch with Runge–Kutta or ADER.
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
#include <utility>
#include <valarray>

#include <hpx/future.hpp>

#include "abel_dg.hpp"
#include "ader.hpp"
#include "amr_motion.hpp"
#include "amr_simd.hpp"
#include "box.hpp"
#include "checkpoint.hpp"
#include "container_arithmetic.hpp"
#include "cuda_hydro_cache.hpp"
#ifdef ASTROTIGER_CUDA
#include "cuda_hydro.hpp"
#endif
#include "cuda_radiation.hpp"
#include "dg/dg_m1.hpp"
#include "dg/dg_transforms.hpp"
#include "euler_moments.hpp"
#include "euler_state.hpp"
#include "face.hpp"
#ifdef ASTROTIGER_REACTIVE_HYDRO
#include "nuclear_dg.hpp"
#endif
#include "runge_kutta.hpp"
#include "silo_output.hpp"
#include "simd.hpp"
#include "species.hpp"
#include "species_ader.hpp"
#ifdef ASTROTIGER_CUDA
#include "species_faces.hpp"
#include "species_positivity.hpp"
#include "species_volume.hpp"
#endif
#include "stellar_composition.hpp"
#include "transverse_shocks.hpp"

template <typename V>
inline V minmod(V const& a, V const& b) {
    using std::abs;
    using std::copysign;
    using std::min;
    V const half(0.5f);
    return (copysign(half, a) + copysign(half, b)) * min(abs(a), abs(b));
}

namespace amr {
template <typename, int, template <typename, int> class>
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

struct PeriodicDomain {
    static constexpr bool physical(int) {
        return false;
    }
};

template <typename Scalar, int dimensionCount, int interiorWidth, int modeCount,
    typename Integrator, template <typename, int> typename StateTemplate,
    Degree degree = Degree::total, typename PressureLimiter = void,
    typename ShockControl = TransverseShocks<dimensionCount>, typename Domain = PeriodicDomain,
    bool useMomentLimiter = interiorWidth == 0 || std::is_same_v<Integrator, Ader>>
struct HyperSubgrid : private SubgridShape<dimensionCount, interiorWidth> {
    template <typename, int, template <typename, int> class>
    friend class amr::HydroImpl;
    [[no_unique_address]] Domain domain;
    using Type = Scalar;
    using RungeKutta = Integrator;
    template <typename T>
    using State = StateTemplate<T, dimensionCount>;
    static constexpr int kDimensionCount = dimensionCount;
    static constexpr int kInteriorWidth = interiorWidth;
    static constexpr int kModeCount = modeCount;

private:
    static constexpr bool kAder = std::is_same_v<Integrator, Ader>;
    static_assert(!useMomentLimiter || requires { typename State<Type>::PrimitiveJumps; },
        "The hierarchical moment limiter requires Euler hydrodynamics");
    static_assert(!useMomentLimiter || std::is_same_v<Domain, PeriodicDomain>,
        "The moment limiter needs periodic neighbors or AMR-supplied ghost cells");
    static constexpr bool kComponentBasis = requires { typename State<Type>::ComponentBasis; };
    static constexpr bool kHelmholtz = requires { requires State<Type>::kHelmholtz; };
    static constexpr bool kSRHD = requires { requires State<Type>::kSRHD; };
    static_assert(!kAder || useMomentLimiter);
    static_assert(interiorWidth != 0 || useMomentLimiter || kSRHD || kHelmholtz);
    static constexpr bool kMHD = requires { requires State<Type>::kMHD; };
    static constexpr bool kGray = requires { State<Type>::kMomentOrder; };
    static constexpr bool kSource = requires(Domain d) { d.work; };
    static constexpr bool kPhysical = !std::is_same_v<Domain, PeriodicDomain>;
    static constexpr bool kM1 = requires { requires State<Type>::kM1; };
    // The AMR limiter reads transferred polynomials and does not exchange shock flags.
    static constexpr bool kShockControl = !useMomentLimiter && kDimensionCount > 1 &&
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
    using SubgridShape<dimensionCount, interiorWidth>::interior;
    static constexpr RungeKutta kButcherTable{};
    static constexpr int kLowerModes = kDerivativeSize<kDimensionCount, kModeCount, degree>;
    using ModeTable = DgModeTable<Type, kDimensionCount, kModeCount, degree>;
    using Moments = euler::Moments<Type, kDimensionCount, ModeTable>;
#ifdef ASTROTIGER_CUDA
    // A mortar-only export is insufficient for a source-free ADER drift.
    static constexpr bool kPredictorMeans = requires {
        requires astro_cuda::hydro::Batch<kDimensionCount, false>::exportsMomentumMeans;
    };
#endif
    using Subgrid = State<std::array<std::valarray<Type>, kModeVolume>>;
    using FaceType = Face<kDimensionCount>;

public:
    // A coupled stage can reject an inadmissible material predictor
    // through the same retry path as an inadmissible radiation mean.
    struct InvalidMean : std::runtime_error {
        using std::runtime_error::runtime_error;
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
    static constexpr bool kMovingPatch = interiorWidth == 0 && kDimensionCount == 3 && !kSRHD && !kHelmholtz;
    struct NoMotion {};
    [[no_unique_address]] std::conditional_t<kMovingPatch, amr::PatchMotion, NoMotion> motion_{};

    // Dispatch once per pack. Fixed grids and zero omega keep the original flux arithmetic.
    template <typename V>
    void withMotion(size_t i, auto const& apply, amr::RotationSample<kModeCount> sample = {}) const {
        if constexpr (kMovingPatch) {
            if (motion_.omega.rotating()) {
                apply(amr::CellMotion<V, kModeCount>(motion_, interior, i, cellWidth_, sample));
                return;
            }
        }
        apply(nullptr);
    }

    Type cellWidth_;      // Physical width of one cell.
    struct NoBatch {};
    static constexpr bool kCudaM1 = interiorWidth > 0 && kModeCount == 3 && degree == Degree::total &&
        !kPhysical && (kDimensionCount == 2 || kDimensionCount == 3) &&
        std::is_same_v<State<Type>, RadiationState<double, kDimensionCount>>;
    [[no_unique_address]] std::conditional_t<(interiorWidth > 0) && kModeCount == 3 &&
        (dimensionCount == 2 || dimensionCount == 3) && !kPhysical && !kMHD && !kM1 && !kGray,
        astro_cuda::hydro::Cache<dimensionCount, kSRHD>,
        std::conditional_t<kCudaM1, astro_cuda::M1Cache<dimensionCount>, NoBatch>> cudaBatch_;
    Subgrid np1State_;    // Current stage or completed step.
    Subgrid nState_;      // Cell modes at the beginning of the step.
    // An active ADER cell keeps one polynomial through the face corrector.
    // Once the level completes, reuse the storage for limiter corrections.
    using SpaceTime = State<std::array<std::valarray<Type>,
        kModeSize<kDimensionCount + 1, kModeCount, degree>>>;
    [[no_unique_address]] std::conditional_t<kAder, SpaceTime, std::array<Type, 0>> spaceTime_;
    [[no_unique_address]] std::array<Subgrid, kRkStageCount>
        stageStates_;    // Time increments for each Runge–Kutta stage.
    // Only CT initialization and prescribed boundary traces require stored centers.
    [[no_unique_address]] std::array<std::valarray<Type>, kMHD || kPhysical ? kDimensionCount : 0>
        position_;

    static constexpr bool kSpecies = std::is_same_v<Type, double> &&
        (kSRHD || kHelmholtz || requires { typename State<Type>::PrimitiveJumps; });
    species::Block species_;
    static constexpr bool kAbel = std::is_same_v<State<Type>, EulerStateHLLC<double, dimensionCount>>;
#ifdef ASTROTIGER_REACTIVE_HYDRO
    static constexpr bool kReactive = kAbel || kHelmholtz;
#else
    static constexpr bool kReactive = kAbel;
#endif
    static bool reacting() {
        if constexpr (kAbel)
            return getOptions().abel.hydro;
#ifdef ASTROTIGER_REACTIVE_HYDRO
        if constexpr (kHelmholtz)
            return getOptions().burn.hydro;
#endif
        return false;
    }

    struct NoHeat {};
    [[no_unique_address]] std::conditional_t<kReactive, double, NoHeat> sourceHeat_{};

    double halfSourceStep(double step, int substeps = 0) requires(kReactive) {
        double heat = 0.;
        if constexpr (kAbel) {
            heat = abel::react<dimensionCount, modeCount, degree, InvalidMean>(
                np1State_, species_, 0.5 * step, substeps != 0);
            checkMeans();
            if constexpr (kModeVolume > 1) {
                // As in updateTau, bound projected values between quadrature
                // nodes. Only E and tau changed, so leave rho and momentum alone.
                forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
                    size_t const i = interior.flatten(point);
                    for (int f = kDimensionCount + 1; f < kFieldCount; ++f) {
                        auto& field = np1State_[f];
                        auto const modes = cell_simd::load<V>(field, i);
                        V const theta = State<V>::positiveTheta(modes[0], bernsteinMinimum(modes));
                        if (!std::experimental::all_of(theta == V(kOne))) {
                            for (int m = 1; m < kModeVolume; ++m)
                                cell_simd::store(field[m], i, theta * modes[m]);
                        }
                    }
                });
            }
        }
#ifdef ASTROTIGER_REACTIVE_HYDRO
        if constexpr (kHelmholtz) {
            heat = nuclear::react<dimensionCount, modeCount, degree, InvalidMean>(
                np1State_, species_, 0.5 * step, substeps != 0);
            // The source may not erase gas modes to rescue its own failed solve.
            checkPlasma(np1State_, interior, species_, [](auto, auto const&) { throw InvalidMean(); });
        }
#endif
        if (substeps && step / substeps > estimateTimeStep())
            throw InvalidMean("Post-reaction CFL violation");
        return heat;
    }
#ifdef ASTROTIGER_CUDA
    static constexpr bool kSpeciesDevice = kSpecies && kDimensionCount <= 3 &&
        degree == Degree::total && kModeCount <= 3;
    struct SpeciesDevice {
        astro_cuda::species_device::Faces faces;
        astro_cuda::species_device::Volume<dimensionCount, modeCount, kAder> volume;
        bool active = false;
    };
    [[no_unique_address]] std::conditional_t<kSpeciesDevice, SpeciesDevice, NoBatch> deviceSpecies_;

    static constexpr auto composition = [](auto &grid) -> auto & { return grid.species_; };

    void startUniformMixture(auto &batch, auto &grids) {
        if (species_.count > 1)
            species_.begin(kDimensionCount);
        batch.beginMassFluxes(species_.count > 1);
        batch.setMixture(species_.count, kAder, false);
        batch.startMixture(grids, composition, kAder);
    }

    void finishUniformMixture(auto &batch, auto &grids) {
        batch.finishMixture(grids, composition, kAder ? -1 : 2);
        batch.exportUniformTransfers(species_);
    }

    void beginSpeciesTransport() {
        if constexpr (kSpeciesDevice) {
            auto& work = deviceSpecies_;
            work.active = species_.started && astro_cuda::enabled(species_.density.size());
            if (work.active)
                work.faces.template begin<dimensionCount, modeCount, degree, kAder>(
                    species_.cells, species_.count);
        }
    }

    void finishSpeciesTransport(Type scale) {
        if constexpr (kSpeciesDevice) {
            if (deviceSpecies_.active)
                deviceSpecies_.faces.template finish<dimensionCount, modeCount, degree, kAder>(
                    species_, scale);
        }
    }
#endif

    species::Field const& stageSpecies() const {
        return species_.started ? species_.trial : static_cast<species::Field const&>(species_);
    }

    template <typename V>
    static auto plasmaNodes(species::Field const& field, size_t i) requires(kHelmholtz) {
        return stellar_eos::projectPlasma<V, kNodeVolume>([&](int s) {
            return dgSynthesize<V, kDimensionCount, kModeCount, kSolverQuadrature, degree>(
                field.template load<V, kModeVolume>(s, i));
        });
    }

    template <typename V>
    static auto plasmaMean(species::Field const& field, size_t i) requires(kHelmholtz) {
        return stellar_eos::projectPlasma<V, 1>([&](size_t s) {
            return std::array{cell_simd::load<V>(&field.density[s * field.cells + i])};
        });
    }

    [[no_unique_address]] std::array<int, (interiorWidth > 0) ? dimensionCount : 0> origin_{};

    void updateCenters()
        requires(interiorWidth > 0 && (kMHD || kPhysical))
    {
        forEach(interior, [&](auto const& point) {
            size_t const i = interior.flatten(point);
            for (int d = 0; d < kDimensionCount; ++d) {
                position_[d][i] = (Type(origin_[d]) + Type(point[d]) + kHalf) * cellWidth_;
            }
        });
    }

    // The DG surface integral uses the same mass-flux polynomial and
    // orientation as the fluid lift. Sample lanes individually on periodic
    // strips where the rightmost lane can wrap back to the first cell.
    template <bool spaceTime = false>
    void recordMass(int d, size_t slot, auto const& flux, size_t left, size_t right, Type scale,
        int boundary = 0) {
        if constexpr (kSpecies) {
            species_.record(d, slot, flux[kDimensionCount][0]);
            if (!species_.started)
                return;
            using V = std::remove_cvref_t<decltype(flux[0][0])>;
            constexpr int D = kDimensionCount;
            constexpr int F = D - 1 + spaceTime;
            constexpr int M = kModeSize<F + 1, kModeCount, degree>;
            constexpr int H = kModeSize<F, kModeCount, degree>;
            int dim = d;
            if constexpr (interiorWidth > 0)
                if (d == D)
                    dim = int(slot / (interior.volume() / kInteriorWidth));
            auto& b = species_;
            auto const& input = spaceTime ? b.increments[0] : b.trial;
            auto& derivative = spaceTime ? b.trial : b.increments[b.stage];
            auto const lane = [&](size_t j) {
                size_t const l = left + j;
                size_t r = right + j;
                if constexpr (interiorWidth > 0 && !spaceTime) {
                    if (!boundary && dim == kLast && (r % interiorWidth == 0))
                        r -= interiorWidth;
                }
                std::array<double, H> mass;
                for (int m = 0; m < H; ++m) {
                    if constexpr (std::experimental::is_simd_v<V>)
                        mass[m] = flux[D][m][j];
                    else
                        mass[m] = flux[D][m];
                }
#ifdef ASTROTIGER_CUDA
                if constexpr (kSpeciesDevice) {
                    if (deviceSpecies_.active) {
                        deviceSpecies_.faces.record(dim, d * b.cells + slot + j, l, r, boundary, mass);
                        return;
                    }
                }
#endif
                auto const trace = [&](int s, bool fromLeft) {
                    int const side = boundary ? boundary : fromLeft ? 1 : -1;
                    return dgTrace<double, F + 1, kModeCount, degree>(
                        dg::toFace(dim + spaceTime, side),
                        input.template load<double, M>(s, fromLeft ? l : r));
                };
                auto const apply = [&](int s, auto const& modal) {
                    std::array<double, kModeSurface> integral;
                    for (int m = 0; m < kModeSurface; ++m) {
                        if constexpr (spaceTime)
                            integral[m] = modal[ader::Basis<D - 1, kModeCount, degree>::average[m]];
                        else
                            integral[m] = modal[m];
                    }
                    b.transfer(d, slot + j)[s] += b.weight * integral[0];
                    if (boundary >= 0)
                        derivative.add(s, l,
                            dgLift<double, D, kModeCount, degree>(dg::toFace(dim, 1), integral),
                            -scale);
                    if (boundary <= 0)
                        derivative.add(s, r,
                            dgLift<double, D, kModeCount, degree>(dg::toFace(dim, -1), integral),
                            scale);
                };
                auto const mean = [&](int s, bool fromLeft) {
                    return b.initial().density[s * b.cells + (fromLeft ? l : r)];
                };
                species::splitFlux<F, kModeCount, degree>(b.count, mass, trace, mean, apply);
            };
            if constexpr (std::experimental::is_simd_v<V>) {
                for (size_t j = 0; j < V::size(); ++j)
                    lane(j);
            } else {
                lane(0);
            }
        }
    }

    void advectSpecies()
        requires(interiorWidth > 0)
    {
        if constexpr (kSpecies) {
            if (species_.count) {
                auto const blocks = [&](auto const& f) { f(species_, np1State_.getDensity()[0]); };
                auto const faces = [&](auto const& visit) {
                    species_.template faces<true>(
                        interior, true, [&](int d) { return domain.physical(d); }, visit);
                };
                auto const validate = [&] { checkSpeciesEndpoint(); };
#ifdef ASTROTIGER_CUDA
                if constexpr (kSpeciesDevice) {
                    if (species_.deviceStages || (species_.count > 1 &&
                            astro_cuda::enabled(species_.density.size()))) {
                        astro_cuda::species_device::advect(
                            species_.count, blocks, faces, false, species::Local{}, validate, [&] {
                                astro_cuda::species_device::limit<kDimensionCount, kModeCount, degree>(
                                    species_.trial, species_.count, np1State_.getDensity());
                            });
                        return;
                    }
                }
#endif
                species::advect(species_.count, blocks, faces, false, species::Local{}, validate);
                species_.template limit<kDimensionCount, kModeCount, degree>(
                    species_.count, np1State_.getDensity());
            }
        }
    }

    void allocate(Subgrid* transferred = nullptr) {
        if (transferred) {
            np1State_.swap(*transferred);
        } else {
            np1State_ = createSubgrid(interior.volume());
        }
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
        if constexpr (kMHD && kPhysical && kDimensionCount > 1) {
            if (ct_) {
                throw std::invalid_argument("Multidimensional CT requires periodic boundaries");
            }
        }
        allocate();
        if constexpr (kMHD || kPhysical) {
            position_ = makeFilledArray<std::valarray<Type>, kDimensionCount>(
                std::valarray<Type>(interior.volume()));
            updateCenters();
        }
    }

    // Regridding already projected each mode. Adopt those buffers before
    // allocating the stage and predictor storage for this new shape.
    HyperSubgrid(CellBox const& region, Type h, Subgrid* transferred = nullptr)
        requires(interiorWidth == 0)
      : cellWidth_(h) {
        typename CellBox::Point lengths;
        for (int d = 0; d < kDimensionCount; ++d) {
            if (region.span(d) <= 0 || region.span(d) > std::numeric_limits<int>::max()) {
                throw std::invalid_argument("Invalid patch extent");
            }
            lengths[d] = int(region.span(d));
            if constexpr (kMovingPatch) {
                motion_.origin[d] = region.lowerBound(d);
            }
        }
        interior = CellBox(lengths);
        if (transferred) {
            for (auto const& field : *transferred) {
                for (auto const& mode : field) {
                    if (mode.size() != size_t(interior.volume())) {
                        throw std::invalid_argument("Inconsistent transferred patch shape");
                    }
                }
            }
        }
        allocate(transferred);
    }

    Subgrid createSinglePaddedSubgrid(FaceType face)
        requires(interiorWidth > 0)
    {
        auto bndFuture = boundaryHandle<true>(face)(kModeVolume);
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
                    Type const center = (Type(origin[dim]) + Type(point[dim]) + kHalf) * cellWidth_;
                    if constexpr (interiorWidth > 0 && (kMHD || kPhysical)) {
                        // CT and prescribed traces must use the same shifted
                        // centers as the fluid, including on reinitialization.
                        if (node == 0)
                            position_[dim][i] = center;
                    }
                    x[dim] = center + quadraturePoint[dim] * halfCellWidth;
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
        if constexpr (kMHD) {
            if (ct_) {
                ct_.initialize(cellWidth_, position_, initialState, np1State_);
            }
        }
        if constexpr (interiorWidth > 0)
            origin_ = origin;
        if (species_.count)
            species_ = {};
        if constexpr (kHelmholtz) {
            auto const& h = getOptions().hydro;
            if (h.localPlasma()) {
                int const width = interiorWidth ? interiorWidth : int(std::lround(1 / cellWidth_));
                auto const stride = interior.strides()[0];
                species_.resize(h.species, interior.volume(), kModeVolume);
                species_.template initialize<dimensionCount, kModeCount, degree>(
                    np1State_.getDensity(), [&](size_t i, auto const&, auto fractions) {
#ifdef ASTROTIGER_REACTIVE_HYDRO
                        nuclear::initializeMixture(
                            (interiorWidth ? 0 : origin[0]) + int(i / stride), width, fractions);
#else
                        species::bands((interiorWidth ? 0 : origin[0]) + int(i / stride), width, fractions);
#endif
                    }, true);
            }
        }
        enforceRealizability();
        resetStepData(kZero);
    }
    // Supply a pointwise mixture after initializing the fluid. The callback
    // fills a zeroed span of mass fractions at the given physical position.
    void initializeSpecies(int count, auto const& mixture)
        requires(interiorWidth > 0 && kSpecies)
    {
        if constexpr (kHelmholtz) {
            if (getOptions().hydro.localPlasma() && count != getOptions().hydro.species)
                throw std::invalid_argument("Species count differs from the local EOS composition");
        }
        species::Block next;
        next.resize(count, interior.volume(), kModeVolume);
        auto const stride = interior.strides();
        next.initialize<dimensionCount, kModeCount, degree>(
            np1State_.getDensity(),
            [&](size_t i, auto const& xi, auto fractions) {
                std::array<double, dimensionCount> x;
                for (int d = 0; d < dimensionCount; ++d) {
                    double const offset = i / stride[d] % interiorWidth + 0.5 * (1. + xi[d]);
                    x[d] = (origin_[d] + offset) * cellWidth_;
                }
                mixture(x, fractions);
            },
            false);
        species_ = std::move(next);
    }

    void initializeSpecies(int count)
        requires(interiorWidth > 0 && kSpecies)
    {
        if constexpr (kHelmholtz) {
            if (getOptions().hydro.localPlasma() && count != getOptions().hydro.species)
                throw std::invalid_argument("Species count differs from the local EOS composition");
        }
        species::Block next;
        next.resize(count, interior.volume(), kModeVolume);
        size_t const stride = interior.strides()[0];
        next.initialize<dimensionCount, kModeCount, degree>(
            np1State_.getDensity(),
            [&](size_t i, auto const&, auto fractions) {
                species::bands(int(i / stride), interiorWidth, fractions);
            },
            true);
        species_ = std::move(next);
    }

    std::span<double const> speciesModes() const {
        return species_.higher;
    }

    std::span<double const> species() const {
        return species_.density;
    }

    void output(std::string const& base, int cycle, double time, bool restart = false) const
        requires(interiorWidth > 0)
    {
        visualization::writeSilo<dimensionCount, interiorWidth>(base, cycle, time, cellWidth_,
            np1State_, State<Type>::getFieldNames(), restart, species(), origin_);
    }
    void writeCheckpoint(std::string const& filename, int cycle, double time) const
        requires(interiorWidth > 0)
    {
        std::span<Type const> magnetic;
        if constexpr (kMHD) {
            magnetic = ct_.data();
        }
        checkpoint::transfer<true, dimensionCount, interiorWidth, modeCount, kSolverQuadrature,
            degree>(filename, cellWidth_, np1State_, State<Type>::getFieldNames(), {cycle, time},
            magnetic, species(), speciesModes(), &origin_);
    }
    checkpoint::Step readCheckpoint(std::string const& filename,
        std::optional<double> finalTime = std::nullopt,
        std::optional<int> speciesCount = std::nullopt)
        requires(interiorWidth > 0)
    {
        // Stage into the existing step buffer so a failed read leaves the solution intact.
        std::span<Type> magnetic;
        if constexpr (kMHD) {
            magnetic = ct_.scratch();
        }
        species::Block incoming;
        int const count = speciesCount.value_or(species_.count);
        if (count && !kSpecies) {
            throw std::invalid_argument("Species require hydrodynamics");
        }
        incoming.resize(count, interior.volume(), kModeVolume);
        typename CellBox::Point origin{};
        auto const step = checkpoint::transfer<false, dimensionCount, interiorWidth, modeCount,
            kSolverQuadrature, degree>(filename, cellWidth_, nState_, State<Type>::getFieldNames(),
            {}, magnetic, std::span(incoming.density), std::span(incoming.higher), &origin);
        bool const advancing = checkpoint::willAdvance(step, finalTime);
        if constexpr (kMHD) {
            ct_.loadCheckpoint(nState_, [&] { enforceRealizability(nState_); });
        } else if constexpr (kHelmholtz) {
            checkPlasma(nState_, interior, incoming);
        } else {
            enforceRealizability(nState_);
        }
        if constexpr (requires { nState_.getTau(); }) {
            checkMeans(nState_);
            // Raw file reads can round-trip an unlimited projection. Before
            // resuming, validate the nodes used by the first CFL estimate.
            if (advancing && kModeCount > 1) {
                checkRestartNodes(nState_, interior);
            }
        }
        np1State_.swap(nState_);
        if (origin_ != origin) {
            origin_ = origin;
            if constexpr (kMHD || kPhysical)
                updateCenters();
        }
        species_ = std::move(incoming);
        resetStepData(step.time);
        return step;
    }
    // Public requests for m modes always return the first m volume modes.
    auto getBoundaryHandle(FaceType const face) const
        requires(interiorWidth > 0)
    {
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
                    interior.slice(dim, sourceFace.direction() < 0 ? 0 : kInteriorWidth - 1);
                auto const slice = storageSlice(interior, edge);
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

    auto maximumSpeeds() const {
        using std::abs;
        using std::max;
        std::array<Type, kDimensionCount> maximum{};
        forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
            size_t const i = interior.flatten(point);
            auto const nodes = solutionNodes<V>(i);
            constexpr int kSpeedNodes = kModeCount == 1 && !kMHD ? 1 : kNodeVolume;
            auto const compositions = [&] {
                if constexpr (kHelmholtz)
                    return plasmaNodes<V>(species_, i);
                else
                    return std::array<V, 0>{};
            }();
            std::array<V, kDimensionCount> speeds{};
            withMotion<V>(i, [&]<typename Motion>(Motion const& motion) {
                for (int node = 0; node < kSpeedNodes; ++node) {
                    auto const state = nodeState(nodes, node);
                    auto const accumulate = [&](auto const &...gas) {
                        for (int dim = 0; dim < kDimensionCount; ++dim) {
                            auto const waves = state.eigenvalues(dim, gas...);
                            V lower = waves.lower(), upper = waves.upper();
                            if constexpr (!std::is_same_v<Motion, std::nullptr_t>) {
                                auto const w = motion.template speed<false>(dim, node);
                                lower -= w;
                                upper -= w;
                            }
                            speeds[dim] = max(speeds[dim], max(abs(lower), abs(upper)));
                        }
                    };
                    if constexpr (kHelmholtz) {
                        accumulate(state.close(compositions[node]));
                    } else if constexpr (kSRHD) {
                        accumulate(state.primitive());
                    } else if constexpr (kMHD) {
                        accumulate(state.getPressure());
                    } else if constexpr (requires { state.acoustics(); }) {
                        accumulate(state.acoustics());
                    } else {
                        accumulate();
                    }
                }
            });
            for (int dim = 0; dim < kDimensionCount; ++dim) {
                V const speed = speeds[dim];
                if constexpr (std::experimental::is_simd_v<V>) {
                    maximum[dim] = std::max(maximum[dim], hmax(speed));
                } else {
                    maximum[dim] = std::max(maximum[dim], speed);
                }
            }
        });
        return maximum;
    }

    auto snapshotSpeeds() {
        nState_ = np1State_;
        return maximumSpeeds();
    }

    Type estimateTimeStep() {
        if constexpr (kGray) {
            // All directions use the unit light-speed bound.
            return cellWidth_ * kButcherTable.cfl() / Type((2 * kModeCount - 1) * kDimensionCount);
        }
        auto const maximum = maximumSpeeds();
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
#ifdef ASTROTIGER_REACTIVE_HYDRO
    double lastNuclearHeat() const requires(kHelmholtz) {
        return lastSourceHeat();
    }
#endif
    double lastSourceHeat() const requires(kReactive) {
        return sourceHeat_;    // Sum of energy density changes over cell means.
    }
    Subgrid const& state() const {
        return np1State_;
    }
#ifdef ASTROTIGER_CUDA
    // Only for complete, uncoupled stationary-scattering steps. The caller
    // supplies reduced-light-speed time intervals, as in Scattering::update.
    bool tryCudaScattering(Type dt, Type chi, Type faceDepth, int steps = 1, Type lastDt = 0) {
        if constexpr (kCudaM1 && std::is_same_v<RungeKutta, ImexTransport<3>>) {
            if (lastDt == 0) {
                lastDt = dt;
            }
            if (steps > 0 && dt > 0 && std::isfinite(dt) && lastDt > 0 && lastDt <= dt &&
                chi >= 0 && std::isfinite(chi) && faceDepth >= 0 && std::isfinite(faceDepth) &&
                cellWidth_ > 0 && std::isfinite(cellWidth_) &&
                interior.volume() <= std::numeric_limits<int>::max() &&
                astro_cuda::enabled(interior.volume())) {
                // Do not keep split-stage scratch alongside the five resident rows.
                cudaBatch_.reset();
                return astro_cuda::uniformScattering(astro_cuda::hydro::basis<kDimensionCount>(),
                    np1State_, kInteriorWidth, int(interior.volume()), cellWidth_, dt, chi,
                    faceDepth, steps, lastDt);
            }
        }
        return false;
    }
#endif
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
        for (int c = 0; c < interior.volume(); ++c) {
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

#ifdef ASTROTIGER_CUDA
private:
    // A standalone predictor exposes its unlimited update. A complete
    // source-free step can instead keep the entire corrector resident.
    template <bool needMeans>
    bool tryCudaAder(Type dt, Moments *budget = nullptr) requires(kAder) {
        if constexpr (interiorWidth > 0 && kModeCount == 3 && degree == Degree::total &&
            !kPhysical && (!needMeans || kPredictorMeans) &&
            !kSRHD && astro_cuda::hydro::uniformSupported<kDimensionCount, State<Type>>) {
            if (interior.volume() <= std::numeric_limits<int>::max() &&
                astro_cuda::enabled(interior.volume() * std::max(1, species_.count))) {
                using Endpoint = astro_cuda::hydro::AderEndpoint;
                auto &batch = astro_cuda::hydro::uniformBatch<kDimensionCount, State<Type>>(
                    cudaBatch_, kInteriorWidth, dt, cellWidth_, nullptr, species_.count);
                std::span grids(this, 1);
                startUniformMixture(batch, grids);
                bool const limited = batch.predict(grids, [](auto &g) -> auto & { return g.np1State_; },
                    [](auto &g) -> auto & { return g.spaceTime_; }, {}, needMeans,
                    budget ? Endpoint::uniform : Endpoint::host);
                finishUniformMixture(batch, grids);
                if constexpr (needMeans && kConserveMoments) {
                    if (budget) {
                        // The projection weights reuse the space-time mean rows.
                        budget->drift(spaceTime_, -dt * Moments::volume(cellWidth_));
                        if (limited) {
                            collectLimited(spaceTime_, *budget, batch, 0, true);
                            projectLimited(spaceTime_, *budget);
                        } else {
                            limit<true>(spaceTime_, *budget);
                        }
                    }
                }
                return true;
            }
        }
        return false;
    }
public:
#endif
    // Each cell predicts independently, then the corrector integrates both
    // sides of every internal face. A patch delegates its exterior to AMR.
    template <bool useLimiter = true, typename Source = std::nullptr_t, bool needMeans = false>
    void aderPredict(Type dt, Source const& source = nullptr,
        amr::RotationSample<kModeCount> sample = {})
        requires(kAder)
    {
#ifdef ASTROTIGER_CUDA
        if constexpr (std::is_same_v<Source, std::nullptr_t>) {
            if ((useLimiter || species_.count > 1) && tryCudaAder<needMeans>(dt))
                return;
        }
#endif
        aderVolume<useLimiter>(dt, source, sample);
        aderInterior(dt, sample);
    }
private:
    // The predictor determines every outgoing trace. Interior faces
    // update the trial state without modifying the space-time modes.
    template <bool useLimiter, typename Source>
    void aderVolume(Type dt, Source const& source, amr::RotationSample<kModeCount> sample)
        requires(kAder)
    {
        Type const scale = kTwo * dt / cellWidth_;
        if constexpr (interiorWidth > 0)
            species_.begin(kDimensionCount, kPhysical ? interior.volume() / interiorWidth : 0);
        if (!species_.storage.empty())
            species_.weight = dt / cellWidth_;
        if (species_.count > 1) {
            species_.start(kModeVolume, 1, kModeSize<kDimensionCount + 1, kModeCount, degree>);
        }
#ifdef ASTROTIGER_CUDA
        beginSpeciesTransport();
#endif
        forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
            using Local = ader::Predictor<V, kDimensionCount, kModeCount, degree, State>;
            size_t const i = interior.flatten(point);
            Modes<V> update;
            for (int f = 0; f < kFieldCount; ++f) {
                update[f] = cell_simd::load<V>(np1State_[f], i);
            }
            withMotion<V>(i, [&](auto const& motion) {
                auto const q = [&] {
                    if constexpr (std::is_same_v<Source, std::nullptr_t>) {
                        return Local::template predict<useLimiter>(
                            update, dt, cellWidth_, nullptr, motion);
                    } else {
                        return Local::template predict<useLimiter>(update, dt, cellWidth_,
                            [&](auto& nodes) { source(point, nodes); }, motion);
                    }
                }();
                Local::addVolume(update, q, scale, motion, dt);
                if constexpr (kSpecies) {
                    if (species_.count > 1) {
                        // Solve only the departure from the cell's uniform
                        // mixture. Its constant part follows the gas predictor
                        // exactly, including any positivity rescaling.
                        auto const rho = cell_simd::load<V>(np1State_.getDensity(), i);
                        species::AderCell<V, kDimensionCount, kModeCount, degree, State> const
                            local(q, dt / cellWidth_, motion);
                        int hostCount = species_.count;
#ifdef ASTROTIGER_CUDA
                        if constexpr (kSpeciesDevice && kModeCount > 1) {
                            if (deviceSpecies_.active) {
                                hostCount = 0;
                                for (int d = 0; d < kDimensionCount; ++d)
                                    deviceSpecies_.volume.template capture<V>(species_, scale, i, d,
                                        [&](int j) { return local.velocity(d, j); },
                                        rho, update[kDimensionCount], q[kDimensionCount]);
                            }
                        }
#endif
                        for (int s = 0; s < hostCount; ++s) {
                            auto value = species_.initial().template load<V, kModeVolume>(s, i);
                            V const fraction = value[0] / rho[0];
                            for (int m = 0; m < kModeVolume; ++m)
                                value[m] -= fraction * rho[m];
                            auto st = local.predict(value);
                            for (int m = 0; m < kModeVolume; ++m)
                                value[m] += fraction * update[kDimensionCount][m];
                            for (size_t m = 0; m < st.size(); ++m)
                                st[m] += fraction * q[kDimensionCount][m];
                            species_.increments[0].store(s, i, st);
                            species_.trial.store(s, i, value);
                        }
                    }
                }
                for (int f = 0; f < kFieldCount; ++f) {
                    cell_simd::store(spaceTime_[f], i, q[f]);
                    cell_simd::store(np1State_[f], i, update[f]);
                }
            }, sample);
        });
    }
    void aderInterior(Type dt, amr::RotationSample<kModeCount> sample) requires(kAder) {
        Type const scale = kTwo * dt / cellWidth_;
        for (int dim = 0; dim < kDimensionCount; ++dim) {
            auto const stride = interior.strides()[dim];
            aderFaces(dim, interior.shrink(dim, {1, 0}), -stride, scale, sample);
            if constexpr (interiorWidth > 0) {
                aderFaces(dim, interior.slice(dim, 0), (kInteriorWidth - 1) * stride, scale);
            }
        }
#ifdef ASTROTIGER_CUDA
        finishSpeciesTransport(scale);
#endif
    }
public:
    template <bool useLimiter = true, typename Source = std::nullptr_t>
    Subgrid& aderStep(Type dt, Source const& source = nullptr)
        requires(kAder && interiorWidth > 0)
    {
        Moments moments;
        constexpr bool drift = kConserveMoments && useLimiter &&
            std::is_same_v<Source, std::nullptr_t>;
        if constexpr (drift) {
            moments.drift(np1State_, dt * Moments::volume(cellWidth_));
#ifdef ASTROTIGER_CUDA
            if constexpr (std::is_void_v<PressureLimiter>) {
                if (tryCudaAder<true>(dt, &moments)) {
                    synchronizeTau(spaceTime_);
                    advectSpecies();
                    return np1State_;
                }
            }
#endif
        }
        aderPredict<useLimiter, Source, drift>(dt, source);
        if constexpr (useLimiter) {
            // Correct only the integrated volume term. The face moments
            // already include the jump in position across a periodic seam.
            if constexpr (drift) {
                moments.drift(spaceTime_, -dt * Moments::volume(cellWidth_));
            }
            limit<kConserveMoments>(spaceTime_, moments);
        } else {
            checkMeans();
        }
        synchronizeTau(spaceTime_);
        advectSpecies();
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
        return stageDerivativeWithScaling(timeStepSize, stageIndex, [](auto, auto) {}, faceData...);
    }
    // A source cached before limiting must follow the same higher-mode
    // rescaling as the state, including any fallback to the mean.
    Subgrid& stageDerivativeWithScaling(Type const& timeStepSize, int stageIndex,
        auto const& onScale, auto const&... faceData) {
#ifdef ASTROTIGER_CUDA
        if constexpr (kCudaM1 && sizeof...(faceData) <= 1) {
            if (interior.volume() <= std::numeric_limits<int>::max() &&
                astro_cuda::enabled(interior.volume()) &&
                astro_cuda::limitedM1(cudaBatch_, astro_cuda::hydro::basis<kDimensionCount>(), np1State_,
                    &stageStates_[stageIndex], kInteriorWidth, int(interior.volume()),
                    kTwo * timeStepSize / cellWidth_, (0. + ... + faceData), onScale)) {
                return stageStates_[stageIndex];
            }
        }
#endif
        if constexpr (!kHelmholtz)
            enforceRealizability(np1State_, onScale);
#ifdef ASTROTIGER_CUDA
        if constexpr (interiorWidth > 0 && kModeCount == 3 && degree == Degree::total &&
            !kPhysical && sizeof...(faceData) == 0 &&
            std::is_same_v<ShockControl, TransverseShocks<kDimensionCount>> &&
            astro_cuda::hydro::uniformSupported<kDimensionCount, State<Type>>) {
            if ((!species_.count || std::is_same_v<Integrator, Rk3Stage3<double>>) &&
                interior.volume() <= std::numeric_limits<int>::max() &&
                astro_cuda::enabled(interior.volume() * std::max(1, species_.count))) {
                auto& stage = stageStates_[stageIndex];
                ShockControl shocks;
                if constexpr (kShockControl) {
                    detectShocks(shocks, stage, false);
                }
                auto &batch = astro_cuda::hydro::uniformBatch<kDimensionCount, State<Type>>(
                    cudaBatch_, kInteriorWidth, timeStepSize, cellWidth_, &shocks, species_.count);
                std::span grids(this, 1);
                if (stageIndex == 0)
                    startUniformMixture(batch, grids);
                batch.derivative(grids, [&](auto &) -> auto & { return stage; }, true, {},
                    species_.count > 1 ? stageIndex : 0);
                if (stageIndex == 2)
                    finishUniformMixture(batch, grids);
                return stage;
            }
        }
#endif
        prepareDerivative(timeStepSize, stageIndex);
        if constexpr (kHelmholtz)
            enforceRealizability(np1State_, onScale);
        computeTimeDerivative(timeStepSize, stageStates_[stageIndex], false, faceData...);
        return stageStates_[stageIndex];
    }
private:
    void prepareDerivative(Type const& timeStepSize, int stageIndex) {
        if constexpr (kMHD) {
            ct_.start(stageIndex);
        }
        if constexpr (kSpecies && requires { kButcherTable.b(stageIndex); }) {
            if constexpr (interiorWidth > 0) {
                if (stageIndex == 0 && species_.count > 1)
                    species_.begin(
                        kDimensionCount, kPhysical ? interior.volume() / interiorWidth : 0);
            }
            if (!species_.storage.empty())
                species_.weight = kButcherTable.b(stageIndex) * timeStepSize / cellWidth_;
            if constexpr (kHelmholtz) {
                if (species_.count > 1) {
                    for (auto rho : np1State_.getDensity()[0])
                        if (!(rho > 0))
                            throw InvalidMean();
                }
            }
            if (species_.count > 1) {
                species_.template prepare<dimensionCount, kModeCount, degree, Integrator>(stageIndex);
#ifdef ASTROTIGER_CUDA
                if constexpr (kSpeciesDevice) {
                    if (astro_cuda::enabled(species_.density.size())) {
                        astro_cuda::species_device::limit<dimensionCount, kModeCount, degree>(
                            species_.trial, species_.count, np1State_.getDensity(), &species_.initial());
                        return;
                    }
                }
#endif
                species_.trial.template limit<dimensionCount, kModeCount, degree>(
                    species_.count, np1State_.getDensity(), &species_.initial());
            }
        }
    }
public:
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
        auto& result = finishStep<useLimiter>();
        if constexpr (interiorWidth > 0)
            advectSpecies();
        return result;
    }
private:
    template <bool useLimiter>
    Subgrid& finishStep() {
        if constexpr (useLimiter) {
            limit<kConserveMoments>(stageStates_.back());
        }
        if constexpr (requires { np1State_.getTau(); }) {
            if constexpr (!useLimiter) {
                checkMeans(np1State_);
            }
            synchronizeTau(stageStates_.back());
        }
        // The conservative donor correction may change the endpoint mixture.
        if (!kHelmholtz || !species_.started || !getOptions().hydro.localPlasma())
            enforceRealizability();
        if constexpr (kMHD) {
            cleaningSpeed_ = kZero;
        }
        return np1State_;
    }
public:
    template <bool conserve = true>
    void applyLimiter() {
        if constexpr (kModeVolume > 1) {
            if constexpr (kAder) {
                limit<conserve && kConserveMoments>(spaceTime_);
            } else {
                // No live RK increments during initialization.
                limit<conserve && kConserveMoments>(stageStates_.back());
            }
            enforceRealizability();
            if constexpr (kSpecies) {
                if (species_.count)
                    species_.template limit<kDimensionCount, kModeCount, degree>(
                        species_.count, np1State_.getDensity());
            }
        } else {
            checkMeans(np1State_);
        }
    }

    // Physical constraints apply even when smooth transport bypasses slope limiting.
    void enforceRealizability() {
#ifdef ASTROTIGER_CUDA
        if constexpr (kCudaM1) {
            if (interior.volume() <= std::numeric_limits<int>::max() &&
                astro_cuda::enabled(interior.volume()) &&
                astro_cuda::limitedM1(cudaBatch_, astro_cuda::hydro::basis<kDimensionCount>(), np1State_,
                    static_cast<Subgrid *>(nullptr), kInteriorWidth, int(interior.volume()), 0., 0.))
                return;
        }
#endif
        enforceRealizability(np1State_);
    }

    // beginStep() saved a common start state for every participating grid.
    // A bad mean cannot be repaired by shrinking nonconstant modes.
    Type advanceRadiation(Type time, Type dt, auto const &attempt, auto *...coupled) {
        if (!std::isfinite(time) || !std::isfinite(dt) ||
            (time > kZero && dt > std::numeric_limits<Type>::max() - time)) {
            throw std::invalid_argument("Invalid radiation step time");
        }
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
        if (!std::isfinite(time) || !std::isfinite(finalTime)) {
            throw std::invalid_argument("Invalid hydro step time");
        }
        if constexpr (kAder) {
            checkMeans();
        }
        Type dt = beginStep();
        if constexpr (!useLimiter) {
            // The SSP coefficient alone does not bound unlimited DG modes.
            // Use the linear-advection safeguards in benchmark/hydro_comparison.md.
            // Keep beginStep() unscaled for callers choosing their own CFL.
            if constexpr (kAder && kModeCount == 3)
                dt *= Type(0.8);
            if constexpr (kAder && kModeCount == 4)
                dt *= Type(0.65);
            if constexpr (kModeCount == 4 && std::is_same_v<Integrator, Rk10Stage4<Type>>)
                dt *= Type(0.45);
        }
        dt = std::min(dt, finalTime - time);
        // RK recombines from nState_, so preserve just the fields replaced
        // by the first source. ADER predicts from np1State_ and leaves the
        // original gas snapshot intact. Neither transport keeps the old mixture.
        struct Original {
            using Field = std::array<std::valarray<Type>, kModeVolume>;
            std::array<Field, kAder ? 0 : (kAbel ? 2 : 1)> thermal;
            species::Field mixture;
            int retries = 0;
        };
        std::conditional_t<kReactive, std::optional<Original>, std::nullptr_t> original{};
        if constexpr (kReactive) {
            sourceHeat_ = 0.;
            if (reacting()) {
                original.emplace();
                for (size_t f = 0; f < original->thermal.size(); ++f)
                    original->thermal[f] = nState_[kDimensionCount + 1 + f];
                original->mixture = species_;
            }
        }
        Type savedTime = time;
        if constexpr (kSource) {
            savedTime = domain.time;
        }
        auto const restore = [&] {
            if constexpr (kReactive) {
                if (original) {
                    for (size_t f = 0; f < original->thermal.size(); ++f)
                        nState_[kDimensionCount + 1 + f] = original->thermal[f];
                    static_cast<species::Field&>(species_) = original->mixture;
                    species_.started = species_.limited = species_.substep = false;
                    sourceHeat_ = 0.;
                }
            }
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
            auto const accept = [&] {
                // The conservative species update has now committed for both
                // RK and ADER. Account external work only on accepted steps.
                if constexpr (kReactive) {
                    if (original)
                        sourceHeat_ += halfSourceStep(dt);
                }
                if constexpr (kSource) {
                    domain.work += work;
                }
                return dt;
            };
            try {
                if constexpr (kReactive) {
                    if (original) {
                        sourceHeat_ = halfSourceStep(dt, 1);
                        for (size_t f = 0; f < original->thermal.size(); ++f)
                            nState_[kDimensionCount + 1 + f] = np1State_[kDimensionCount + 1 + f];
                    }
                }
#ifdef ASTROTIGER_CUDA
                if constexpr (interiorWidth > 0 && kModeCount == 3 && degree == Degree::total &&
                    !kPhysical && !kSource && std::is_same_v<Integrator, Rk3Stage3<double>> &&
                    std::is_same_v<ShockControl, TransverseShocks<kDimensionCount>> &&
                    astro_cuda::hydro::uniformSupported<kDimensionCount, State<Type>>) {
                    if (interior.volume() <= std::numeric_limits<int>::max() &&
                        astro_cuda::enabled(interior.volume() * std::max(1, species_.count))) {
                        std::span grids(this, 1);
                        auto &batch = astro_cuda::hydro::uniformBatch<kDimensionCount, State<Type>>(
                            cudaBatch_, kInteriorWidth, dt, cellWidth_, nullptr, species_.count);
                        prepareStage(0);
                        startUniformMixture(batch, grids);
                        if constexpr (useLimiter && std::is_void_v<PressureLimiter>) {
                            using L = astro_cuda::hydro::Limiter;
                            constexpr auto kind = kSRHD ? L::component :
                                useMomentLimiter ? L::moments : L::characteristic;
                            if (batch.limited(grids, [](auto &g) -> auto & { return g.np1State_; },
                                    kind, false, kConserveMoments, true)) {
                                stage = kRkStageCount;
                                if constexpr (kConserveMoments) {
                                    auto &scratch = stageStates_.back();
                                    Moments budget;
                                    collectLimited(scratch, budget, batch, 0, true);
                                    projectLimited(scratch, budget);
                                    synchronizeTau(scratch);
                                }
                                finishUniformMixture(batch, grids);
                                advectSpecies();
                                return accept();
                            }
                            // A failed fused attempt may have accumulated face registers.
                            if (species_.count > 1)
                                startUniformMixture(batch, grids);
                        }
                        batch.begin(grids);
                        for (; stage < kRkStageCount; ++stage) {
                            auto &scratch = stageStates_[stage];
                            if constexpr (useLimiter)
                                limit(scratch);
                            else if constexpr (requires { np1State_.getTau(); })
                                checkMeans(np1State_);
                            enforceRealizability();
                            if constexpr (kShockControl) {
                                ShockControl shocks;
                                detectShocks(shocks, scratch, false);
                                batch.refresh(dt, &shocks);
                            }
                            batch.advanceStage(grids, [](auto &g) -> auto & { return g.np1State_; },
                                stage);
                        }
                        finishUniformMixture(batch, grids);
                        finishStep<useLimiter>();
                        advectSpecies();
                        return accept();
                    }
                }
#endif
                if constexpr (kAder) {
                    aderStep<useLimiter>(dt);
                } else {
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
                }
                return accept();
            } catch (InvalidMean const &) {
                if constexpr (kReactive) {
                    if (original) {
                        restore();
                        if (++original->retries > 24)
                            throw;
                        dt *= kHalf;
                        continue;
                    }
                }
                if constexpr (kAder) {
                    restore();
                } else if (stage == 0) {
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

    // A custom pressure limiter must also give the admissible size of
    // a change to the linear modes before enabling the projection.
    static constexpr bool kConserveMoments = kModeCount > 1 &&
        requires { typename State<Type>::PrimitiveJumps; } &&
        (std::is_void_v<PressureLimiter> ||
            requires(State<Type> const &mean, Modes<Type> const &modes, Type &room) {
                PressureLimiter::limit(mean, modes, kOne, &room);
            });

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
        if constexpr (kSpecies && !kAder) {
            if (species_.count > 1 && !species_.deviceStages && count == kRkStageCount)
                species_.combine(count, weight);
        }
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

    static void checkRestartNodes(Subgrid const& grid, CellBox const& box) {
        forEachSimd<Type>(box, [&]<typename V>(auto const& point) {
            auto const nodes = volumeNodes<V>(readModes<V>(grid, box.flatten(point)));
            for (int q = 0; q < kNodeVolume; ++q) {
                if (!nodeState(nodes, q).sanityCheck()) {
                    throw std::runtime_error("Inadmissible hydro node in checkpoint");
                }
            }
        });
    }

    void checkMeans() const {
        checkMeans(np1State_);
    }

    void checkMeans(Subgrid const& grid) const {
        if constexpr (requires { grid.getTau(); }) {
            forEachSimd<Type>(interior, [&]<typename V>(auto const &point) {
                size_t const i = interior.flatten(point);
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
        } else if constexpr (kHelmholtz) {
            forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
                size_t const i = interior.flatten(point);
                State<V> mean;
                for (int f = 0; f < kFieldCount; ++f)
                    mean[f] = cell_simd::load<V>(grid[f][0], i);
                auto const average = plasmaMean<V>(species_, i);
                if (!mean.sanityCheck(average[0]))
                    throw InvalidMean();
            });
        } else if constexpr (kM1 || kComponentBasis) {
            forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
                checkedMean<V>(grid, interior.flatten(point));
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
        forEachSimd<Type>(interior, [&]<typename V>(auto const &point) {
            using std::experimental::all_of;
            using std::min;
            size_t const i = interior.flatten(point);
            auto const mean = checkedMean<V>(grid, i);
            auto nodes = volumeNodes<V>(readModes<V>(grid, i), true);
            ct_.template nodes<V>(i, nodes);
            V theta(kOne);
            for (int q = 0; q < kNodeVolume; ++q) {
                auto const state = nodeState(nodes, q);
                auto const good = state.interior(mean);
                if (!all_of(good)) {
                    auto anchor = mean;
                    for (int d = 0; d < kDimensionCount; ++d) {
                        std::experimental::where(!good, anchor[5 + d]) = state[5 + d];
                    }
                    if (!anchor.sanityCheck()) {
                        throw InvalidMean();
                    }
                    theta = min(theta, findPositivityPreservingTheta(anchor, state));
                }
            }
            if (!all_of(theta == V(kOne))) {
                for (int f = 0; f < kFieldCount; ++f) {
                    if (!ctField(f)) {
                        auto modes = cell_simd::load<V>(grid[f], i);
                        for (int m = 1; m < kModeVolume; ++m) {
                            modes[m] *= theta;
                            cell_simd::store(grid[f][m], i, modes[m]);
                        }
                        if constexpr (kModeCount > 1) {
                            DgKernels<V, kDimensionCount, kModeCount, kSolverQuadrature,
                                degree>::synthesize(modes, nodes[f]);
                        }
                    }
                }
                // A previously healthy node can lose pressure when energy
                // modes shrink but the staggered field stays fixed.
                for (int q = 0; q < kNodeVolume; ++q) {
                    if (!nodeState(nodes, q).sanityCheck()) {
                        throw InvalidMean();
                    }
                }
                (onScale(i, theta), ...);
            }
        });
    }

    template <bool checkNodes = true>
    static void checkPlasma(Subgrid& grid, CellBox const& box, species::Field& field,
        auto const&... onScale) requires(kHelmholtz)
    {
        auto const& h = getOptions().hydro;
        bool const mixture = h.localPlasma() && h.composition.size() > 1;
        if (mixture && (field.cells != size_t(box.volume()) ||
                field.density.size() != field.cells * h.composition.size() ||
                field.higher.size() != field.density.size() * (kModeVolume - 1)))
            throw std::invalid_argument("Inconsistent local EOS species storage");
        forEachSimd<Type>(box, [&]<typename V>(auto const& point) {
            size_t const i = box.flatten(point);
            State<V> mean;
            for (int f = 0; f < kFieldCount; ++f)
                mean[f] = cell_simd::load<V>(grid[f][0], i);
            auto const average = plasmaMean<V>(field, i);
            if (!mean.sanityCheck(average[0]))
                throw InvalidMean();
            if constexpr (checkNodes && kModeVolume > 1) {
                auto const plasma = plasmaNodes<V>(field, i);
                auto const nodes = volumeNodes<V>(readModes<V>(grid, i));
                V keep(kOne);
                for (int q = 0; q < kNodeVolume; ++q) {
                    auto const u = nodeState(nodes, q);
                    std::experimental::where(!u.realizable(plasma[q]), keep) = V(kZero);
                }
                if (std::experimental::all_of(keep == kOne))
                    return;
                (onScale(i, keep), ...);
                for (auto& values : grid) {
                    for (int m = 1; m < kModeVolume; ++m) {
                        cell_simd::store(values[m], i, keep * cell_simd::load<V>(values[m], i));
                    }
                }
                // For a single species the accepted modes remain untouched
                // during RK stages and are copied from density on commit.
                if (!mixture)
                    return;
                for (size_t offset = i; offset < field.higher.size(); offset += field.cells) {
                    auto* plane = &field.higher[offset];
                    cell_simd::store(plane, keep * cell_simd::load<V>(plane));
                }
            }
        });
    }

    void checkSpeciesEndpoint() {
        if constexpr (kHelmholtz) {
            if (getOptions().hydro.localPlasma()) {
                for (auto rho : np1State_.getDensity()[0])
                    if (!(rho > 0))
                        throw InvalidMean();
                species_.trial.template limit<kDimensionCount, kModeCount, degree>(
                    species_.count, np1State_.getDensity());
                checkPlasma(np1State_, interior, species_.trial);
            }
        }
    }

    void enforceRealizability(Subgrid &grid, auto const &...onScale) {
        if constexpr (kMHD && kDimensionCount > 1) {
            if (ct_) {
                limitCtNodes(grid, onScale...);
                return;
            }
        }
        if constexpr (kM1) {
            limitRadiation(grid, onScale...);
        } else if constexpr (kHelmholtz) {
            checkPlasma(grid, interior, species_.started ? species_.trial : species_, onScale...);
        } else if constexpr (kComponentBasis) {
            limitAdmissibleModes(grid, onScale...);
        }
    }

    // Matched Bernstein controls bound the entire polynomial. Use a common
    // factor for all fields of a state with a convex admissible set.
    void limitAdmissibleModes(Subgrid &grid, auto const&... onScale) const {
        forEachSimd<Type>(interior, [&]<typename V>(auto const &point) {
            using std::min;
            using std::experimental::all_of;
            size_t const i = interior.flatten(point);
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
    void limitRadiation(Subgrid &grid, auto const&... onScale) const {
        forEachSimd<Type>(interior, [&]<typename V>(auto const &point) {
            using std::experimental::all_of;
            using std::experimental::where;
            size_t const i = interior.flatten(point);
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
    void synchronizeTau(auto& scratch) {
        auto const* energy = &np1State_.getEnergy()[0];
        for (int d = 0; d < kDimensionCount; ++d) {
            auto& maximum = scratch[d % 2][0];
            amr::simd_detail::directionalMaximum(
                *energy, maximum, interior.span(d), interior.strides()[d], domain.physical(d));
            energy = &maximum;
        }
        updateTau(*energy);
    }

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

    template <bool conserve = false>
    void limit(auto& alpha, Moments moments = {}) {
        if constexpr (useMomentLimiter) {
            limiterSums(alpha, nullptr);
        } else {
            // Componentwise limiters check means afterwards in limitAdmissibleModes.
            if constexpr (!kComponentBasis) {
                checkMeans(np1State_);
            }
            if constexpr (kModeVolume > 1) {
                clearLimiterSums(alpha);
                // Keep all neighbors unchanged until every direction has contributed.
                for (int dim = 0; dim < kDimensionCount; ++dim) {
                    auto const padded = paddedModes(dim, kLowerModes);
                    auto const layout = interior.pad(dim, 1);
                    size_t const stride = layout.strides()[dim];
                    forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
                        limitDirection<V>(alpha, padded, dim, interior.flatten(point),
                            layout.flatten(point), stride);
                    });
                }
            }
        }
        if constexpr (conserve) {
            applySums(alpha, &moments);
            projectLimited(alpha, moments);
        } else {
            applySums(alpha);
        }
    }

    void projectLimited(auto &scratch, Moments const &moments) requires(kConserveMoments) {
        if (moments.changed()) {
            typename Moments::Projection projection;
            if (!moments.project(projection)) {
                throw InvalidMean("Insufficient admissible slopes for Euler moment correction");
            }
            restoreMoments(scratch, projection);
        }
    }

#ifdef ASTROTIGER_CUDA
    // Retain the host's SIMD reduction order and its global projection.
    // The final limiter exported only the lost linear moments and the two
    // lower bounds. No other pre-limiter coefficients are needed here.
    void collectLimited(auto &scratch, Moments &budget, auto const &batch, std::size_t patch,
        bool collectWeights) requires(kConserveMoments) {
        Moments removed;
        forEachSimd<Type>(interior, [&]<typename V>(auto const &point) {
            std::size_t const i = interior.flatten(point);
            auto const gather = [&](auto read) -> V {
                if constexpr (std::experimental::is_simd_v<V>)
                    return V([&](auto lane) { return read(batch.loss(patch, i + lane)); });
                else
                    return read(batch.loss(patch, i));
            };
            for (int k = 0; k < Moments::count; ++k) {
                auto const value = gather([k](auto const &loss) { return loss.removed[k]; });
                removed.sums[k] += Moments::sum(value);
            }
            if (collectWeights) {
                State<V> mean;
                for (int f = 0; f < kFieldCount; ++f)
                    mean[f] = cell_simd::load<V>(np1State_[f][0], i);
                auto const rho = gather([](auto const &loss) { return loss.density; });
                auto const energy = gather([](auto const &loss) { return loss.energy; });
                removed.capacity(scratch, i, mean, rho, energy, densityFraction(), V(kOne));
            }
        });
        budget.add(removed, cellWidth_ * Moments::volume(cellWidth_));
    }
#endif

    static void clearLimiterSums(auto& alpha) {
        for (auto& field : alpha) {
            for (int mode = 1; mode < kModeVolume; ++mode) {
                field[mode] = kZero;
            }
        }
    }

    // Across a patch hierarchy all directions must read the same stage snapshot.
    void limiterSums(auto& alpha, auto const& pad, bool check = true) {
        // The Helmholtz pressure check needs the matching RK partial-density
        // predictor, prepared immediately after these componentwise slopes.
        if (check && !(kHelmholtz && getOptions().hydro.localPlasma())) {
            checkMeans();
        }
        if constexpr (kModeVolume > 1) {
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
                if constexpr (useMomentLimiter) {
                    forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
                        limitHydro<V>(alpha, padded, layout, point);
                    });
                } else {
                    // SRHD and Helmholtz use the uniform component limiter.
                    clearLimiterSums(alpha);
                    for (int dim = 0; dim < kDimensionCount; ++dim) {
                        size_t const stride = layout.strides()[dim];
                        forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
                            limitDirection<V>(alpha, padded, dim, interior.flatten(point),
                                layout.flatten(point), stride);
                        });
                    }
                }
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
        auto const i = interior.flatten(point);
        auto const center = layout.flatten(point);
        typename CellBox::Extents left, right;
        for (int d = 0; d < kDimensionCount; ++d) {
            auto const stride = layout.strides()[d];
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
                // The stencil subtracts neighboring values. Even a vanishing
                // high mode inherits roundoff at the scale of the cell mean.
                // Keep the correction, but do not cascade that noise to slopes.
                auto const scale = max(abs(mean[f]), abs(a[f]));
                changed[f] = changed[f] ||
                    (abs(delta[f]) > std::numeric_limits<Type>::epsilon() * scale);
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
    static V positiveScale(State<V> const& mean, Modes<V> const& modes) requires(kSRHD) {
        // Regridding and coarse-fine predictors need the full momentum cone.
        using std::min;
        if (!mean.sanityCheck()) {
            throw InvalidMean();
        }
        V theta(kOne);
        dg_detail::visitValues<V, kDimensionCount, kModeCount, degree,
            dg_detail::Basis<kModeCount>::bernstein, kFieldCount>(
            [&](int f, int m) { return modes[f][m]; },
            [&](auto const& slice) {
                State<V> control;
                for (int f = 0; f < kFieldCount; ++f) {
                    control[f] = slice[f][0];
                }
                if (!std::experimental::all_of(control.interior(mean))) {
                    theta = min(theta, findPositivityPreservingTheta(mean, control));
                }
            });
        return theta;
    }

    template <typename V>
    static V positiveScale(State<V> const& mean, Modes<V> const& modes,
        chemistry::Plasma<V> plasma = stellar_eos::fixedPlasma<V>()) requires(kHelmholtz)
    {
        if (!mean.sanityCheck(plasma)) {
            throw InvalidMean();
        }
        // Hanging faces sample points between the coarse Lobatto nodes.
        // Fall back to the invertible mean for an invalid control state.
        bool valid = true;
        dg_detail::visitValues<V, kDimensionCount, kModeCount, degree,
            dg_detail::Basis<kModeCount>::bernstein, kFieldCount>(
            [&](int f, int m) { return modes[f][m]; },
            [&](auto const &slice) {
                State<V> control;
                for (int f = 0; f < kFieldCount; ++f) {
                    control[f] = slice[f][0];
                }
                valid = valid && control.sanityCheck(plasma);
            });
        return valid ? V(kOne) : V(kZero);
    }

    template <typename V>
    static State<V> lowerBounds(Modes<V> const& modes) {
        State<V> lower;
        lower.setDensity(bernsteinMinimum(modes.getDensity()));
        lower.setEnergy(bernsteinMinimum(modes.getEnergy()));
        lower.setTau(bernsteinMinimum(modes.getTau()));
        return lower;
    }

    static Type densityFraction() {
        return kMovingPatch ? Type(0.1) : std::sqrt(std::numeric_limits<Type>::epsilon());
    }

    template <typename V>
    static V positiveScale(State<V> const& mean, Modes<V> const& modes) requires(!kSRHD && !kHelmholtz) {
        return hydroScale(mean, lowerBounds<V>(modes));
    }

    template <typename V>
    static V hydroScale(State<V> const& mean, State<V> const& lower) {
        // A small positive density at a corner can give enormous m/rho even
        // with valid cell means. On 3D patches bound rho relative to its own
        // mean before sampling either the fixed or the rotating CFL speed.
        Type const margin = std::sqrt(std::numeric_limits<Type>::epsilon());
        auto theta = findPositivityPreservingTheta(mean, lower, densityFraction());
        // Retain the mean-only fallback for unresolved or negative densities.
        std::experimental::where(lower.getDensity() < margin * mean.getDensity(), theta) = kZero;
        return theta;
    }

    void restoreMoments(auto const &scratch, typename Moments::Projection const &projection)
        requires(kConserveMoments)
    {
        forEachSimd<Type>(interior, [&]<typename V>(auto const &point) {
            projection.template apply<V>(np1State_, scratch, interior.flatten(point));
        });
    }

    void applySums(auto& alpha, Moments *budget = nullptr, bool collectWeights = true) {
        if constexpr (kModeVolume > 1) {
            Moments removed;
            forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
                size_t const i = interior.flatten(point);
                Modes<V> modes;
                State<V> mean;
                for (int field = 0; field < kFieldCount; ++field) {
                    modes[field] = cell_simd::load<V>(np1State_[field], i);
                    mean[field] = modes[field][0];
                    for (int mode = 1; mode < kModeVolume; ++mode) {
                        auto const change = cell_simd::load<V>(alpha[field][mode], i);
                        if constexpr (useMomentLimiter) {
                            modes[field][mode] += change;
                        } else {
                            modes[field][mode] = change;
                        }
                    }
                }
                V theta(kOne);
                if constexpr (requires { modes.getTau(); }) {
                    auto const lower = lowerBounds<V>(modes);
                    V thermalRoom(kOne);
                    if constexpr (useMomentLimiter) {
                        theta = hydroScale(mean, lower);
                    } else {
                        theta = findPositivityPreservingTheta(mean, lower);
                    }
                    if constexpr (!std::is_void_v<PressureLimiter> && kConserveMoments) {
                        theta = PressureLimiter::limit(mean, modes, theta,
                            budget && collectWeights ? &thermalRoom : nullptr);
                    } else if constexpr (!std::is_void_v<PressureLimiter>) {
                        theta = PressureLimiter::limit(mean, modes, theta);
                    }
                    if constexpr (kConserveMoments) {
                        if (budget) {
                            removed.accumulateLoss([&](int f, int m) {
                                return cell_simd::load<V>(np1State_[f][m], i) - theta * modes[f][m];
                            });
                            if (collectWeights) {
                                auto const scaled = [&](int f) {
                                    return mean[f] + theta * (lower[f] - mean[f]);
                                };
                                removed.capacity(alpha, i, mean, scaled(kDimensionCount),
                                    scaled(kDimensionCount + 1), densityFraction(), thermalRoom);
                            }
                        }
                    }
                }
                for (int field = 0; field < kFieldCount; ++field) {
                    for (int mode = 1; mode < kModeVolume; ++mode) {
                        cell_simd::store(np1State_[field][mode], i, modes[field][mode] * theta);
                    }
                }
            });
            if constexpr (kConserveMoments) {
                if (budget) {
                    budget->add(removed, cellWidth_ * Moments::volume(cellWidth_));
                }
            }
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
                // Average the retained coefficients directly. Dividing by a
                // nearly cancelled original slope can overflow the ratio.
                V candidate = limited[field];
                if constexpr (!kComponentBasis) {
                    auto const sameSign = (original[field] > kZero && candidate > kZero) ||
                        (original[field] < kZero && candidate < kZero);
                    where(!sameSign, candidate) = kZero;
                }
                auto& sums = alpha[field][high];
                candidate /= Type(ModeTable::directionCount[high]);
                cell_simd::store(sums, i, cell_simd::load<V>(sums, i) + candidate);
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

    template <int dimensions, typename V, size_t count>
    void projectEulerFlux(std::array<std::array<V, count>, kFieldCount>& left,
        std::array<std::array<V, count>, kFieldCount> const& right, int dim, size_t cell,
        amr::RotationSample<kModeCount> sample = {},
        stellar_eos::PlasmaSamples<double, count> const* facePlasma = nullptr) const {
        withMotion<V>(cell, [&]<typename Motion>(Motion const& motion) {
            auto const solve = [&]<typename T>(State<T> const &l, State<T> const &r, size_t q) {
                if constexpr (kHelmholtz) {
                    auto const plasma = [&](int side) {
                        if (!facePlasma)
                            return stellar_eos::fixedPlasma<T>();
                        return facePlasma[side].template pack<T>(q);
                    };
                    auto const a = l.recover(plasma(0));
                    auto const b = r.recover(plasma(1));
                    if (!std::experimental::all_of(a.pressure > 0 && b.pressure > 0)) {
                        throw InvalidMean();
                    }
                    return solveRiemannProblem(l, r, dim, a, b);
                } else if constexpr (std::is_same_v<Motion, std::nullptr_t>) {
                    return solveRiemannProblem(l, r, dim);
                } else if constexpr (std::is_same_v<T, V>) {
                    return solveRiemannProblem(l, r, dim, false, motion.template speed<true>(dim, q));
                } else {
                    // An isolated mortar packs adjacent nodes of one face. Each
                    // lane has its own tangential position in the rotating mesh.
                    T const speed([&](auto lane) { return motion.template speed<true>(dim, q + lane); });
                    return solveRiemannProblem(l, r, dim, false, speed);
                }
            };
            if constexpr (kInteriorWidth == 0 && !std::experimental::is_simd_v<V>) {
                amr::simd_detail::faceFlux<State>(left, left, right, solve);
            } else {
                // Interior faces are already packed across cells.
                for (size_t node = 0; node < count; ++node) {
                    auto const flux = solve(nodeState(left, node), nodeState(right, node), node);
                    for (int f = 0; f < kFieldCount; ++f)
                        left[f][node] = flux[f];
                }
            }
        }, sample);
        if constexpr (kModeCount > 1) {
            for (auto& field : left) {
                dgAnalyzeInPlace<V, dimensions, kModeCount, kSolverQuadrature, degree>(field);
            }
        }
    }

    void aderFaces(int dim, CellBox const& faces, std::ptrdiff_t leftOffset, Type scale,
        amr::RotationSample<kModeCount> sample = {}) {
        using FaceBasis = ader::Basis<kDimensionCount - 1, kModeCount, degree>;
        forEachSimd<Type>(faces, [&]<typename V>(auto const& point) {
            auto const rightCell = interior.flatten(point);
            auto const leftCell = rightCell + leftOffset;
            auto left = aderTrace<V>(leftCell, dg::toFace(dim + 1, +1));
            auto const right = aderTrace<V>(rightCell, dg::toFace(dim + 1, -1));
            projectEulerFlux<kDimensionCount>(left, right, dim, rightCell, sample);
            static_assert(FaceBasis::average[0] == 0);
            recordMass<true>(dim, leftCell, left, leftCell, rightCell, scale);
            for (int f = 0; f < kFieldCount; ++f) {
                std::array<V, kModeSurface> average;
                for (int m = 0; m < kModeSurface; ++m) {
                    average[m] = left[f][FaceBasis::average[m]];
                }
                // Neighboring SIMD packs may overlap. Finish the left update
                // before reading the right pack.
                auto const apply = [&](size_t cell, dg::Sign sign) {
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
    using FaceValues = std::array<std::array<V, kNodeSurface>, kFaceFields>;

    // Use the unused stage mean row for pressure unless adding to a live residual.
    void detectShocks(ShockControl &shocks, Subgrid &stage, bool accumulate) const {
        std::valarray<Type> scratch(accumulate ? interior.volume() : 0);
        auto& pressure = accumulate ? scratch : stage[0][0];
        forEachSimd<Type>(interior, [&]<typename V>(auto const& point) {
            size_t const i = interior.flatten(point);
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
            shocks.detect(kInteriorWidth, interior.volume(), pressure, velocity, sound, mask);
        } else {
            shocks.detect(kInteriorWidth, interior.volume(), pressure, velocity, sound);
        }
    }

    template <typename V>
    void projectInterface(FaceValues<V>& left, FaceValues<V> const& right, int dim,
        ShockControl const &shocks, size_t leftCell, auto const &...faceData) {
        if constexpr (kShockControl) {
            projectFlux(left, right, dim, leftCell, shocks.template face<V>(leftCell, dim));
        } else if constexpr (kMHD) {
            projectFlux(left, right, dim, leftCell, cleaningSpeed_);
        } else if constexpr (useMomentLimiter) {
            projectEulerFlux<kDimensionCount - 1>(left, right, dim, leftCell);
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
                // Each strip already holds its half of the numerical flux.
                for (int f = 0; f < kFieldCount; ++f) {
                    left[f][node] += right[f][node];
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
                    if constexpr (requires { domain.flux(inside, cleaningSpeed_, side); }) {
                        return domain.flux(inside, cleaningSpeed_, side);
                    } else {
                        return domain.flux(inside, cleaningSpeed_);
                    }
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

    template <typename V, typename Motion>
    void volumeTerms(Type scale, Subgrid& stage, size_t i, bool accumulate,
        std::array<std::array<V, kNodeVolume>, kFieldCount> const &nodes, auto const &closures,
        Motion const& motion) {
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
                        } else if constexpr (!std::is_same_v<Motion, std::nullptr_t>) {
                            return state.movingFlux(dim, motion.template speed<false>(dim, node));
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
                if constexpr (kSpecies) {
                    if (species_.started) {
                        auto& out = species_.increments[species_.stage];
                        int hostCount = species_.count;
#ifdef ASTROTIGER_CUDA
                        if constexpr (kSpeciesDevice) {
                            if (deviceSpecies_.active) {
                                hostCount = 0;
                                deviceSpecies_.volume.template capture<V>(species_, scale, i, dim,
                                    [&](int q) {
                                        return flux[kDimensionCount][q] / nodes[kDimensionCount][q];
                                    });
                            }
                        }
#endif
                        for (int s = 0; s < hostCount; ++s) {
                            auto values =
                                dgSynthesize<V, kDimensionCount, kModeCount, kSolverQuadrature,
                                    degree>(species_.trial.template load<V, kModeVolume>(s, i));
                            for (int q = 0; q < kNodeVolume; ++q)
                                values[q] *= flux[kDimensionCount][q] / nodes[kDimensionCount][q];
                            dgAnalyzeDerivativeInPlace<V, kDimensionCount, kModeCount,
                                kSolverQuadrature, degree>(dim, values);
                            auto terms = out.template load<V, kModeVolume>(s, i);
                            for (int low = 0; low < kLowerModes; ++low)
                                terms[ModeTable::pairs[dim][low].high] += scale * values[low];
                            out.store(s, i, terms);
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
        if constexpr (!std::is_same_v<Motion, std::nullptr_t>) {
            Type const dt = kHalf * scale * cellWidth_;
            for (int m = 0; m < kModeVolume; ++m) {
                motion.addSource(increment, m, dt, cell_simd::load<V>(np1State_[0][m], i),
                    cell_simd::load<V>(np1State_[1][m], i), cell_simd::load<V>(np1State_[2][m], i));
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
        size_t slots;
        std::valarray<Type> data;

        explicit FaceStrip(size_t count)
          : slots(count)
          , data(kFaceFields * kNodeSurface * count) {}

        template <typename V, int count = kNodeSurface>
        auto load(size_t index) const {
            std::array<std::array<V, count>, kFaceFields> result;
            for (int field = 0; field < kFaceFields; ++field) {
                for (int q = 0; q < count; ++q) {
                    result[field][q] =
                        cell_simd::load<V>(data, index + (field * kNodeSurface + q) * slots);
                }
            }
            return result;
        }

        template <int count = kNodeSurface, typename V>
        void store(size_t index, FaceValues<V> const& face) {
            for (int field = 0; field < kFaceFields; ++field) {
                for (int q = 0; q < count; ++q) {
                    cell_simd::store(
                        data, index + (field * kNodeSurface + q) * slots, face[field][q]);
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
                auto const split = nodeState(nodes, q).template splitFlux<true>(
                    dg::face2axis(face), dg::face2sign(face), closures[kModeCount == 1 ? 0 : q],
                    faceData...);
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
        recordMass(dim, leftCell, left, leftCell, rightCell, scale);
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
#ifdef ASTROTIGER_CUDA
        beginSpeciesTransport();
#endif
        auto const strides = interior.strides();
        ShockControl shocks;
        if constexpr (kShockControl) {
            detectShocks(shocks, stage, accumulate);
        }
        int const width = int(interior.span(kLast));
        size_t slots = size_t(width) + 1;
        for (int d = 0; d < kLast; ++d) {
            slots += strides[d];
        }
        FaceStrip positive(slots), negative(interiorWidth ? slots : size_t(width) + 1);
        Box<1, int> const row(width);
        bool const wrap = interiorWidth > 0 && !domain.physical(kLast);
        Box<1, int> const interfaces(width - int(!wrap));
        forEach(interior.slice(kLast, 0), [&](auto const& point) {
            size_t const start = interior.flatten(point);
            forEachSimd<Type>(row, [&]<typename V>(auto const& x) {
                size_t const i = start + x[0];
                auto const nodes = solutionNodes<V>(i);
                // Lobatto endpoints are volume nodes. Keep one closure solve
                // per distinct node, local to this pack of cells.
                auto const closures = [&] {
                    if constexpr (kGray || kHelmholtz) {
                        constexpr int count = kModeCount == 1 ? 1 : kNodeVolume;
                        std::array<typename State<V>::Closure, count> values;
                        if constexpr (kHelmholtz) {
                            auto const plasma = plasmaNodes<V>(stageSpecies(), i);
                            for (int q = 0; q < count; ++q)
                                values[q] = nodeState(nodes, q).close(plasma[q]);
                        } else {
                            for (int q = 0; q < count; ++q)
                                values[q] = nodeState(nodes, q).close();
                        }
                        return values;
                    } else {
                        return std::array<V, 0>{};
                    }
                }();
                withMotion<V>(i, [&](auto const& motion) {
                    volumeTerms(scale, stage, i, accumulate, nodes, closures, motion);
                });
                positive.store(x[0],
                    endpoints(nodes, dg::toFace(kLast, +1), closures, faceData...));
                negative.store(x[0],
                    endpoints(nodes, dg::toFace(kLast, -1), closures, faceData...));
                size_t offset = size_t(width) + 1;
                for (int dim = 0; dim < kLast; ++dim) {
                    size_t const stride = strides[dim];
                    size_t const slot = offset + i % stride;
                    auto const low = endpoints(nodes, dg::toFace(dim, -1), closures, faceData...);
                    if (point[dim] == 0) {
                        if constexpr (interiorWidth > 0) {
                            negative.store(slot, low);
                        }
                    } else {
                        auto left = positive.template load<V>(slot);
                        addInterface(scale, stage, dim, i - stride, i, left, low, shocks, faceData...);
                    }
                    auto high = endpoints(nodes, dg::toFace(dim, +1), closures, faceData...);
                    if (point[dim] == interior.span(dim) - 1 && !domain.physical(dim)) {
                        if constexpr (interiorWidth > 0) {
                            size_t const first = i - (kInteriorWidth - 1) * stride;
                            addInterface(scale, stage, dim, i, first, high,
                                negative.template load<V>(slot), shocks, faceData...);
                        }
                    } else {
                        positive.store(slot, high);
                    }
                    offset += stride;
                }
            });
            // Shift the right states by one across SIMD packs. Reuse their
            // slots for the modal flux, including a copy at the periodic seam.
            if (wrap) {
                negative.store(width, negative.template load<Type>(0));
            }
            forEachSimd<Type>(interfaces, [&]<typename V>(auto const& x) {
                size_t const j = x[0];
                auto left = positive.template load<V>(j);
                projectInterface(left, negative.template load<V>(j + 1), kLast, shocks, start + j,
                    faceData...);
                recordMass(kLast, start + j, left, start + j, start + j + 1, scale);
                negative.template store<kModeSurface>(j + 1, left);
            });
            if (wrap) {
                negative.template store<kModeSurface>(0, negative.template load<Type>(width));
            } else if constexpr (interiorWidth == 0) {
                // AMR supplies both exterior fluxes. The final slot stays zero.
                negative.template store<kModeSurface>(0, FaceValues<Type>{});
            } else if constexpr (kPhysical) {
                auto low = negative.template load<Type>(0);
                auto high = positive.template load<Type>(width - 1);
                projectBoundary(low, start, kLast, -1);
                projectBoundary(high, start + width - 1, kLast, +1);
                recordMass(kDimensionCount, (kLast * interior.volume() + start) / width, low, start,
                    start, scale, -1);
                recordMass(
                    kLast, start + width - 1, high, start + width - 1, start + width - 1, scale, 1);
                negative.template store<kModeSurface>(0, low);
                negative.template store<kModeSurface>(width, high);
            }
            forEachSimd<Type>(row, [&]<typename V>(auto const& x) {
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
                    size_t const start = side < 0 ? 0 : interior.volume() - kInteriorWidth;
                    for (int j = 0; j < kInteriorWidth; ++j) {
                        auto face = strip.template load<Type>(kInteriorWidth + 1 + j);
                        projectBoundary(face, start + j, 0, side);
                        recordMass(side < 0 ? kDimensionCount : 0, start + j, face, start + j,
                            start + j, scale, side);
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
#ifdef ASTROTIGER_CUDA
        finishSpeciesTransport(scale);
#endif
        if constexpr (kMHD) {
            if (ct_) {
                ct_.finish(kHalf * scale, stage, accumulate);
            }
        }
    }
};
