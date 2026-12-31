// Advance a uniform DG block or a rectangular AMR patch with Runge–Kutta or ADER.
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <experimental/simd>
#include <functional>
#include <limits>
#include <memory>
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
#ifdef OCTOII_CUDA
#include "cuda_hydro.hpp"
#endif
#include "cuda_radiation.hpp"
#include "detonation.hpp"
#include "dg/dg_m1.hpp"
#include "dg/dg_transforms.hpp"
#include "euler_moments.hpp"
#include "euler_state.hpp"
#include "face.hpp"
#ifdef OCTOII_REACTIVE_HYDRO
#include "nuclear_dg.hpp"
#endif
#ifdef OCTOII_NUCLEAR_CUDA
#include "nuclear_gpu_helmholtz.hpp"
#endif
#include "runge_kutta.hpp"
#include "silo_output.hpp"
#include "simd.hpp"
#include "species.hpp"
#include "species_ader.hpp"
#ifdef OCTOII_CUDA
#include "species_faces.hpp"
#include "species_positivity.hpp"
#include "species_volume.hpp"
#endif
#include "stellar_composition.hpp"
#include "transverse_shocks.hpp"
#include "weno_grid.hpp"
#include "weno_species.hpp"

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
    bool patchFlux = interiorWidth == 0 || std::is_same_v<Integrator, Ader>>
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
    // The flux policy (including transverse shocks) is independent of the
    // Newtonian moment limiter, which also runs on fixed-width RK blocks.
    static constexpr bool useMomentLimiter = requires { typename State<Type>::PrimitiveJumps; };
    static constexpr bool kComponentBasis = requires { typename State<Type>::ComponentBasis; };
    static constexpr bool kHelmholtz = requires { requires State<Type>::kHelmholtz; };
    static constexpr bool kSRHD = requires { requires State<Type>::kSRHD; };
    static_assert(!kAder || (patchFlux && useMomentLimiter && !kHelmholtz));
    static_assert(interiorWidth != 0 || useMomentLimiter || kSRHD);
    static constexpr bool kMHD = requires { requires State<Type>::kMHD; };
    static constexpr bool kGray = requires { State<Type>::kMomentOrder; };
    static constexpr bool kSource = requires(Domain d) { d.work; };
    static constexpr bool kPhysical = !std::is_same_v<Domain, PeriodicDomain>;
    static constexpr bool kM1 = requires { requires State<Type>::kM1; };
    // Fixed-width grids own both ends even when using the AMR limiter.
    // Runtime patches instead use owner flags assembled across real mortars.
    static constexpr bool kShockControl = interiorWidth > 0 &&
        kDimensionCount > 1 &&
        std::is_same_v<State<Type>, EulerStateHLLC<Type, kDimensionCount>>;
    static constexpr bool kPatchShocks = interiorWidth == 0 && kDimensionCount > 1 &&
        !kSRHD && !kHelmholtz && useMomentLimiter;
    struct NoShockFlags {};
    [[no_unique_address]] std::conditional_t<kPatchShocks, std::vector<unsigned char>, NoShockFlags>
        shockFlags_;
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
#ifdef OCTOII_CUDA
    // A mortar-only export is insufficient for a source-free ADER drift.
    static constexpr bool kPredictorMeans = requires {
        requires astro_cuda::hydro::Batch<kDimensionCount, false>::exportsMomentumMeans;
    };
#endif
    using Subgrid = State<std::array<std::valarray<Type>, kModeVolume>>;
    using FaceType = Face<kDimensionCount>;

public:
    auto const &shockFlags() const requires(kPatchShocks) {
        return shockFlags_;
    }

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

    static constexpr bool kSpecies = std::is_same_v<Type, double> &&
        (kSRHD || kHelmholtz || requires { typename State<Type>::PrimitiveJumps; });
    species::Block species_;
    static constexpr bool kAbel = std::is_same_v<State<Type>, EulerStateHLLC<double, dimensionCount>>;
#ifdef OCTOII_REACTIVE_HYDRO
    static constexpr bool kReactive = kAbel || kHelmholtz;
#else
    static constexpr bool kReactive = kAbel;
#endif
    static bool reacting() {
        if constexpr (kAbel)
            return getOptions().abel.hydro;
#ifdef OCTOII_REACTIVE_HYDRO
        if constexpr (kHelmholtz)
            return getOptions().burn.hydro;
#endif
        return false;
    }

    struct NoHeat {};
    [[no_unique_address]] std::conditional_t<kReactive, double, NoHeat> sourceHeat_{};

    double halfSourceStep(double step, int substeps = 0,
        [[maybe_unused]] detonation::Patch guard = {},
        [[maybe_unused]] double physicalStep = 0., [[maybe_unused]] double scale = 1.) requires(kReactive) {
        double heat = 0.;
        if constexpr (kAbel) {
            heat = abel::react<dimensionCount, modeCount, degree, InvalidMean>(
                np1State_, species_, 0.5 * (physicalStep ? physicalStep : step), substeps != 0, scale);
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
#ifdef OCTOII_REACTIVE_HYDRO
        if constexpr (kHelmholtz) {
            heat = nuclear::react<dimensionCount, modeCount, degree, InvalidMean>(
                np1State_, species_, 0.5 * step, substeps != 0, guard);
            // The source may not erase gas modes to rescue its own failed solve.
            checkPlasma(np1State_, interior, species_, [](auto, auto const&) { throw InvalidMean(); });
        }
#endif
        if constexpr (interiorWidth > 0 && kSpecies)
            reconstructSpecies();
        if (substeps && step / substeps > estimateTimeStep())
            throw InvalidMean("Post-reaction CFL violation");
        return heat;
    }
#ifdef OCTOII_CUDA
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
            work.active = species_.started && (!interiorWidth || !getOptions().hydro.weno()) &&
                astro_cuda::enabled(species_.density.size());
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

    // Recover uniform centers with the same addition order for shifted origins.
    Type cellCenter(int origin, int coordinate) const {
        return (Type(origin) + Type(coordinate) + kHalf) * cellWidth_;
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
#ifdef OCTOII_CUDA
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
                    if constexpr (interiorWidth > 0) {
                        if (getOptions().hydro.weno()) {
                            // The constant face mode also averages over time for ADER.
                            b.transfer(d, slot + j)[s] += b.weight * modal[0];
                            double const amount = (scale * kHalf) * modal[0];
                            if (boundary >= 0)
                                derivative.density[s * b.cells + l] -= amount;
                            if (boundary <= 0)
                                derivative.density[s * b.cells + r] += amount;
                            return;
                        }
                    }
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

    void reconstructSpecies() requires(interiorWidth > 0 && kSpecies) {
        if (species_.count && getOptions().hydro.weno()) {
            weno::speciesModes<dimensionCount, modeCount, degree, interiorWidth>(
                species_, species_.count, interior, domain);
            species_.template limit<dimensionCount, modeCount, degree>(
                species_.count, np1State_.getDensity());
        }
    }

    void advectSpecies(Type *nextCfl = nullptr)
        requires(interiorWidth > 0)
    {
        if constexpr (kSpecies) {
            if (species_.count) {
                auto const blocks = [&](auto const& f) { f(species_, np1State_.getDensity()[0]); };
                auto const faces = [&](auto const& visit) {
                    species_.template faces<true>(
                        interior, true, [&](int d) { return domain.physical(d); }, visit);
                };
                auto const validate = [&] {
                    // Form the endpoint polynomial only after donor correction and
                    // roundoff balancing. Check the EOS before committing the step.
                    if (getOptions().hydro.weno())
                        weno::speciesModes<dimensionCount, modeCount, degree, interiorWidth>(
                            species_.trial, species_.count, interior, domain);
                    if constexpr (kHelmholtz) {
                        if (nextCfl) {
                            std::array<Type, kDimensionCount> speeds;
                            checkSpeciesEndpoint(&speeds);
                            *nextCfl = waveTimeStep(speeds);
                            return;
                        }
                    }
                    checkSpeciesEndpoint();
                };
#ifdef OCTOII_CUDA
                if constexpr (kSpeciesDevice) {
                    if (!getOptions().hydro.weno() && (species_.deviceStages ||
                            (species_.count > 1 && astro_cuda::enabled(species_.density.size())))) {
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
                if (!nextCfl)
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
                    Type const center = cellCenter(origin[dim], point[dim]);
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
                ct_.initialize(cellWidth_, [&](int d, int i) {
                    return cellCenter(origin[d], i);
                }, initialState, np1State_);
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
#ifdef OCTOII_REACTIVE_HYDRO
                        nuclear::initializeMixture(
                            (interiorWidth ? 0 : origin[0]) + int(i / stride), width, fractions);
#else
                        species::bands((interiorWidth ? 0 : origin[0]) + int(i / stride), width, fractions);
#endif
                    }, true);
            }
        }
        if constexpr (interiorWidth > 0)
            if (getOptions().hydro.weno())
                reconstructWeno();
        if constexpr (interiorWidth > 0 && kHelmholtz && kSpecies)
            reconstructSpecies();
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
        reconstructSpecies();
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
        reconstructSpecies();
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
        // A modal checkpoint can seed a finite-volume run. Rebuild the
        // slopes in the staging buffer before validation and the first CFL.
        if (getOptions().hydro.weno()) {
            if constexpr (requires { nState_.getTau(); })
                checkMeans(nState_);
            if constexpr (kModeVolume > 1) {
                wenoModes(nState_, nState_);
                if constexpr (requires { nState_.getTau(); })
                    applySums(nState_, nullptr, false, &nState_);
            }
            if constexpr (kSpecies) {
                if (count) {
                    weno::speciesModes<dimensionCount, modeCount, degree, interiorWidth>(
                        incoming, count, interior, domain);
                    incoming.template limit<dimensionCount, modeCount, degree>(
                        count, nState_.getDensity());
                }
            }
        }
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
        origin_ = origin;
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

    // Step snapshots, boundary data, signal speeds and diagnostics.
#include "hyper_subgrid/timestep.ipp"

    // ADER and Runge–Kutta integration, source terms and retry.
#include "hyper_subgrid/advance.ipp"

    // Modal evaluation, physical bounds and entropy synchronization.
#include "hyper_subgrid/admissibility.ipp"

    // Slope limiting, moment projection and positivity scaling.
#include "hyper_subgrid/limiter.ipp"

    // DG volume and face terms and assembly of the spatial derivative.
#include "hyper_subgrid/flux.ipp"
};
