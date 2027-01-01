// 2D and 3D DG hydro on disjoint rectangular patches. Periodic by default.
#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <optional>
#include <ratio>
#include <span>
#include <stdexcept>
#include <type_traits>
#include <utility>
#include <vector>

#include "ader.hpp"
#include "amr_distribution.hpp"
#include "amr_exchange.hpp"
#include "amr_faces.hpp"
#include "amr_frame.hpp"
#include "amr_halo_fields.hpp"
#include "amr_parallel.hpp"
#include "cosmology.hpp"
#include "cuda_hydro_cache.hpp"
#include "euler_state.hpp"
#include "hyper_subgrid.hpp"
#include "problems.hpp"
#include "runge_kutta.hpp"
#include "species.hpp"

namespace astro_cuda::hydro {
class EulerCycle;
}

namespace dust {
class CoupledStep;
}

namespace amr {

template <typename T, int D>
using AirState = EulerState<T, D, RiemannSolver::hllc, std::ratio<7, 5>>;

template <typename Integrator, int D = 2, template <typename, int> class Model = EulerStateHLLC>
class HydroImpl {
    static_assert(D == 2 || D == 3);
    using Point = PointD<D>;
    using Ghost = GhostD<D>;
    using Exchange = ExchangePlanD<D>;

public:
    static constexpr int dimensions = D;
    static constexpr int order = problems::kHydro.order;
    using RK = RungeKutta<double, order>::type;
    using State = Model<double, D>;
    static constexpr bool isSrhd = requires { requires State::kSRHD; };
    static constexpr bool isHelmholtz = requires { requires State::kHelmholtz; };
    static constexpr bool isAir = std::is_same_v<State, AirState<double, D>>;
    static constexpr bool hasTracer = !isSrhd && !isHelmholtz;
    static_assert(hasTracer || std::is_same_v<Integrator, RK>);
    using Grid = HyperSubgrid<double, D, 0, order, Integrator, Model, Degree::total, void,
        TransverseShocks<D>, PeriodicDomain, hasTracer>;
    using Fields = Grid::Subgrid;
    using Initial =
        std::function<typename Grid::template State<double>(std::array<double, D> const&)>;
    using Layout = std::vector<PatchBox<D>>;

    HydroImpl(int width, int levels, LayoutMode mode = LayoutMode::patch, int blockSize = 4,
        Options::Grid::Omega omega = {}, cosmology::ScaleFactor scale = {});
    cosmology::ScaleFactor const &scale() const {
        return scale_;
    }
    // Defined in amr_shadow.hpp. Keep one coarsened patch per active leaf.
    struct ShadowSeed {};
    HydroImpl(HydroImpl const &fine, ShadowSeed) requires(hasTracer);
    // Select physical faces before partitioning the exchange plan. An owner
    // stores complete patches and compact remote boundary strips.
    HydroImpl(int width, int levels, Layout const &layout, std::vector<size_t> owners,
        Options::Grid::Omega omega = {}, cosmology::ScaleFactor scale = {},
        bool keepIndex = false, bool diode = false);
    size_t leafAt(Point const &finestCell) const {
        return exchange_.index.locate(layout_, levels_, finestCell);
    }
    LayoutIndex<D> const &spatialIndex() const {
        return exchange_.index;
    }
    Cell locateCell(int level, Point x) const {
        return exchange_.locate(layout_, level, x);
    }
    Layout const &layout() const {
        return layout_;
    }
    size_t owner(size_t p) const {
        return partition_ ? partition_->owner(p) : 0;
    }
    bool partitioned() const {
        return partition_.has_value();
    }
    bool owns(size_t p) const {
        return !partition_ || partition_->owns(p);
    }
    size_t payloadBytes() const {
        return partition_ ? partition_->bytes : 0;
    }
    size_t packets() const {
        return partition_ ? partition_->packets : 0;
    }
    Options::Grid::Omega const& omega() const {
        return omega_;
    }
    AmrFrame frame(double time) const requires (D == 3) {
        return AmrFrame(time, Options::Grid{.omega = omega_, .scale = scale_});
    }
    LayoutMode layoutMode() const {
        return mode_;
    }
    int blockSize() const {
        return blockSize_;
    }
    int baseWidth() const {
        return width_;
    }
    int maxLevel() const {
        return levels_;
    }
    size_t size() const {
        return grids_.size();
    }
    size_t cells() const;
    PatchBox<D> const& region(size_t p) const {
        return layout_[p];
    }
    Fields const& state(size_t p) const {
        hostState();
        return grids_[p].state();
    }
    Fields& state(size_t p) {
        hostState(true);
        return grids_[p].np1State_;
    }

    // Reset is for fresh initial conditions and checkpoints. Regrid transfers
    // the completed solution and conserves every field's integral.
    void reset(Layout const& layout);
    void restore(Layout const& layout, std::span<Fields> fields, bool advancing,
        std::span<species::Block> remapped = {});
    // The callback receives comoving coordinates and returns physical peculiar
    // fields. With expansion, state() and totals() use supercomoving units.
    void initialize(Initial const& initial);
    using Mixture = std::function<void(std::array<double, D> const&, std::span<double>)>;
    void initializeSpecies(int count, Mixture const& mixture = {});
    // HPX workers receive only the owned coefficients from the console.
    void allocateSpecies(int count) {
        setSpecies(count, nullptr);
    }
    species::Field& speciesField(size_t p) {
        hostState(true);
        return grids_[p].species_;
    }
    int speciesCount() const {
        return speciesCount_;
    }
    std::span<double const> species(size_t p) const {
        hostState();
        return grids_[p].species();
    }
    std::span<double const> speciesModes(size_t p) const {
        hostState();
        return grids_[p].speciesModes();
    }
    void regrid(Layout const& layout);
    // A resident hierarchy keeps the old partition until the new owners
    // have accepted all restricted averages and the shared moment budget.
    using Donor = std::function<double const *(size_t, size_t)>;
    void prepareProjection();
    bool projectOwners(HydroImpl &next, Donor const &remote);
    void checkOwnedRestart(bool advancing);
    void exchangeTagFields();
    // A synchronized gravity update needs the old field only if tagging
    // requests a new layout. An empty candidate leaves the mesh untouched.
    Layout taggedLayout(double threshold) const;
    // Keep the current leaves if coarsening has no admissible projection.
    bool applyTaggedLayout(Layout next) {
        return !next.empty() && tryRegrid(next);
    }
    bool adapt(double threshold);
    bool takeLimitedGravity() requires(isHelmholtz && D == 3) {
        return std::exchange(diode_.limited, false);
    }
    bool diodeEnabled() const requires(isHelmholtz && D == 3) {
        return diode_.enabled;
    }
    // Local meshes retain this setting across regrid and restore. Owners
    // must select it in the constructor, before planning remote traces.
    void enableDiode() requires(isHelmholtz && D == 3);
    // Local, modal RK comparison only. A coupled step rechecks the
    // endpoint after partial-density transport, before the next kick.
    void enableRotationLimiter() requires(isHelmholtz && D == 3) {
        auto const &h = getOptions().hydro;
        if (partition_ || !diode_.enabled || h.weno() || !h.localPlasma() || h.composition.size() < 2)
            throw std::invalid_argument("Rotation limiter requires local diode DG with a plasma mixture");
        diode_.preserveRotation = true;
    }
    // Owner-local signed outward integrals on the unit cube over the last accepted
    // step: momentum, mass, gas energy, and potential carried by lost mass.
    std::array<double, 6> lastOutflow() const requires(isHelmholtz && D == 3) {
        return diode_.loss;
    }
    double lastOutflowJz() const requires(isHelmholtz && D == 3) {
        return diode_.angular;
    }
    void outflowPotential(std::vector<std::vector<double>> const &mid)
        requires(isHelmholtz && D == 3);
    // A split source updates the state immediately before transport. Its
    // acceleration bound is the sum of the component maxima in mesh units.
    struct Kick {
        std::function<void(size_t, Fields &, double)> apply;
        double maxAcceleration = 0;
        bool recordMass = false;
        double length = 1.;  // Hydro transports across a unit cube in either frame.
        struct Clocks {
            cosmology::State start;
            double particleLimit;  // Bound on integral dt/a^2, before division by L.
            bool mixed;
            cosmology::Interval interval;
            double firstKick;
        };
        Clocks *accepted = nullptr;
    };
    // Return the elapsed time between synchronized states. Counts exclude retries.
    double advance(double time, double finalTime,
        TimeStepping stepping = TimeStepping::synchronized, Kick const &kick = {});

    // Only consecutive unmodified states may consume the previous endpoint
    // speeds. Reset on regrid or after external state or EOS changes.
    auto hydroStepper(TimeStepping stepping) & requires(isHelmholtz) {
        return [this, stepping, ready = false](double time, double stop, bool reset = false) mutable {
            if (reset)
                ready = false;
            return advanceImpl(time, stop, stepping, {}, &ready);
        };
    }
    // For a recorded step, report transfers positive from left to right
    // in each cell's density units. Interior patches can run concurrently.
    // A shared face appears on both owners with a compact remote index.
    template <typename F>
    void visitMassFluxes(F const &visit) {
        onOwners([&](size_t p) {
            auto &grid = grids_[p];
            if (!grid.species_.storage.empty()) {
                grid.species_.faces(grid.interior, false, PeriodicDomain::physical,
                    [&](auto &, size_t i, double dl, auto &, size_t j, double dr) {
                        visit(Cell{int(p), int(i)}, Cell{int(p), int(j)}, dl, dr);
                    });
            }
        });
        double const fraction = levels_ ? 1. / refinementPower(D) : 1.;
        for (size_t k = 0; k < interfaceMass_.size(); ++k) {
            auto const &[left, right, axis, half] = exchange_.interfaces[k];
            double const l = grids_[left.patch].cellWidth_;
            double const r = grids_[right.patch].cellWidth_;
            double const transfer = interfaceMass_[k] / std::min(l, r);
            double const coarse = transfer * fraction;
            visit(left, right, l > r ? coarse : transfer, r > l ? coarse : transfer);
        }
    }
    void clearMassFluxes();
    void exchangeGravityPotential(std::vector<std::vector<double>> &phi, bool endpoint = false);
    // A gravitational energy debit can cross the cold EOS curve even
    // while internal energy remains positive. Limit gas and species
    // together, preserving all means, after settling the face work.
    void limitGravityWork(size_t p) requires(isHelmholtz) {
        auto &grid = grids_[p];
        bool limited = false;
        Grid::checkPlasma(grid.np1State_, region(p).box, grid.species_,
            [&](auto, auto const &) { limited = true; });
        // checkPlasma already handles local mixtures. Passive tracers
        // and a sole species must also follow a flattened gas density.
        if constexpr (D == 3)
            if (limited && diode_.enabled)
                std::atomic_ref(diode_.limited).store(true, std::memory_order_relaxed);
        if (limited && speciesCount_ && (speciesCount_ == 1 || !getOptions().hydro.localPlasma()))
            grid.species_.template limit<D, order, Degree::total>(speciesCount_, grid.np1State_.getDensity());
    }
    // The face topology also exists immediately after remapping, before
    // any transport. Visit in layout order with the same compact ghost
    // indices as visitMassFluxes. Each mixed subface is a separate pair.
    template <typename F>
    void visitNeighborFaces(F const &visit) const {
        for (int p = 0; p < int(size()); ++p) {
            if (!owns(p)) {
                continue;
            }
            auto const &box = region(p).box;
            for (int d = 0; d < D; ++d) {
                int const stride = box.strides()[d];
                forEach(box.shrink(d, {0, 1}), [&](Point x) {
                    int const i = box.flatten(x);
                    visit(Cell{p, i}, Cell{p, i + stride}, d);
                });
            }
        }
        for (auto const &face : exchange_.interfaces) {
            visit(face.left, face.right, face.axis);
        }
    }
    template <typename F>
    void visitNeighbors(F const &visit) const {
        visitNeighborFaces([&](Cell a, Cell b, int) { visit(a, b); });
    }
    size_t lastCellUpdates() const {
        return lastCellUpdates_;
    }
    int lastFineSteps() const {
        return lastFineSteps_;
    }
    std::array<double, D + 2> totals() const;
    static bool reacting() {
        return Grid::reacting();
    }
#ifdef OCTOII_REACTIVE_HYDRO
    // Enable identically on all owners, including after restart or repartition.
    void enableDetonation(detonation::Policy const &policy = {}) requires(isHelmholtz) {
        policy.validate();
        if (!reacting())
            throw std::invalid_argument("Detonation requires reacting AMR");
        crossingFraction_ = policy.fraction;
    }
    // Collective on partitioned meshes. Remote patches have empty rows.
    auto detonationRates() requires(isHelmholtz) {
        return guardedRates({}, 0.);
    }
    double lastNuclearHeat() const requires(isHelmholtz) {
        return lastSourceHeat();
    }
#endif
    // Owner contribution, summed once in the interval replies.
    double lastSourceHeat() const requires(Grid::kReactive) {
        double heat = 0;
        for (size_t p = 0; p < size(); ++p) {
            if (owns(p)) {
                double const h = grids_[p].cellWidth_;
                heat += (D == 2 ? h * h : h * h * h) * grids_[p].lastSourceHeat();
            }
        }
        return heat;
    }

private:
    struct Diode {
        bool enabled = false, preserveRotation = false;
        alignas(std::atomic_ref<bool>::required_alignment) bool limited = false;
        double angular = 0;
        std::array<double, 6> loss{};
        // One entry per boundary patch. Reconstruct faces in plan order.
        struct Strip {
            int patch;
            size_t first;
        };
        std::vector<Strip> strips;
        size_t faces = 0;
        std::vector<double> transfer;
    };
    struct NoDiode {};
    [[no_unique_address]] std::conditional_t<isHelmholtz && D == 3, Diode, NoDiode> diode_;
    void indexDiode() requires(isHelmholtz && D == 3);
    void diodeFaces(int start, auto const &visit) requires(isHelmholtz && D == 3) {
        for (auto const &[p, first] : diode_.strips) {
            if (layout_[p].level < start)
                continue;
            size_t k = first;
            exchange_.forEachPhysicalFace(layout_, p, [&](Cell c, int axis, int sign) {
                visit(c, axis, sign, diode_.transfer.data() + k++ * (1 + size_t(speciesCount_)));
            });
        }
    }
    void diodeFlux(Cell c, int axis, int sign, double *transfer, double dt, int stage)
        requires(isHelmholtz && D == 3);
#ifdef OCTOII_REACTIVE_HYDRO
    std::vector<std::vector<double>> guardedRates(Kick const &kick, double half)
        requires(isHelmholtz);
    struct NoDetonation {};
    [[no_unique_address]] std::conditional_t<isHelmholtz, double, NoDetonation> crossingFraction_{};
#endif
    friend class astro_cuda::hydro::EulerCycle;
    template <class Gas>
    friend class RadiationHydro;
    friend class ::dust::CoupledStep;
    // Between completed cycles, nState_ is free until the next stage zero.
    Fields &sourceScratch(size_t p) {
        return grids_[p].nState_;
    }
    void setSpecies(int count, Mixture const* initial);
    static constexpr bool kAder = std::is_same_v<Integrator, Ader>;
    using Modes = typename Grid::template Modes<double>;
    using Moments = typename Grid::Moments;
    using FaceFlux = std::array<std::array<double, Grid::kModeSurface>, Grid::kFieldCount>;
    struct Prediction {
        // RK increment weights or ADER temporal Legendre P1 and P2.
        double k0 = 0, k1 = 0;
        double aderMode(int m, auto const &value) const {
            static_assert(order == 3);
            using Basis = ader::Basis<D, order, Degree::total>;
            int const zero = Basis::average[m];
            int const one = Basis::time[zero].higher;
            double result = value(zero);
            if (one >= 0) {
                // The dyadic corner-only history omits P1 at the midpoint.
                if (k0 != 0)
                    result += k0 * value(one);
                int const two = Basis::time[one].higher;
                if (two >= 0)
                    result += k1 * value(two);
            }
            return result;
        }
    };
    struct Stage {
        int index;
        int firstLevel;
        // One-level balance leaves at most one waiting donor level.
        int waitingStep = 0;
        std::uint8_t const *bins = nullptr;
        int level(Layout const &layout, size_t p) const {
            if constexpr (kAder)
                if (bins) return bins[p];
            return layout[p].level;
        }
        int substep(int parent) const {
            return parent < firstLevel ? waitingStep : 0;
        }
        Prediction coarse(int level) const;
        Prediction fine() const;
    };
    Exchange planFor(Layout const& layout) const;
    void install(Layout const& layout, Exchange&& plan, std::span<Fields> fields = {},
        std::span<species::Block> remapped = {});
    void recordMass(Interface const& face, double mass);
    double advanceImpl(double time, double finalTime, TimeStepping stepping,
        Kick const &kick, bool *carry);
    void advectSpecies(bool retainMass, bool saveSpeeds);
    Modes sample(int level, Point point, Moments* removed, Donor const *remote = nullptr) const;
    using Partial = std::array<double, Grid::kModeVolume>;
    Partial sampleSpecies(int level, Point point, int s, Donor const *remote = nullptr) const;
    using SpeciesFlux = std::array<double, Grid::kModeSurface>;
    using MassModes = std::array<double, kAder ? Grid::kModeVolume : Grid::kModeSurface>;
    void transportSpecies(Interface const& face, MassModes const& mass, double dt, Stage stage,
        int timeChild = -1, SpeciesFlux* correction = nullptr, bool provisional = false,
        std::array<double, 2> scale = {1., 1.});
    bool tryRegrid(Layout const &layout);
    bool correctRemap(Layout const &layout, std::span<Fields> fields,
        std::span<Moments> removed) requires(hasTracer);
    auto predict(Cell cell, int field, Prediction weights) const;
    void detectShocks(Stage stage) requires(hasTracer);
    bool transverseShock(Interface const &face) const;
    Fields padded(int patch, Stage stage) const;
    auto& limiterStorage(int patch, int stage);
    void limit(int scratch, Stage stage, bool check = true,
        std::span<Moments> budget = {}, bool synchronized = false);
    void restoreMoments(int scratch, std::span<Moments> budget) requires(hasTracer);
    void synchronizeTau(int patch, Stage stage) requires(hasTracer);
    size_t faceIndex(Cell cell, RotationSample<order> &sample) const {
        if constexpr (D == 3 && hasTracer) {
            if (!owns(cell.patch) && omega_.rotating()) {
                sample.donor = &region(cell.patch).box;
                return partition_->donorIndex(cell);
            }
        }
        return cell.index;
    }
    FaceFlux solve(Interface const& face, Prediction coarse, Prediction fine,
        bool provisional = false, std::array<double, 2>* scale = nullptr) const
        requires(!kAder);
    FaceFlux aderFlux(
        Interface const &face, int timeChild, int timeDelta, RotationSample<order> sample, MassModes *mass) const
        requires(kAder);
    void lift(Interface const& face, int sign, FaceFlux const& flux, double dt, int stage);
    void subcycleFlux(Interface const& face, FaceFlux& correction, double fineDt, Stage stage)
        requires(!kAder);
    bool varyingRotation() const {
        return D == 3 && omega_.rotating() && omega_.clock == RotationClock::physical &&
            (scale_.rate != 0 || scale_.hubbleConstant != 0);
    }
    void checkFrame() const;
    Options::Grid::Omega solverOmega(double a) const;
    void attempt(double dt, int coarsest, int finest, cosmology::State startScale,
        bool distributedGpu, bool retainMass, bool replayCpu, bool saveSpeeds,
        std::uint8_t const *bins);

    int width_;
    int levels_;
    LayoutMode mode_;
    int blockSize_;
    Options::Grid::Omega omega_;
    cosmology::ScaleFactor scale_;
    std::optional<distributed::Partition<D>> partition_;
    using Trace = distributed::HydroTrace;
    void exchangeTraces(int start, Trace what,
        distributed::InteriorWork const *during = nullptr);
    template <typename F>
    void checkedPhase(F const &work);
    template <typename F>
    void onOwners(F const &work) {
        forPatches(size(), [&](size_t p) {
            if (owns(p)) {
                work(p);
            }
        });
    }
    FaceSchedule faces_;
    std::vector<std::array<double, D>> speeds_;
    Layout layout_;
    mutable std::vector<Grid> grids_;
    int speciesCount_ = 0;
#ifdef OCTOII_CUDA
    bool deviceComposition_ = false;
#endif
    std::vector<double> interfaceMass_, speciesMass_;
    std::vector<SpeciesFlux> speciesCorrections_;
    Exchange exchange_;
    std::vector<Fields> rollback_;
    std::vector<FaceFlux> corrections_;
    std::vector<Moments> moments_;
    mutable astro_cuda::hydro::EndpointCache<D, isSrhd> cudaBatch_;
    void hostState([[maybe_unused]] bool writable = false) const {
#ifdef OCTOII_CUDA
        if constexpr (hasTracer) {
            if (cudaBatch_.pending.load())
                publishEndpoint();
            if (writable && !cudaBatch_.exposed.load(std::memory_order_relaxed))
                cudaBatch_.exposed.store(true, std::memory_order_relaxed);
        }
#endif
    }
#ifdef OCTOII_CUDA
    void publishEndpoint() const requires(hasTracer);
    double advanceEndpoint(double time, double finalTime, int coarsest, int finest) requires(hasTracer);
#endif
    size_t lastCellUpdates_ = 0;
    int lastFineSteps_ = 0;
};

using Hydro = HydroImpl<RungeKutta<double, problems::kHydro.order>::type>;
template <int D>
using AirHydro = HydroImpl<Hydro::RK, D, AirState>;
using AderHydro = HydroImpl<Ader>;
using Hydro3D = HydroImpl<Hydro::RK, 3>;
using AderHydro3D = HydroImpl<Ader, 3>;

}    // namespace amr
