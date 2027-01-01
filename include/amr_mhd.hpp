// Explicit DG magnetohydrodynamics on the periodic leaf mesh.
#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <span>
#include <stdexcept>
#include <valarray>
#include <vector>

#include "amr_exchange.hpp"
#include "amr_magnetic_launch.hpp"
#include "amr_parallel.hpp"
#include "amr_potential.hpp"
#include "amr_ratio.hpp"
#include "mhd_state.hpp"
#include "options.hpp"

namespace amr {

template <int D, int N>
class MHD {
    using Basis = PotentialBasis<D, N>;
    template <typename V>
    using Node = MHDState<V, D>;
    static constexpr int M = kModeSize<D, N>, Q = N + 1, F = 9;
    using Point = PointD<D>;
    using Position = std::array<double, D>;
    using Modes = std::array<std::array<double, M>, F>;
    template <size_t count>
    using Values = std::array<std::array<double, count>, F>;
    using Face = Values<ipow(Q, D - 1)>;
    using Nodes = Values<ipow(Q, D)>;
    using Magnetic = typename Basis::Magnetic;

public:
    static constexpr int dimensions = D, order = N;
    using State = Node<double>;
    using Fields = MHDState<std::array<std::valarray<double>, M>, D>;
    using Layout = std::vector<PatchBox<D>>;
    using Potential = typename Basis::Potential;
    using Potentials = std::vector<std::vector<Potential>>;
    using Profile = std::function<State(Position const &)>;
    using VectorPotential = std::function<std::array<double, Basis::K>(Position const &)>;

    MHD(int width, int levels, LayoutMode mode = LayoutMode::patch, int blockSize = 4,
        double magneticDiffusivity = 0);
    double magneticDiffusivity() const {
        return diffusivity_;
    }
    bool useCT() const {
        return ct_;
    }
    int baseWidth() const {
        return width_;
    }
    int maxLevel() const {
        return levels_;
    }
    LayoutMode layoutMode() const {
        return mode_;
    }
    int blockSize() const {
        return blockSize_;
    }
    Options::Grid::Omega omega() const {
        return {};
    }
    size_t size() const {
        return layout_.size();
    }
    size_t cells() const;
    PatchBox<D> const &region(size_t p) const {
        return layout_[p];
    }
    Fields const &state(size_t p) const {
        return u_[p];
    }
    Fields &state(size_t p) {
        return u_[p];
    }
    Position const &background() const {
        return background_;
    }
    std::vector<Potential> const &potential(size_t p) const {
        return a_[p];
    }
    void setLimited(bool value) {
        if (value && (D != 2 || N != 2))
            throw std::invalid_argument("MHD slope limiting requires 2D order 2");
        limited_ = value;
    }
    void initialize(Profile const &profile, VectorPotential const &potential,
        Position const &background, bool limited = false);
    enum class RestoreProjection { recompute, retainValidated };
    void restore(Layout const &layout, std::span<Fields> fields, bool advancing,
        Position const &background, Potentials potentials,
        RestoreProjection projection = RestoreProjection::recompute);
    // Optional diagnostic on the old mesh, once and only for a changed layout.
    bool regrid(Layout const &layout, std::function<void()> const &beforeChange = {});
    bool adapt(double threshold, std::function<void()> const &beforeChange = {});
    // Optional full-mesh audit of an accepted CT interval on the host.
    // Stages count RK flux inputs or ADER tick starts. Fine steps are
    // classified by whether they close their parent interval.
    struct CTChecks {
        struct Maxima {
            size_t count = 0;
            double divergence = 0, jump = 0, coarseFineJump = 0;
        };
        Maxima stages, intermediate, closing;
        // Optional audit of a particular cut and its owner replies.
        std::function<void(Potentials const &)> inspectElectric{};
        std::span<size_t const> owners{};
        std::function<decltype(distributed::electricBatches)> exchange{};
    };
    double advance(double time, double finalTime,
        TimeStepping stepping = TimeStepping::synchronized, CTChecks *checks = nullptr);
    int lastFineSteps() const {
        return lastFineSteps_;
    }
    size_t lastCellUpdates() const {
        return lastCellUpdates_;
    }
    distributed::MagneticTraffic lastTraffic() const {
        return traffic_;
    }
    // Direct patch requests return all unsynchronized traces. Only the
    // owner action has a matching decoder for compact interior sums.
    static std::vector<double> remoteTerms(distributed::MagneticJob job, bool ownerEdges = false);
    std::array<double, 8> totals() const;
    double maxMagneticDivergence() const;
    double maxNormalJump() const;
    size_t coarseFineFaces() const;

private:
    friend class MagneticGravity;
    // Only the gas-gravity adapter owns this ledger. Owner replies append
    // one scalar per interior face to the existing patch packet.
    struct Mass {
        std::vector<std::vector<double>> interior;
        std::vector<double> mortar;
        std::function<void(size_t, Fields &, double)> kick;
        double acceleration = 0;
        double weight = 1;
        int first = -1;
        double interval(int level) const {
            return first < 0 ? weight : weight / refinementPower(level - first);
        }
    };
    Mass *mass_ = nullptr;
    size_t interiorCount(int p) const {
        auto const &box = region(p).box;
        size_t n = 0;
        for (int d = 0; d < D; ++d)
            n += box.volume() - box.volume() / box.span(d);
        return n;
    }

    struct Edge {
        Cell cell;
        int slot;
        int half;    // Segment index along a 3D split edge, or -1 for an unsplit edge.
        bool completesQuadrant() const {
            return half < 0 || half + 1 == refinementRatio();
        }
    };
    struct Sample {
        Modes u{};
        Potential a{};
    };
    // A shared CT trace follows the fine clock at a level transition.
    struct Shared {
        Cell cell;
        int index;
        double base, value;
    };
    struct TraceCopy {
        Cell from, to;
        int source, target;
    };
    struct Band {
        // Extend temporary donor traces across the outer rim of each ring.
        std::vector<TraceCopy> coarseCopies, fineCopies;
        bool overlapsParent = false;
        std::vector<Cell> coarse, fine;
        // WENO appends stencil means after the CT trace cells.
        size_t coarseTraces = 0, fineTraces = 0;
        // N-1 stage increments and the provisional endpoint. Store
        // only evolved variables and omit the derived CT projections.
        std::array<std::vector<double>, N> dense;
        std::vector<Shared> shared;
    };
    using Register = std::array<std::array<double, kModeSize<D - 1, N>>, F>;
    struct Subcycling {
        std::vector<Band> bands;
        std::vector<std::vector<unsigned char>> mask;
        std::vector<Register> flux;
        std::vector<Fields> rollback;
        Potentials rollbackA;
        std::vector<double> temporary;
    } local_;
    int first_ = 0, last_ = 0, lastFineSteps_ = 0;
    size_t lastCellUpdates_ = 0;
    int width_, levels_;
    LayoutMode mode_;
    int blockSize_;
    bool ct_, limited_ = false, weno_ = getOptions().hydro.weno();
    int evolvedModes() const {
        return weno_ ? 1 : M;
    }
    double diffusivity_, ch_ = 0;
    Position background_{};
    Layout layout_;
    ExchangePlanD<D> plan_;
    std::vector<Edge> edges_;
    std::vector<typename Basis::ChildMap> childMaps_;
    std::vector<Fields> u_, saved_, rhs_;
    Potentials a_, savedA_, emf_;
    std::vector<std::uint32_t> owners_;
    size_t ownerSites_ = 0;
    bool weightByLevel_ = false, explicitOwners_ = false;
    distributed::MagneticTraffic traffic_;
    void interiorTerms(int p, int tick, double fineDt, bool remote = false, bool predicted = false);
    struct Workspace;
    void interiorElectric(int p);
    void electricRows(size_t p, auto &patch, auto const &visit) const;
    void synchronizeElectric(Workspace &work, int first, int last);
    struct FacePlan {
        int first = -1, last = -1;
        std::uint32_t token = 0;
        std::vector<size_t> counts;
        std::vector<std::vector<Cell>> donors;
        std::vector<std::vector<double>> replies;
        std::vector<std::span<double const>> input;
    };
    void patchTerms(Workspace &work, int first, int last, int tick = -1,
        double fineDt = 0, bool predicted = false);
    void planFaces(FacePlan &plan, std::vector<distributed::MagneticJob> &jobs,
        int first, int last, int tick);
    void loadDonors(distributed::MagneticPlan const &plan, std::span<double const> &data,
        int tick, double fineDt);
    void solveFaces(distributed::MagneticPlan const &plan, size_t patches,
        std::vector<double> &reply, int tick);
    size_t faceOwner(FacePlan const &plan, Interface const &face) const;
    size_t faceModes() const {
        return weno_ ? 1 : kModeSize<D - 1, N>;
    }
    size_t fluxStride() const {
        return ct_ ? (F - D - 1) * faceModes() + (D - 1) * ipow(Q, D - 1) : F * faceModes();
    }
    Face receiveFlux(FacePlan &plan, size_t owner, int axis) const;
    template <bool ader>
    Face faceFlux(Interface const &face, int span, int tick) const;
    size_t termStride(bool waiting) const;
    void packTerms(size_t p, std::vector<double> &output, bool result, int tick,
        bool ownerEdges = false) const;
    void unpackTerms(size_t p, std::span<double const> &input, bool result, int tick);

    // Continuous local prediction in the fraction s of a patch step.
    // The initial spatial modes stay in u_. Only terms containing s
    // need separate storage, including the induction equation for CT.
    static constexpr int linear = kDerivativeSize<D, N>;
    using TimeModes = Values<linear + int(N == 3)>;
    std::vector<std::vector<TimeModes>> prediction_;
    Potentials predictorA_;
    double increment(Cell c, int f, int m, double s) const;
    void predict(Cell c, double dt);
    int ticks(int p) const;
    double fraction(int p, int tick, int span, int point) const;
    void aderStep(Workspace &work, double dt);

    double h(int p) const {
        return 1.0 / (width_ * refinementPower(region(p).level));
    }
    bool staggered(int f) const {
        return ct_ && (f == State::kPsi || (f >= 5 && f < 5 + D));
    }
    void configure(Layout const &layout);
    void buildEdges();
    double normalJump(double relativeTolerance, double *coarseFine = nullptr) const;
    void measureCT(typename CTChecks::Maxima &maxima) const;
    enum class TraceAction { potential, electric, verify, hanging };
    void synchronize(
        Potentials &values, TraceAction action, int level = -1, bool mixedOnly = false) const;
    void projectMagnetic(int level = -1, bool finishStage = false);
    Sample sample(int level, Point x) const;
    Modes modes(Cell c) const;
    std::array<double, M> fieldModes(Cell c, int f, double s = 0) const;
    Magnetic magnetic(Cell c, double s = 0) const;
    using Tensor = std::array<double, ipow(Q, D)>;
    Tensor ohmicFlux(Cell c, Magnetic const &b, int i, int j) const;
    void ohmicVolume(Cell c, int i, Nodes const &values, Nodes &flux, bool edgeOnly) const;
    void ohmicFace(Interface const &f, Face const &left, Face const &right, Face &flux) const;
    Nodes nodes(Cell c, double s = 0) const;
    Face trace(Cell c, int axis, int side, int half, double s = 0) const;
    template <bool ader = false>
    void volume(Cell c, bool edgeOnly = false, int tick = 0);
    template <bool ader = false>
    void interface(Interface const &face, Register *reg = nullptr, double weight = 0,
        bool leftActive = true, bool rightActive = true, int tick = 0, FacePlan *plan = nullptr,
        size_t slot = 0);
    template <bool projected>
    void applyFlux(Interface const &face, Face const &flux, Register *reg, double weight,
        bool leftActive, bool rightActive, int span, double *mass);
    static void release(Workspace *workspace);
    // Copies start with empty scratch. Keep the same layout in CPU-only
    // callers and the separately compiled CUDA-enabled implementation.
    struct Scratch {
        struct Release {
            void operator()(Workspace *workspace) const {
                release(workspace);
            }
        };
        std::unique_ptr<Workspace, Release> value;
        Scratch() = default;
        Scratch(Scratch &&) = default;
        Scratch &operator=(Scratch &&) = default;
        Scratch(Scratch const &) {}
        Scratch &operator=(Scratch const &) {
            value.reset();
            return *this;
        }
    } scratch_;
    void prepareStages(Workspace &work) const;
    void markInterfaces(Subcycling &work) const;
    void planTraceCopies(Subcycling &work) const;
    void copyTraces(std::vector<TraceCopy> const &copies);
    void prepareLocalStages(Workspace &work) const;
    bool residentStep(Workspace &work, double dt);
    // Supply speed for CFL, fineDt for a streamed ADER predictor, or
    // neither for a Runge-Kutta derivative on the selected levels.
    bool deviceTerms(Workspace &work, int first, int last, Position *speed, double fineDt = -1.);
    void prepareSubcycling();
    void extendWenoBands(Subcycling &work) const;
    void derivatives(Workspace &work, int first, int last, double dt, int stage);
    void update(int first, int last, double dt, double weight);
    void finishStage(int level, int tick = 0);
    void startSteps(Workspace &work, int level, double dt);
    void finishStep(Workspace &work, int level, double dt, int substep);
    void parentStage(int level, int next, int substep, double dt, double weight);
    void reflux(int level);
    enum class Prediction { euler, midpoint, restore };
    void provisional(int level, Prediction operation);
    template <bool coarse, typename Visit>
    void boundaryDofs(Band const &band, Visit const &visit) {
        auto const &cells = coarse ? band.coarse : band.fine;
        size_t const traces = coarse ? band.coarseTraces : band.fineTraces;
        size_t i = 0;
        for (size_t j = 0; j < cells.size(); ++j) {
            auto const [p, c] = cells[j];
            for (int f = 0; f < F; ++f)
                if (!staggered(f))
                    for (int m = 0; m < evolvedModes(); ++m)
                        visit(i++, u_[p][f][m][c], saved_[p][f][m][c], rhs_[p][f][m][c]);
            if (ct_ && j < traces)
                for (size_t m = 0; m < a_[p][c].size(); ++m)
                    visit(i++, a_[p][c][m], savedA_[p][c][m], emf_[p][c][m]);
        }
    }
    void saveRates(int level, int stage, double dt);
    State neighborMean(int level, Point x, int tick) const;
    void limit(int level = -1, int tick = 0);
    template <typename Visit>
    void visitFluxNodes(int level, Visit const &visit, bool tracesOnly = false) const;
    void reconstruct(int level, int tick);
    void checkNodes(int level = -1, int tick = 0, int donorBit = 0);
    static void bilinearPotential(Potential &a);
    template <bool coarse>
    void refreshDonorTraces(int level, bool restore);
    double advanceInterval(double time, double finalTime, TimeStepping stepping, CTChecks *checks);
    double timeStep(Workspace &work);
    void stage(Workspace &work, double dt, double weight);
    template <typename Visit>
    void interiorFaces(int p, Visit const &visit) const {
        auto const &box = region(p).box;
        for (int d = 0; d < D; ++d) {
            int const s = box.strides()[d];
            forEach(box.shrink(d, {0, 1}), [&](Point const &x) {
                int const c = box.flatten(x);
                visit(Interface{{p, c}, {p, c + s}, d, -1});
            });
        }
    }
    template <bool parallel = false, typename Visit>
    void faces(Visit const &visit) const {
        if constexpr (parallel) {
            forPatches(size(), [&](int p) { interiorFaces(p, visit); });
        } else {
            for (int p = 0; p < int(size()); ++p) {
                interiorFaces(p, visit);
            }
        }
        // Both cells of an interior face belong to the same patch.
        // Shared mortars and their registers stay in exchange-plan order.
        for (auto const &face : plan_.interfaces) {
            visit(face);
        }
    }
};

extern template class MHD<2, 2>;
extern template class MHD<2, 3>;
extern template class MHD<3, 3>;
}    // namespace amr
