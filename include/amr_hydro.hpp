// Periodic two-dimensional DG hydro on disjoint rectangular patches.
#pragma once

#include <array>
#include <cstddef>
#include <functional>
#include <type_traits>
#include <vector>

#include "ader.hpp"
#include "amr_exchange.hpp"
#include "hyper_subgrid.hpp"
#include "problems.hpp"
#include "runge_kutta.hpp"

namespace amr {

enum class TimeStepping { synchronized, subcycle };

template <typename Integrator>
class HydroImpl {
public:
    static constexpr int order = problems::kHydro.order;
    using RK = RungeKutta<double, order>::type;
    using Grid = HyperSubgrid<double, 2, 0, order, Integrator, EulerStateHLLC>;
    using Fields = Grid::Subgrid;
    using Initial =
        std::function<typename Grid::template State<double>(std::array<double, 2> const&)>;
    using Layout = std::vector<PatchBox<2>>;

    HydroImpl(int width, int levels);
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
    PatchBox<2> const& region(size_t p) const {
        return layout_[p];
    }
    Fields const& state(size_t p) const {
        return grids_[p].state();
    }
    Fields& state(size_t p) {
        return grids_[p].np1State_;
    }

    // Reset is for fresh initial conditions and checkpoints. Regrid transfers
    // the completed solution and conserves every field's integral.
    void reset(Layout const& layout);
    void initialize(Initial const& initial);
    void regrid(Layout const& layout);
    bool adapt(double threshold);
    // Return the elapsed time between synchronized states. Counts exclude retries.
    double advance(
        double time, double finalTime, TimeStepping stepping = TimeStepping::synchronized);
    size_t lastCellUpdates() const {
        return lastCellUpdates_;
    }
    int lastFineSteps() const {
        return lastFineSteps_;
    }
    std::array<double, 4> totals() const;

private:
    static constexpr bool kAder = std::is_same_v<Integrator, Ader>;
    using Modes = typename Grid::template Modes<double>;
    using FaceFlux = std::array<std::array<double, Grid::kModeSurface>, Grid::kFieldCount>;
    struct Prediction {
        double k0 = 0, k1 = 0;
    };
    struct Stage {
        int index;
        int firstLevel;
        Prediction coarse(int level) const;
        Prediction fine() const;
    };
    Modes sample(int level, Point point, bool finalProjection) const;
    auto predict(Cell cell, int field, Prediction weights) const;
    Fields padded(int patch, Stage stage) const;
    auto& limiterStorage(int patch, int stage);
    void limit(int scratch, Stage stage, bool check = true);
    void synchronizeTau(int patch, Stage stage);
    FaceFlux solve(Interface const& face, Prediction coarse, Prediction fine) const
        requires(!kAder);
    FaceFlux aderFlux(Interface const& face, int timeHalf) const
        requires(kAder);
    void lift(Interface const& face, int sign, FaceFlux const& flux, double dt, int stage);
    void subcycleFlux(Interface const& face, FaceFlux& correction, double fineDt, Stage stage)
        requires(!kAder);
    void attempt(double dt, int coarsest, int finest);

    int width_;
    int levels_;
    Layout layout_;
    std::vector<Grid> grids_;
    ExchangePlan exchange_;
    std::vector<Fields> rollback_;
    std::vector<FaceFlux> corrections_;
    size_t lastCellUpdates_ = 0;
    int lastFineSteps_ = 0;
};

using Hydro = HydroImpl<RungeKutta<double, problems::kHydro.order>::type>;
using AderHydro = HydroImpl<Ader>;

}    // namespace amr
