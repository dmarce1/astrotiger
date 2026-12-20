// Periodic two-dimensional DG hydro on disjoint rectangular patches.
#pragma once

#include <array>
#include <cstddef>
#include <functional>
#include <vector>

#include "amr_exchange.hpp"
#include "hyper_subgrid.hpp"
#include "problems.hpp"
#include "runge_kutta.hpp"

namespace amr {

class Hydro {
public:
    static constexpr int order = problems::kHydro.order;
    using RK = RungeKutta<double, order>::type;
    using Grid = HyperSubgrid<double, 2, 0, order, RK, EulerStateHLLC>;
    using Fields = Grid::Subgrid;
    using Initial = std::function<Grid::State<double>(std::array<double, 2> const&)>;
    using Layout = std::vector<PatchBox<2>>;

    Hydro(int width, int levels);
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
    double advance(double time, double finalTime);
    std::array<double, 4> totals() const;

private:
    using Modes = Grid::Modes<double>;
    Modes sample(int level, Point point, bool finalProjection) const;
    Fields padded(int patch, int axis) const;
    void limit(int stage, bool check = true);
    void synchronizeTau(int patch);
    void flux(Interface const& face, double dt, int stage);
    void attempt(double dt);

    int width_;
    int levels_;
    Layout layout_;
    std::vector<Grid> grids_;
    ExchangePlan exchange_;
};

}    // namespace amr
