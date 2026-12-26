// Explicit DG magnetohydrodynamics on the periodic leaf mesh.
#pragma once

#include <array>
#include <cstddef>
#include <functional>
#include <span>
#include <stdexcept>
#include <valarray>
#include <vector>

#include "amr_exchange.hpp"
#include "amr_potential.hpp"
#include "mhd_state.hpp"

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

    MHD(int width, int levels, LayoutMode mode = LayoutMode::patch, int blockSize = 4);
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
    void restore(Layout const &layout, std::span<Fields> fields, bool advancing,
        Position const &background, Potentials potentials);
    bool regrid(Layout const &layout);
    bool adapt(double threshold);
    double advance(
        double time, double finalTime, TimeStepping stepping = TimeStepping::synchronized);
    int lastFineSteps() const {
        return lastFineSteps_;
    }
    size_t lastCellUpdates() const {
        return lastCellUpdates_;
    }
    std::array<double, 8> totals() const;
    double maxMagneticDivergence() const;
    double maxNormalJump() const;
    size_t coarseFineFaces() const;

private:
    struct Edge {
        Cell cell;
        int slot;
        int half;
    };
    struct Sample {
        Modes u{};
        Potential a{};
    };
    // Only cells incident on a level transition need dense output.
    struct Shared {
        Cell cell;
        int index;
        double base, value;
    };
    struct Band {
        std::vector<Cell> coarse, fine;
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
    bool ct_, limited_ = false;
    double ch_ = 0;
    Position background_{};
    Layout layout_;
    ExchangePlanD<D> plan_;
    std::vector<Edge> edges_;
    std::vector<Fields> u_, saved_, rhs_;
    Potentials a_, savedA_, emf_;

    double h(int p) const {
        return 1.0 / (width_ << region(p).level);
    }
    bool staggered(int f) const {
        return ct_ && (f == State::kPsi || (f >= 5 && f < 5 + D));
    }
    void configure(Layout const &layout);
    void buildEdges();
    double normalJump(double relativeTolerance) const;
    enum class TraceAction { potential, electric, verify };
    void synchronize(
        Potentials &values, TraceAction action, int level = -1, bool mixedOnly = false) const;
    void projectMagnetic(int level = -1);
    Sample sample(int level, Point x) const;
    Modes modes(Cell c) const;
    std::array<double, M> fieldModes(Cell c, int f) const;
    Magnetic magnetic(Cell c) const;
    Nodes nodes(Cell c) const;
    Face trace(Cell c, int axis, int side, int half) const;
    void volume(Cell c, bool edgeOnly = false);
    void interface(Interface const &face, Register *reg = nullptr, double weight = 0,
        bool leftActive = true, bool rightActive = true);
    void applyFlux(Interface const &face, Face const &flux, Register *reg, double weight,
        bool leftActive, bool rightActive);
    struct Workspace;
    bool deviceTerms(Workspace &work, int first, int last, Position *speed);
    void prepareSubcycling();
    void derivatives(Workspace &work, int first, int last, double dt, int stage);
    void update(int first, int last, double dt, double weight);
    void finishStage(int level);
    void startSteps(Workspace &work, int level, double dt);
    void finishStep(Workspace &work, int level, double dt, bool secondHalf);
    void parentStage(int level, int next, bool secondHalf, double dt, double weight);
    void reflux(int level);
    enum class Prediction { euler, midpoint, restore };
    void provisional(int level, Prediction operation);
    template <typename Visit>
    void boundaryDofs(std::vector<Cell> const &cells, Visit const &visit) {
        size_t i = 0;
        for (auto const &[p, c] : cells) {
            for (int f = 0; f < F; ++f)
                if (!staggered(f))
                    for (int m = 0; m < M; ++m)
                        visit(i++, u_[p][f][m][c], saved_[p][f][m][c], rhs_[p][f][m][c]);
            if (ct_)
                for (size_t m = 0; m < a_[p][c].size(); ++m)
                    visit(i++, a_[p][c][m], savedA_[p][c][m], emf_[p][c][m]);
        }
    }
    void saveRates(int level, int stage, double dt);
    void limit(int level = -1);
    template <typename Visit>
    void visitFluxNodes(int level, Visit const &visit, bool tracesOnly = false) const;
    void checkNodes(int level = -1);
    double timeStep(Workspace &work);
    void stage(Workspace &work, double dt, double weight);
    template <typename Visit>
    void faces(Visit const &visit) const {
        for (int p = 0; p < int(size()); ++p) {
            auto const &box = region(p).box;
            for (int d = 0; d < D; ++d) {
                int const s = box.strides()[d];
                forEach(box.shrink(d, {0, 1}), [&](Point const &x) {
                    int const c = box.flatten(x);
                    visit(Interface{{p, c}, {p, c + s}, d, -1});
                });
            }
        }
        for (auto const &face : plan_.interfaces)
            visit(face);
    }
};

extern template class MHD<2, 2>;
extern template class MHD<2, 3>;
extern template class MHD<3, 3>;
}    // namespace amr
