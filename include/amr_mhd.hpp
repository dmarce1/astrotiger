// Synchronized explicit DG magnetohydrodynamics on the periodic leaf mesh.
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
    static constexpr int M = kModeSize<D, N>, Q = N + 1, F = 9;
    using Point = PointD<D>;
    using Position = std::array<double, D>;
    using Modes = std::array<std::array<double, M>, F>;
    using Face = std::array<std::array<double, ipow(Q, D - 1)>, F>;
    using Nodes = std::array<std::array<double, ipow(Q, D)>, F>;
    using Magnetic = typename Basis::Magnetic;

public:
    static constexpr int dimensions = D, order = N;
    using State = MHDState<double, D>;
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
    double advance(double time, double finalTime);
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
    enum class TraceAction { potential, electric, verify };
    void synchronize(Potentials &values, TraceAction action) const;
    void projectMagnetic();
    Sample sample(int level, Point x) const;
    Modes modes(Cell c) const;
    Magnetic magnetic(Cell c) const;
    Nodes nodes(Cell c) const;
    Face trace(Cell c, int axis, int side, int half) const;
    void volume(Cell c);
    void interface(Interface const &face);
    void limit();
    void checkNodes();
    double timeStep();
    void stage(double dt, double weight);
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
