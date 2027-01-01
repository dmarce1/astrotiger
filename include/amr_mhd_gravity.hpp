// Periodic, gas-only Newtonian self-gravity for a 3D ideal MHD hierarchy.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <stdexcept>
#include <vector>

#include "amr_gravity.hpp"
#include "amr_mhd.hpp"

namespace amr {

// MHD keeps the accepted hierarchy on the console. HPX workers own
// quadrature, including interior Riemann solves, for one batch at a time.
// Solve on the resident hierarchy without redistributing any fields.
class MagneticGravity {
public:
    using Mesh = MHD<3, 3>;

private:
    struct Gas {
        static constexpr int dimensions = 3, order = 3;
        static constexpr bool hasTracer = false, isHelmholtz = false;
        using Fields = Mesh::Fields;
        using Layout = Mesh::Layout;
        struct Kick {
            using Clocks = Hydro3D::Kick::Clocks;
            std::function<void(size_t, Fields &, double)> apply;
            double maxAcceleration;
            bool recordMass;
            double length;
            Clocks *accepted;
        };

        Mesh &mesh;
        Mesh::Mass mass;
        Mesh::CTChecks *checks = nullptr;

        explicit Gas(Mesh &grid) : mesh(grid) {
            if (grid.magneticDiffusivity() || !grid.size())
                throw std::invalid_argument("Gravity requires initialized ideal MHD");
        }

        size_t size() const { return mesh.size(); }
        size_t cells() const { return mesh.cells(); }
        int baseWidth() const { return mesh.baseWidth(); }
        int maxLevel() const { return mesh.maxLevel(); }
        auto const &region(size_t p) const { return mesh.region(p); }
        auto const &layout() const { return mesh.layout_; }
        auto const &state(size_t p) const { return mesh.state(p); }
        auto &state(size_t p) { return mesh.state(p); }
        auto omega() const { return mesh.omega(); }
        cosmology::ScaleFactor scale() const { return {}; }
        bool partitioned() const { return false; }
        size_t owner(size_t) const { return 0; }
        bool owns(size_t) const { return true; }
        size_t leafAt(PointD<3> const &x) const {
            return mesh.plan_.index.locate(mesh.layout_, maxLevel(), x);
        }
        void exchangeGravityPotential(std::vector<std::vector<double>> &, bool = false) const {}
        void visitNeighbors(auto const &visit) const {
            mesh.faces([&](Interface const &face) { visit(face.left, face.right); });
        }
        void regrid(Layout const &next) {
            mesh.regrid(next);
            mass.interior.clear();
        }

        double advance(double t, double end, TimeStepping mode, Kick const &source) {
            mass.acceleration = source.maxAcceleration;
            mass.kick = source.apply;
            mass.first = -1;
            mesh.mass_ = &mass;
            try {
                double const dt = mesh.advance(t, end, mode, checks);
                mesh.mass_ = nullptr;
                return dt;
            } catch (...) {
                mesh.mass_ = nullptr;
                throw;
            }
        }

        // Equation 57 of Mullen, Hanawa & Gammie (2021), arXiv:2012.01340.
        // The two energy changes use the same transported mass and the
        // midpoint potential drop. Convert to each leaf's density units.
        void visitMassFluxes(auto const &visit) const {
            forPatches(size(), [&](int p) {
                double const dx = mesh.h(p);
                size_t j = 0;
                mesh.interiorFaces(p, [&](Interface const &face) {
                    double const transfer = mass.interior[p][j++] / dx;
                    visit(face.left, face.right, transfer, transfer);
                });
            });
            double const fraction = 1. / refinementPower(3);
            for (size_t j = 0; j < mass.mortar.size(); ++j) {
                auto const &face = mesh.plan_.interfaces[j];
                double const l = mesh.h(face.left.patch), r = mesh.h(face.right.patch);
                double const transfer = mass.mortar[j] / std::min(l, r);
                visit(face.left, face.right, l > r ? transfer * fraction : transfer,
                    r > l ? transfer * fraction : transfer);
            }
        }
        void clearMassFluxes() {
            // Reuse the buffers. A new trial always zeroes every integral.
            mass.kick = {};
        }
    };

    Gas gas_;
    PeriodicGravity<Gas> field_;

public:
    // Reconstruct after restart, and route subsequent mesh changes through
    // this object to account for changes in gravitational binding energy.
    MagneticGravity(Mesh &mesh, double length, double constant)
      : gas_(mesh), field_(gas_, length, constant) {}
    MagneticGravity(MagneticGravity const &) = delete;
    MagneticGravity &operator=(MagneticGravity const &) = delete;

    double potentialEnergy() const { return field_.potentialEnergy(); }
    auto acceleration(size_t p, size_t i) const { return field_.acceleration(p, i); }
    double potential(size_t p, size_t i) const { return field_.potential(p, i); }
    double residual() const { return field_.residual(); }

    bool regrid(Mesh::Layout const &layout) {
        if (std::ranges::equal(layout, gas_.layout(), [](auto const &a, auto const &b) {
            return a.level == b.level && a.box == b.box;
        }))
            return false;
        field_.regrid(layout);
        gas_.mesh.checkNodes();
        return true;
    }

    double advance(double time, double end, TimeStepping mode = TimeStepping::synchronized,
        Mesh::CTChecks *checks = nullptr) {
        gas_.checks = checks;
        double const dt = field_.advance(time, end, mode);
        gas_.mesh.checkNodes();
        return dt;
    }
};

}    // namespace amr
