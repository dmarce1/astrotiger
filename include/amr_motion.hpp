// Rigid motion in the mesh basis on the unit cube. The angular velocity
// has the same components in both frames. No per-node arrays are stored.
#pragma once

#include <array>
#include <cstddef>
#include <experimental/simd>

#include "box.hpp"
#include "dg/dg_transforms.hpp"
#include "options.hpp"

namespace amr {

struct PatchMotion {
    Options::Grid::Omega omega;
    std::array<int, 3> origin;
};

template <typename V, int order>
struct CellMotion {
    Options::Grid::Omega const& omega;
    std::array<V, 3> centerSpeed;
    std::array<double, 3> halfStep;

    CellMotion(PatchMotion const& patch, Box<3, int> const& box, size_t index, double h)
      : omega(patch.omega)
      , halfStep{0.5 * h * omega.x, 0.5 * h * omega.y, 0.5 * h * omega.z} {
        std::array<double, 3> r;
        for (int d = 2; d >= 0; --d) {
            size_t const n = box.span(d);
            r[d] = (patch.origin[d] + double(index % n) + 0.5) * h - 0.5;
            index /= n;
        }
        // A vector pack always advances along the last spatial index.
        V z(r[2]);
        if constexpr (std::experimental::is_simd_v<V>) {
            z += h * V([](auto lane) { return double(lane); });
        }
        centerSpeed[0] = omega.y * z - omega.z * r[1];
        centerSpeed[1] = omega.z * r[0] - omega.x * z;
        centerSpeed[2] = V(omega.x * r[1] - omega.y * r[0]);
    }

    // The normal speed is independent of the normal coordinate and of
    // time in this basis. ADER's leading time index drops out of both maps.
    template <bool face>
    V speed(int d, int node) const {
        auto const q =
            getQuadraturePoint<double, face ? 2 : 3, order, Quadrature::gaussLobatto>(node);
        int const a = (d + 1) % 3;
        int const b = (d + 2) % 3;
        return centerSpeed[d] +
            (halfStep[a] * q[b - int(face && b > d)] - halfStep[b] * q[a - int(face && a > d)]);
    }

    // Inertial momentum expressed in rotating axes satisfies dm/dt = -Omega x m.
    void addSource(auto& dest, int mode, double dt, V const& x, V const& y, V const& z) const {
        dest[0][mode] += dt * (omega.z * y - omega.y * z);
        dest[1][mode] += dt * (omega.x * z - omega.z * x);
        dest[2][mode] += dt * (omega.y * x - omega.x * y);
    }
};

}    // namespace amr
