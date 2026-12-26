// Rigid motion in the mesh basis on the unit cube. The angular velocity
// has the same components in both frames. No per-cell arrays are stored.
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

// One table per active ADER level. Project multiplication by (a/a0)² onto the
// temporal Legendre basis with the same quadrature used by the fluxes.
template <int order>
struct RotationProfile {
    static constexpr auto rule = Quadrature::gaussLobatto;
    std::array<double, kNodeSize<1, order, rule>> factor;
    std::array<std::array<double, order>, order> product;

    void sample(auto const& at) {
        for (int i = 0; i < int(factor.size()); ++i) {
            double const z = getQuadraturePoint<double, 1, order, rule>(i)[0];
            factor[i] = at(0.5 * (1 + z));
        }
        for (int j = 0; j < order; ++j) {
            decltype(factor) column{};
            column[j] = 1;
            dgSynthesizeInPlace<double, 1, order, rule>(column);
            for (size_t i = 0; i < factor.size(); ++i) {
                column[i] *= factor[i];
            }
            dgAnalyzeInPlace<double, 1, order, rule>(column);
            for (int i = 0; i < order; ++i) {
                product[i][j] = column[i];
            }
        }
    }
};

template <int order>
struct RotationSample {
    Options::Grid::Omega const* rate = nullptr;    // RK provisional coarse flux on a fine face.
    RotationProfile<order> const* profile = nullptr;
    Box<3, int> const *donor = nullptr;    // Original box of a compact remote trace.
};

template <typename V, int order>
struct CellMotion {
    Options::Grid::Omega omega;
    std::array<V, 3> centerSpeed;
    std::array<double, 3> halfStep;
    RotationProfile<order> const* profile;

    CellMotion(PatchMotion const& patch, Box<3, int> const& box, size_t index, double h,
        RotationSample<order> sample = {})
      : omega(sample.rate ? *sample.rate : patch.omega)
      , halfStep{0.5 * h * omega.x, 0.5 * h * omega.y, 0.5 * h * omega.z}
      , profile(sample.profile) {
        auto const &geometry = sample.donor ? *sample.donor : box;
        std::array<double, 3> r;
        for (int d = 2; d >= 0; --d) {
            size_t const n = geometry.span(d);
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

    // The normal speed is independent of the normal coordinate. ADER
    // packs all spatial points of one time node contiguously.
    template <bool face>
    V speed(int d, int node) const {
        auto const q =
            getQuadraturePoint<double, face ? 2 : 3, order, Quadrature::gaussLobatto>(node);
        int const a = (d + 1) % 3;
        int const b = (d + 2) % 3;
        V const value = centerSpeed[d] +
            (halfStep[a] * q[b - int(face && b > d)] - halfStep[b] * q[a - int(face && a > d)]);
        constexpr int stride = kNodeSize<face ? 2 : 3, order, Quadrature::gaussLobatto>;
        return profile ? value * profile->factor[node / stride] : value;
    }

    // Inertial momentum expressed in rotating axes satisfies dm/dt = -Omega x m.
    void addSource(auto& dest, int mode, double dt, V x, V y, V z) const {
        dest[0][mode] += dt * (omega.z * y - omega.y * z);
        dest[1][mode] += dt * (omega.x * z - omega.z * x);
        dest[2][mode] += dt * (omega.y * x - omega.x * y);
    }
};

}    // namespace amr
