// Remove the force and torque of a self-gravitating system as a whole.
#pragma once

#include <array>
#include <limits>

#include "rotation_fit.hpp"

namespace gravity {

struct KickCorrection {
    using Vector = rigid_motion::Vector;
    Vector center{}, translation{}, rotation{};

    Vector apply(Vector const &x, Vector g) const {
        Vector r;
        for (int d = 0; d < 3; ++d) {
            r[d] = x[d] - center[d];
        }
        auto const spin = rigid_motion::cross(rotation, r);
        for (int d = 0; d < 3; ++d) {
            g[d] += translation[d] + spin[d];
        }
        return g;
    }
};

// A constant velocity kick in a DG cell acts at its mass centroid.
// Particles use the same physical coordinates and extensive masses.
struct KickMoments {
    using Vector = rigid_motion::Vector;
    using Sums = std::array<double, 16>;
    long double mass = 0;
    rigid_motion::Impulse force{}, torque{};
    rigid_motion::RotationFit geometry;
    bool packed = false;

    void add(Vector const &x, double m, Vector const &g) {
        mass += m;
        geometry.add(x, m);
        rigid_motion::Impulse f;
        for (int d = 0; d < 3; ++d) {
            f[d] = static_cast<long double>(m) * g[d];
            force[d] += f[d];
        }
        rigid_motion::addMoment(torque, x, f);
    }

    // Only the lower triangle is needed on the wire. The same conversion
    // at patch boundaries keeps the result independent of patch ownership.
    Sums pack() const {
        Sums sums;
        sums[0] = double(mass);
        int k = 10;
        for (int i = 0; i < 3; ++i) {
            sums[1 + i] = double(force[i]);
            sums[4 + i] = double(torque[i]);
            sums[7 + i] = double(geometry.first[i]);
            for (int j = 0; j <= i; ++j) {
                sums[k++] = double(geometry.second[i][j]);
            }
        }
        return sums;
    }

    static KickMoments unpack(Sums const &sums) {
        KickMoments result;
        result.mass = sums[0];
        result.packed = result.mass != 0;
        int k = 10;
        for (int i = 0; i < 3; ++i) {
            result.force[i] = sums[1 + i];
            result.torque[i] = sums[4 + i];
            result.geometry.first[i] = sums[7 + i];
            for (int j = 0; j <= i; ++j) {
                result.geometry.second[i][j] = sums[k++];
            }
        }
        return result;
    }

    // Minimize sum m |delta g|^2 with zero resultant and zero torque.
    // Translation removes the force. Rotation about the barycenter
    // then removes the remaining torque without changing the force.
    KickCorrection correction() const {
        KickCorrection result;
        if (mass > 0) {
            // The center and its products combine multiple binary64 roundings
            // after transport, even on hosts with a wider long double.
            long double const rounding = packed ? 4 * std::numeric_limits<double>::epsilon() : 0;
            auto const w = geometry.fit(mass, force, torque, result.center, rounding);
            for (int d = 0; d < 3; ++d) {
                result.translation[d] = double(-force[d] / mass);
                result.rotation[d] = double(w[d]);
            }
        }
        return result;
    }
};

}    // namespace gravity
