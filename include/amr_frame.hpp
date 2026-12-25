// Rigid motion of the entire 3D AMR hierarchy. Construct once per evaluation time.
#pragma once

#include <array>
#include <cmath>
#include <limits>
#include <numbers>
#include <stdexcept>

#include "face.hpp"
#include "options.hpp"

class AmrFrame {
public:
    using Vector = std::array<double, 3>;

    explicit AmrFrame(double time, Options::Grid const& grid = getOptions().grid)
      : length_(grid.boxLength)
      , omega_{grid.omega.x, grid.omega.y, grid.omega.z}
      , identity_(time == 0 || !grid.omega.rotating()) {
        if (!(length_ > 0 && std::isfinite(length_) && std::isfinite(time))) {
            throw std::invalid_argument("AMR needs finite time and positive finite grid.boxLength");
        }
        if (!grid.omega.rotating()) {
            return;
        }
        if (!(std::isfinite(omega_[0]) && std::isfinite(omega_[1]) && std::isfinite(omega_[2]))) {
            throw std::invalid_argument("AMR grid.omega components must be finite");
        }
        // Form the norm in wider precision before normalizing even tiny angular velocities.
        long double const rate =
            std::hypot(static_cast<long double>(omega_[0]), omega_[1], omega_[2]);
        if (!std::isfinite(rate) || rate * length_ > std::numeric_limits<double>::max()) {
            throw std::invalid_argument("AMR grid.omega must give finite mesh velocities");
        }
        if (identity_) {
            return;
        }
        // The furthest rotated corner lies at most half a diagonal from the center.
        if (length_ > std::numeric_limits<double>::max() / (0.5 * (1 + std::numbers::sqrt3))) {
            throw std::invalid_argument("AMR grid.boxLength can overflow rotated coordinates");
        }
        // Rodrigues' formula. The half angle avoids cancellation in 1 - cos(theta).
        long double const halfAngle = rate * time / 2;
        double const sine = std::sin(halfAngle);
        double const s = 2 * sine * std::cos(halfAngle);
        double const h = 2 * sine * sine;
        double const c = 1 - h;
        double const x = omega_[0] / rate;
        double const y = omega_[1] / rate;
        double const z = omega_[2] / rate;
        rows_[0] = {c + h * x * x, h * x * y - s * z, h * x * z + s * y};
        rows_[1] = {h * y * x + s * z, c + h * y * y, h * y * z - s * x};
        rows_[2] = {h * z * x - s * y, h * z * y + s * x, c + h * z * z};
    }

    double boxLength() const {
        return length_;
    }

    Vector toInertialVector(Vector const& v) const {
        if (identity_) {
            return v;
        }
        Vector result;
        for (int d = 0; d < 3; ++d) {
            result[d] = rows_[d][0] * v[0] + rows_[d][1] * v[1] + rows_[d][2] * v[2];
        }
        return result;
    }

    Vector toGridVector(Vector const& v) const {
        if (identity_) {
            return v;
        }
        Vector result;
        for (int d = 0; d < 3; ++d) {
            result[d] = rows_[0][d] * v[0] + rows_[1][d] * v[1] + rows_[2][d] * v[2];
        }
        return result;
    }

    Vector toInertialPosition(Vector const& gridPoint) const {
        return identity_ ? gridPoint : shift(toInertialVector(shift(gridPoint, -1)), 1);
    }

    Vector toGridPosition(Vector const& point) const {
        return identity_ ? point : shift(toGridVector(shift(point, -1)), 1);
    }

    Vector normal(Face<3> face) const {
        Vector n{};
        n[face.dimension()] = face.direction();
        return toInertialVector(n);
    }

    // Omega is invariant under R. The result is in the same basis as the input point.
    Vector meshVelocity(Vector const& point) const {
        auto const r = shift(point, -1);
        return {omega_[1] * r[2] - omega_[2] * r[1], omega_[2] * r[0] - omega_[0] * r[2],
            omega_[0] * r[1] - omega_[1] * r[0]};
    }

    Vector toGridVelocity(Vector const& point, Vector velocity) const {
        auto const mesh = meshVelocity(point);
        for (int d = 0; d < 3; ++d) {
            velocity[d] -= mesh[d];
        }
        return toGridVector(velocity);
    }

    Vector toInertialVelocity(Vector const& gridPoint, Vector gridVelocity) const {
        auto const mesh = meshVelocity(gridPoint);
        for (int d = 0; d < 3; ++d) {
            gridVelocity[d] += mesh[d];
        }
        return toInertialVector(gridVelocity);
    }

private:
    Vector shift(Vector point, double sign) const {
        for (double& x : point) {
            x += sign * (0.5 * length_);
        }
        return point;
    }

    double length_;
    Vector omega_;
    bool identity_;
    std::array<Vector, 3> rows_{};
};
